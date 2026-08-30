# ==============================================================================
# Environment Setup & Package Loading
# ==============================================================================
library(vegan)
library(dplyr)
library(ggplot2)
library(utils)

# ==============================================================================
# Data Preprocessing & Alignment
# ==============================================================================
votu_abd_raw <- read.csv("vOTU_table.csv", row.names = 1, check.names = FALSE)
metadata <- read.csv("metadata.csv", row.names = 1, check.names = FALSE)

common_samples <- intersect(rownames(metadata), colnames(votu_abd_raw))
votu_abd_raw <- votu_abd_raw[, common_samples, drop = FALSE]
metadata <- metadata[common_samples, , drop = FALSE]

metadata <- metadata %>%
  filter(Cohort != "Cork_metavirome_Ireland")

common_samples <- rownames(metadata)
votu_abd_raw <- votu_abd_raw[, common_samples, drop = FALSE]

detect_rate <- rowMeans(votu_abd_raw > 0)
votu_abd_filtered <- votu_abd_raw[detect_rate >= 0.1, ]

metadata$Shannon <- diversity(t(votu_abd_filtered), index = "shannon")

# ==============================================================================
# Analysis Target Definition & Result Containers
# ==============================================================================
analysis_targets <- c("IBS", "IBS_D", "IBS_C", "IBS_M")

geo_alpha_overall <- data.frame(Target = character(), P_val_DepthAdj = numeric(), stringsAsFactors = FALSE)
geo_beta_overall <- data.frame(Target = character(), ANOSIM_R = numeric(), ANOSIM_P = numeric(), stringsAsFactors = FALSE)

geo_alpha_pairwise <- data.frame(
  Target = character(), Group1 = character(), Group2 = character(),
  Estimate_Diff = numeric(), P_val_DepthAdj = numeric(), stringsAsFactors = FALSE
)
geo_beta_pairwise <- data.frame(
  Target = character(), Group1 = character(), Group2 = character(),
  ANOSIM_R = numeric(), ANOSIM_P = numeric(), stringsAsFactors = FALSE
)

# ==============================================================================
# Geographic Heterogeneity Analysis Pipeline
# ==============================================================================
for (target in analysis_targets) {
  
  if (target == "IBS") {
    target_meta <- metadata %>% filter(Disease_Status != "Healthy_controls")
  } else {
    target_meta <- metadata %>% filter(Disease_Status == target)
  }
  
  target_meta$Cohort <- as.factor(target_meta$Cohort)
  valid_geographies <- levels(target_meta$Cohort)
  
  if (length(valid_geographies) < 2) next
  
  target_samples <- rownames(target_meta)
  
  # --------------------------------------------------------------------------
  # Alpha Diversity Analysis & Plotting
  # --------------------------------------------------------------------------
  lm_alpha <- lm(Shannon ~ Sequencing_depth + Cohort, data = target_meta)
  aov_alpha <- anova(lm_alpha)
  p_val_alpha <- aov_alpha["Cohort", "Pr(>F)"]
  
  geo_alpha_overall <- rbind(geo_alpha_overall, data.frame(Target = target, P_val_DepthAdj = p_val_alpha))
  
  p_label_alpha <- ifelse(p_val_alpha < 0.001, "P < 0.001", sprintf("P = %.3f", p_val_alpha))
  annot_alpha <- sprintf("ANOVA\n%s", p_label_alpha)
  
  y_max <- max(target_meta$Shannon, na.rm = TRUE)
  y_min <- min(target_meta$Shannon, na.rm = TRUE)
  
  p_alpha <- ggplot(target_meta, aes(x = Cohort, y = Shannon, fill = Cohort)) +
    geom_violin(trim = FALSE, alpha = 0.6, color = "black", linewidth = 0.5) +
    geom_jitter(shape = 21, size = 1.8, alpha = 0.8, width = 0.15, color = "black") +
    theme_classic() +
    labs(x = "Geography (Cohort)", y = "Shannon Index") +
    theme(
      legend.position = "right",
      legend.background = element_rect(fill = "transparent", color = NA),
      legend.key = element_rect(fill = "transparent", color = NA),
      legend.title = element_blank(),
      axis.title.x = element_text(size = 13, face = "bold", margin = margin(t = 10)),
      axis.title.y = element_text(size = 13, face = "bold"),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 11, color = "black"),
      axis.text.y = element_text(size = 11, color = "black")
    ) +
    annotate("text", x = 1.5, y = y_max + 0.1 * (y_max - y_min), label = annot_alpha, size = 4, fontface = "italic") +
    ggtitle(NULL)
  
  ggsave(paste0("Geography_Alpha_Violin_", target, ".tiff"), plot = p_alpha, width = 6.5, height = 5.5, dpi = 300, compression = "lzw")
  
  # --------------------------------------------------------------------------
  # Beta Diversity & ANOSIM Analysis & Plotting
  # --------------------------------------------------------------------------
  target_matrix <- votu_abd_filtered[, target_samples, drop = FALSE]
  target_matrix <- target_matrix[rowSums(target_matrix) > 0, , drop = FALSE]
  
  bc_dist <- vegdist(t(target_matrix), method = "bray")
  
  set.seed(123)
  anosim_res <- anosim(bc_dist, grouping = target_meta$Cohort, permutations = 999)
  ano_r <- round(anosim_res$statistic, 4)
  ano_p <- anosim_res$signif
  
  geo_beta_overall <- rbind(geo_beta_overall, data.frame(Target = target, ANOSIM_R = ano_r, ANOSIM_P = ano_p))
  
  pcoa <- cmdscale(bc_dist, k = 2, eig = TRUE)
  pc1_var <- round(pcoa$eig[1] / sum(pcoa$eig) * 100, 2)
  pc2_var <- round(pcoa$eig[2] / sum(pcoa$eig) * 100, 2)
  plot_data <- data.frame(Sample = rownames(pcoa$points), PC1 = pcoa$points[, 1], PC2 = pcoa$points[, 2])
  plot_data <- merge(plot_data, target_meta, by.x = "Sample", by.y = "row.names")
  
  p_label_beta <- ifelse(ano_p < 0.001, "P < 0.001", sprintf("P = %.3f", ano_p))
  annot_beta <- sprintf("ANOSIM\nR = %.3f\n%s", ano_r, p_label_beta)
  
  p_beta <- ggplot(plot_data, aes(x = PC1, y = PC2, color = Cohort, fill = Cohort)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey70") +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey70") +
    stat_ellipse(level = 0.95, geom = "polygon", alpha = 0.1, show.legend = FALSE) +
    stat_ellipse(level = 0.95, geom = "path", linewidth = 1, show.legend = FALSE) +
    geom_point(size = 2.5, alpha = 0.8, shape = 21, color = "black", stroke = 0.5) +
    theme_classic() +
    labs(x = sprintf("PCoA1 (%.2f%%)", pc1_var), y = sprintf("PCoA2 (%.2f%%)", pc2_var)) +
    theme(
      legend.position = "right",
      legend.background = element_rect(fill = "transparent", color = NA),
      legend.key = element_rect(fill = "transparent", color = NA),
      legend.title = element_blank(),
      axis.title = element_text(size = 13, face = "bold"),
      axis.text = element_text(size = 11, color = "black")
    ) +
    annotate("text", x = min(plot_data$PC1), y = min(plot_data$PC2), 
             label = annot_beta, hjust = 0, vjust = 0, size = 4, fontface = "italic") +
    ggtitle(NULL)
  
  ggsave(paste0("Geography_Beta_PCoA_", target, ".tiff"), plot = p_beta, width = 7, height = 5, dpi = 300, compression = "lzw")  
  
  # --------------------------------------------------------------------------
  # Pairwise Comparisons (Alpha & Beta Diversity)
  # --------------------------------------------------------------------------
  geo_pairs <- combn(valid_geographies, 2, simplify = FALSE)
  
  for (pair in geo_pairs) {
    g1 <- pair[1]
    g2 <- pair[2]
    
    pair_meta <- target_meta %>% filter(Cohort %in% c(g1, g2))
    pair_meta$Cohort <- factor(pair_meta$Cohort, levels = c(g1, g2))
    pair_samples <- rownames(pair_meta)
    
    # Alpha Pairwise Comparison
    mod_a <- lm(Shannon ~ Sequencing_depth + Cohort, data = pair_meta)
    sum_a <- summary(mod_a)
    coef_n <- paste0("Cohort", g2)
    
    if (coef_n %in% rownames(sum_a$coefficients)) {
      est_a <- sum_a$coefficients[coef_n, "Estimate"]
      p_val_a <- sum_a$coefficients[coef_n, "Pr(>|t|)"]
    } else {
      est_a <- NA; p_val_a <- NA
    }
    
    geo_alpha_pairwise <- rbind(geo_alpha_pairwise, data.frame(
      Target = target, Group1 = g1, Group2 = g2, Estimate_Diff = est_a, P_val_DepthAdj = p_val_a
    ))
    
    # Beta Pairwise Comparison (ANOSIM)
    pair_mat <- target_matrix[, pair_samples, drop = FALSE]
    pair_mat <- pair_mat[rowSums(pair_mat) > 0, , drop = FALSE]
    
    if (ncol(pair_mat) > 2) {
      bc_pair <- vegdist(t(pair_mat), method = "bray")
      
      set.seed(123)
      ano_mod <- anosim(bc_pair, grouping = pair_meta$Cohort, permutations = 999)
      ano_r <- round(ano_mod$statistic, 4)
      ano_p_val <- ano_mod$signif
      
    } else {
      ano_r <- NA; ano_p_val <- NA
    }
    
    geo_beta_pairwise <- rbind(geo_beta_pairwise, data.frame(
      Target = target, Group1 = g1, Group2 = g2, 
      ANOSIM_R = ano_r, ANOSIM_P = ano_p_val
    ))
  }
}

# ==============================================================================
# FDR Correction & Result Export
# ==============================================================================
geo_alpha_pairwise <- geo_alpha_pairwise %>%
  group_by(Target) %>%
  mutate(FDR_DepthAdj = p.adjust(P_val_DepthAdj, method = "BH")) %>%
  ungroup()

geo_beta_pairwise <- geo_beta_pairwise %>%
  group_by(Target) %>%
  mutate(ANOSIM_FDR = p.adjust(ANOSIM_P, method = "BH")) %>%
  ungroup()

write.csv(geo_alpha_overall, "Geography_Alpha_Overall_Results.csv", row.names = FALSE)
write.csv(geo_beta_overall, "Geography_Beta_Overall_Results.csv", row.names = FALSE)
write.csv(geo_alpha_pairwise, "Geography_Alpha_Pairwise_Results.csv", row.names = FALSE)
write.csv(geo_beta_pairwise, "Geography_Beta_Pairwise_Results.csv", row.names = FALSE)