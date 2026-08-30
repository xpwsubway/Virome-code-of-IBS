# ==============================================================================
# Environment Setup & Package Loading
# ==============================================================================
library(MMUPHin)
library(vegan)
library(dplyr)
library(ggplot2)
library(car)
library(ggsignif)

# ==============================================================================
# Data Preprocessing & Alignment
# ==============================================================================
votu_abd <- read.csv("vOTU_table.csv", row.names = 1, check.names = FALSE)
metadata <- read.csv("metadata.csv", row.names = 1, check.names = FALSE)

common_samples <- intersect(rownames(metadata), colnames(votu_abd))
votu_abd <- votu_abd[, common_samples, drop = FALSE]
metadata <- metadata[common_samples, , drop = FALSE]

detect_rate <- rowMeans(votu_abd > 0)
votu_abd_filtered <- votu_abd[detect_rate >= 0.1, ]

# ==============================================================================
# Global Batch Effect Correction
# ==============================================================================
set.seed(123)
fit_adjust_batch <- adjust_batch(
  feature_abd = votu_abd_filtered,
  batch = "Cohort",
  covariates = "Group",
  data = metadata,
  control = list(zero_inflation = TRUE, verbose = FALSE)
)

votu_abd_adj <- fit_adjust_batch$feature_abd_adj
write.csv(votu_abd_adj, "Global_Adjusted_vOTU_table.csv", row.names = TRUE)

# ==============================================================================
# Subset Selection (IBS Subtypes & HC)
# ==============================================================================
ibs_subtypes <- c("IBS_D", "IBS_C", "IBS_M", "IBS_U")
hc_label <- "Healthy_controls"
target_status <- c(hc_label, ibs_subtypes)

metadata_sub <- metadata %>% filter(Disease_Status %in% target_status)

valid_cohorts <- metadata_sub %>%
  group_by(Cohort) %>%
  filter(sum(unique(Disease_Status) %in% ibs_subtypes) >= 2) %>%
  pull(Cohort) %>%
  unique()

if(length(valid_cohorts) == 0) stop("Error: No cohort contains at least two IBS subtypes.")

metadata_sub <- metadata_sub %>% filter(Cohort %in% valid_cohorts)
metadata_sub$Disease_Status <- factor(metadata_sub$Disease_Status, levels = target_status)

status_colors <- c(
  "Healthy_controls" = "#4DBBD5FF",
  "IBS_D" = "#E64B35FF",
  "IBS_C" = "#00A087FF",
  "IBS_M" = "#3C5488FF",
  "IBS_U" = "#F39B7FFF"
)

# ==============================================================================
# Alpha Diversity Analysis (Stratified by Cohort)
# ==============================================================================
metadata_sub$Shannon <- diversity(t(votu_abd_filtered[, rownames(metadata_sub)]), index = "shannon")

alpha_stat_results <- data.frame(Cohort = character(), ANOVA_P_value = numeric(), stringsAsFactors = FALSE)

for (cohort_name in valid_cohorts) {
  cohort_data <- metadata_sub %>% filter(Cohort == cohort_name)
  cohort_data$Disease_Status <- droplevels(cohort_data$Disease_Status)
  
  model <- lm(Shannon ~ Sequencing_depth + Disease_Status, data = cohort_data)
  aov_res <- anova(model)
  overall_p <- aov_res["Disease_Status", "Pr(>F)"]
  
  alpha_stat_results <- rbind(alpha_stat_results, data.frame(
    Cohort = cohort_name, ANOVA_P_value = overall_p
  ))
  
  p_label <- ifelse(overall_p < 0.001, "P < 0.001", sprintf("P = %.3f", overall_p))
  annot_text <- sprintf("ANOVA\n%s", p_label)
  
  y_max <- max(cohort_data$Shannon, na.rm = TRUE)
  y_min <- min(cohort_data$Shannon, na.rm = TRUE)
  y_pos <- y_max + 0.1 * (y_max - y_min)
  
  present_groups <- levels(cohort_data$Disease_Status)[levels(cohort_data$Disease_Status) %in% unique(cohort_data$Disease_Status)]
  pairwise_comps <- if(length(present_groups) >= 2) {
    combn(present_groups, 2, simplify = FALSE)
  } else {
    NULL
  }
  
  p_alpha <- ggplot(cohort_data, aes(x = Disease_Status, y = Shannon, fill = Disease_Status)) +
    geom_violin(trim = FALSE, alpha = 0.6, color = "black", linewidth = 0.5) +
    geom_jitter(shape = 21, size = 1.8, alpha = 0.8, width = 0.15, color = "black") +
    scale_fill_manual(values = status_colors) +
    theme_classic() +
    labs(x = cohort_name, y = "Shannon Index") +
    theme(
      legend.position = "none",
      axis.title.x = element_text(size = 14, face = "bold", margin = margin(t = 10)),
      axis.title.y = element_text(size = 13, face = "bold"),
      axis.text = element_text(size = 11, color = "black"),
      axis.text.x = element_text(angle = 45, hjust = 1)
    ) +
    annotate("text", x = length(levels(cohort_data$Disease_Status))/2 + 0.5, 
             y = y_pos, label = annot_text, size = 4, fontface = "italic") +
    ggtitle(NULL)
  
  if(!is.null(pairwise_comps) && length(pairwise_comps) > 0) {
    p_alpha <- p_alpha + geom_signif(
      comparisons = pairwise_comps,
      test = "wilcox.test",
      map_signif_level = function(p) {
        ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "ns")))
      },
      step_increase = 0.12,
      tip_length = 0.01,
      textsize = 3.5
    )
  }
  
  ggsave(filename = paste0("Subtype_HC_Alpha_", cohort_name, ".tiff"), plot = p_alpha, 
         device = "tiff", width = 5.5, height = 5.5, dpi = 300, compression = "lzw")
}
write.csv(alpha_stat_results, "Subtype_HC_Alpha_Adjusted_ANOVA.csv", row.names = FALSE)

# ==============================================================================
# Beta Diversity & ANOSIM Analysis (Stratified by Cohort)
# ==============================================================================
votu_abd_adj_pos <- votu_abd_adj
votu_abd_adj_pos[votu_abd_adj_pos < 0] <- 0
adj_matrix_t <- t(votu_abd_adj_pos)

beta_stat_results <- data.frame(Cohort = character(), ANOSIM_R = numeric(), ANOSIM_P = numeric(), stringsAsFactors = FALSE)

for (cohort_name in valid_cohorts) {
  cohort_meta <- metadata_sub %>% filter(Cohort == cohort_name)
  cohort_meta$Disease_Status <- droplevels(cohort_meta$Disease_Status)
  
  cohort_matrix <- adj_matrix_t[rownames(cohort_meta), , drop = FALSE]
  cohort_matrix <- cohort_matrix[, colSums(cohort_matrix) > 0, drop = FALSE]
  
  bc_dist <- vegdist(cohort_matrix, method = "bray")
  
  set.seed(123)
  anosim_res <- anosim(bc_dist, grouping = cohort_meta$Disease_Status, permutations = 999)
  
  an_r <- round(anosim_res$statistic, 4)
  an_p <- anosim_res$signif
  
  beta_stat_results <- rbind(beta_stat_results, data.frame(
    Cohort = cohort_name, ANOSIM_R = an_r, ANOSIM_P = an_p
  ))
  
  pcoa <- cmdscale(bc_dist, k = 2, eig = TRUE)
  pc1_var <- round(pcoa$eig[1] / sum(pcoa$eig) * 100, 2)
  pc2_var <- round(pcoa$eig[2] / sum(pcoa$eig) * 100, 2)
  
  plot_data <- data.frame(Sample = rownames(pcoa$points), PC1 = pcoa$points[, 1], PC2 = pcoa$points[, 2])
  plot_data <- merge(plot_data, cohort_meta, by.x = "Sample", by.y = "row.names")
  
  p_label <- ifelse(an_p < 0.001, "P < 0.001", sprintf("P = %.3f", an_p))
  annot_text <- sprintf("ANOSIM\nR = %.3f\n%s", an_r, p_label)
  
  x_pos <- min(plot_data$PC1) - 0.05 * (max(plot_data$PC1) - min(plot_data$PC1))
  y_pos <- min(plot_data$PC2) - 0.05 * (max(plot_data$PC2) - min(plot_data$PC2))
  
  p_beta <- ggplot(plot_data, aes(x = PC1, y = PC2, color = Disease_Status, fill = Disease_Status)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey70") +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey70") +
    stat_ellipse(level = 0.95, geom = "polygon", alpha = 0.08, show.legend = FALSE) +
    stat_ellipse(level = 0.95, geom = "path", linewidth = 0.8, show.legend = FALSE) +
    geom_point(size = 2.2, alpha = 0.85, shape = 21, color = "black", stroke = 0.4) +
    scale_fill_manual(values = status_colors) +
    scale_color_manual(values = status_colors) +
    labs(x = sprintf("PCoA1 (%.2f%%)\nCohort: %s", pc1_var, cohort_name), 
         y = sprintf("PCoA2 (%.2f%%)", pc2_var)) +
    theme_classic() +
    theme(
      legend.position = c(0.85, 0.90),
      legend.title = element_blank(),
      legend.background = element_rect(fill = "transparent", color = NA),
      legend.key = element_rect(fill = "transparent", color = NA),
      legend.key.size = unit(0.35, "cm"),
      legend.text = element_text(size = 8.5),
      axis.title = element_text(size = 13, face = "bold"),
      axis.text = element_text(size = 11, color = "black")
    ) +
    annotate("text", x = x_pos, y = y_pos, label = annot_text, hjust = 0, vjust = 0, size = 3.5, fontface = "italic") +
    ggtitle(NULL)
  
  ggsave(filename = paste0("Subtype_HC_Beta_PCoA_", cohort_name, ".tiff"), plot = p_beta, 
         device = "tiff", width = 5.5, height = 5, dpi = 300, compression = "lzw")
}
write.csv(beta_stat_results, "Subtype_HC_Beta_ANOSIM_Results.csv", row.names = FALSE)

# ==============================================================================
# Pairwise Comparisons Export (Alpha & Beta Diversity)
# ==============================================================================
alpha_pairwise_results <- data.frame(
  Cohort = character(),
  Group1 = character(),
  Group2 = character(),
  Estimate_Diff = numeric(),
  P_value = numeric(),
  stringsAsFactors = FALSE
)

beta_pairwise_results <- data.frame(
  Cohort = character(),
  Group1 = character(),
  Group2 = character(),
  ANOSIM_R = numeric(),
  ANOSIM_P = numeric(),
  stringsAsFactors = FALSE
)

for (cohort_name in valid_cohorts) {
  cohort_meta <- metadata_sub %>% filter(Cohort == cohort_name)
  cohort_meta$Disease_Status <- droplevels(cohort_meta$Disease_Status)
  
  present_groups <- levels(cohort_meta$Disease_Status)[levels(cohort_meta$Disease_Status) %in% unique(cohort_meta$Disease_Status)]
  
  if (length(present_groups) < 2) next
  
  pairwise_comps <- combn(present_groups, 2, simplify = FALSE)
  
  # Alpha Pairwise Comparisons (Wilcoxon Test)
  for (pair in pairwise_comps) {
    g1 <- pair[1]
    g2 <- pair[2]
    
    sub_data <- cohort_meta %>% filter(Disease_Status %in% c(g1, g2))
    sub_data$Disease_Status <- droplevels(sub_data$Disease_Status)
    
    if(n_distinct(sub_data$Disease_Status) == 2) {
      w_test <- wilcox.test(Shannon ~ Disease_Status, data = sub_data)
      m_diff <- mean(sub_data$Shannon[sub_data$Disease_Status == g2], na.rm = TRUE) - 
        mean(sub_data$Shannon[sub_data$Disease_Status == g1], na.rm = TRUE)
      
      alpha_pairwise_results <- rbind(alpha_pairwise_results, data.frame(
        Cohort = cohort_name,
        Group1 = g1,
        Group2 = g2,
        Estimate_Diff = m_diff,
        P_value = w_test$p.value,
        stringsAsFactors = FALSE
      ))
    }
  }
  
  # Beta Pairwise Comparisons (ANOSIM Pairwise Analysis)
  cohort_samples <- rownames(cohort_meta)
  cohort_matrix <- adj_matrix_t[cohort_samples, , drop = FALSE]
  cohort_matrix <- cohort_matrix[, colSums(cohort_matrix) > 0, drop = FALSE]
  
  for (pair in pairwise_comps) {
    g1 <- pair[1]
    g2 <- pair[2]
    
    pair_meta <- cohort_meta %>% filter(Disease_Status %in% c(g1, g2))
    pair_meta$Disease_Status <- droplevels(pair_meta$Disease_Status)
    
    if(n_distinct(pair_meta$Disease_Status) == 2) {
      pair_mat <- cohort_matrix[rownames(pair_meta), , drop = FALSE]
      pair_mat <- pair_mat[, colSums(pair_mat) > 0, drop = FALSE]
      
      bc_pair <- vegdist(pair_mat, method = "bray")
      
      set.seed(123)
      anosim_pair <- anosim(bc_pair, grouping = pair_meta$Disease_Status, permutations = 999)
      
      beta_pairwise_results <- rbind(beta_pairwise_results, data.frame(
        Cohort = cohort_name,
        Group1 = g1,
        Group2 = g2,
        ANOSIM_R = round(anosim_pair$statistic, 4),
        ANOSIM_P = anosim_pair$signif,
        stringsAsFactors = FALSE
      ))
    }
  }
}

alpha_pairwise_results$FDR <- p.adjust(alpha_pairwise_results$P_value, method = "BH")
beta_pairwise_results$ANOSIM_FDR <- p.adjust(beta_pairwise_results$ANOSIM_P, method = "BH")

write.csv(alpha_pairwise_results, "Subtype_HC_Alpha_Pairwise_Results.csv", row.names = FALSE)
write.csv(beta_pairwise_results, "Subtype_HC_Beta_Pairwise_Results.csv", row.names = FALSE)