# ==============================================================================
# Environment Setup & Package Loading
# ==============================================================================
library(vegan)
library(dplyr)
library(ggplot2)

# ==============================================================================
# Data Loading & Target Sample Selection
# ==============================================================================
votu_abd_raw <- read.csv("vOTU_table.csv", row.names = 1, check.names = FALSE)
metadata <- read.csv("metadata.csv", row.names = 1, check.names = FALSE)

target_cohorts <- c("Cork_metavirome_UK", "Cork_metagenome_UK")

cork_ibs_meta <- metadata %>%
  filter(Cohort %in% target_cohorts) %>%
  filter(Disease_Status != "Healthy_controls")

cork_ibs_meta$Cohort <- factor(cork_ibs_meta$Cohort, levels = target_cohorts)

common_samples <- intersect(rownames(cork_ibs_meta), colnames(votu_abd_raw))
cork_ibs_meta <- cork_ibs_meta[common_samples, , drop = FALSE]
cork_matrix_raw <- votu_abd_raw[, common_samples, drop = FALSE]

# ==============================================================================
# Low Prevalence Filtering (10%)
# ==============================================================================
detect_rate <- rowMeans(cork_matrix_raw > 0)
cork_matrix_filtered <- cork_matrix_raw[detect_rate >= 0.1, ]

# ==============================================================================
# Alpha Diversity Analysis & Plotting
# ==============================================================================
cork_ibs_meta$Shannon <- diversity(t(cork_matrix_filtered), index = "shannon")

lm_alpha <- lm(Shannon ~ Sequencing_depth + Cohort, data = cork_ibs_meta)
aov_alpha <- anova(lm_alpha)
p_val_alpha <- aov_alpha["Cohort", "Pr(>F)"]

p_label_alpha <- ifelse(p_val_alpha < 0.001, "P < 0.001", sprintf("P = %.3f", p_val_alpha))
annot_alpha <- sprintf("ANOVA\n%s", p_label_alpha)

y_max <- max(cork_ibs_meta$Shannon, na.rm = TRUE)
y_min <- min(cork_ibs_meta$Shannon, na.rm = TRUE)
y_pos_alpha <- y_max + 0.1 * (y_max - y_min)

tech_colors <- c("Cork_metavirome_UK" = "#E64B35FF", "Cork_metagenome_UK" = "#4DBBD5FF")

p_alpha <- ggplot(cork_ibs_meta, aes(x = Cohort, y = Shannon, fill = Cohort)) +
  geom_violin(trim = FALSE, alpha = 0.6, color = "black", linewidth = 0.5) +
  geom_jitter(shape = 21, size = 2, alpha = 0.8, width = 0.15, color = "black") +
  scale_fill_manual(values = tech_colors) +
  theme_classic() +
  labs(x = "Sequencing Strategy (IBS only)", y = "Shannon Index") +
  theme(
    legend.position = "none",
    axis.title.x = element_text(size = 13, face = "bold", margin = margin(t = 10)),
    axis.title.y = element_text(size = 13, face = "bold"),
    axis.text.x = element_text(angle = 15, hjust = 1, size = 11, face = "bold", color = "black"),
    axis.text.y = element_text(size = 11, color = "black")
  ) +
  annotate("text", x = 1.5, y = y_pos_alpha, label = annot_alpha, size = 4.5, fontface = "italic") +
  ggtitle(NULL)

ggsave("Cork_Tech_Compare_Alpha_Violin.tiff", plot = p_alpha, width = 5.5, height = 6, dpi = 300, compression = "lzw")

# ==============================================================================
# Beta Diversity Analysis (ANOSIM & PCoA Plotting)
# ==============================================================================
cork_matrix_beta <- cork_matrix_filtered[rowSums(cork_matrix_filtered) > 0, , drop = FALSE]

bc_dist <- vegdist(t(cork_matrix_beta), method = "bray")

set.seed(123)
anosim_res <- anosim(bc_dist, grouping = cork_ibs_meta$Cohort, permutations = 999)

an_r <- round(anosim_res$statistic, 4)
an_p <- anosim_res$signif

pcoa <- cmdscale(bc_dist, k = 2, eig = TRUE)
pc1_var <- round(pcoa$eig[1] / sum(pcoa$eig) * 100, 2)
pc2_var <- round(pcoa$eig[2] / sum(pcoa$eig) * 100, 2)

plot_data_pcoa <- data.frame(Sample = rownames(pcoa$points), PC1 = pcoa$points[, 1], PC2 = pcoa$points[, 2])
plot_data_pcoa <- merge(plot_data_pcoa, cork_ibs_meta, by.x = "Sample", by.y = "row.names")

p_label_beta <- ifelse(an_p < 0.001, "P < 0.001", sprintf("P = %.3f", an_p))
annot_beta <- sprintf("ANOSIM\nR = %.3f\n%s", an_r, p_label_beta)

x_pos_beta <- min(plot_data_pcoa$PC1) - 0.05 * (max(plot_data_pcoa$PC1) - min(plot_data_pcoa$PC1))
y_pos_beta <- min(plot_data_pcoa$PC2) - 0.05 * (max(plot_data_pcoa$PC2) - min(plot_data_pcoa$PC2))

p_beta <- ggplot(plot_data_pcoa, aes(x = PC1, y = PC2, color = Cohort, fill = Cohort)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey70") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey70") +
  stat_ellipse(level = 0.95, geom = "polygon", alpha = 0.1, show.legend = FALSE) +
  stat_ellipse(level = 0.95, geom = "path", linewidth = 1, show.legend = FALSE) +
  geom_point(size = 3, alpha = 0.8, shape = 21, color = "black", stroke = 0.5) +
  scale_fill_manual(values = tech_colors) +
  scale_color_manual(values = tech_colors) +
  theme_classic() +
  labs(x = sprintf("PCoA1 (%.2f%%)", pc1_var), y = sprintf("PCoA2 (%.2f%%)", pc2_var)) +
  theme(
    legend.position = "top",
    legend.background = element_rect(fill = "transparent", color = NA),
    legend.key = element_rect(fill = "transparent", color = NA),
    legend.title = element_blank(),
    axis.title = element_text(size = 13, face = "bold"),
    axis.text = element_text(size = 11, color = "black")
  ) +
  annotate("text", x = x_pos_beta, y = y_pos_beta, label = annot_beta, hjust = 0, vjust = 0, size = 4, fontface = "italic") +
  ggtitle(NULL)

ggsave("Cork_Tech_Compare_Beta_PCoA.tiff", plot = p_beta, width = 6.5, height = 5.5, dpi = 300, compression = "lzw")

# ==============================================================================
# Export Statistical Results
# ==============================================================================
stat_results <- data.frame(
  Comparison = "Cork_Metavirome_vs_Metagenome_IBS",
  Alpha_ANOVA_P_DepthAdj = p_val_alpha,
  Beta_ANOSIM_R = an_r,
  Beta_ANOSIM_P = an_p,
  stringsAsFactors = FALSE
)

write.csv(stat_results, "Cork_Tech_Compare_Stats.csv", row.names = FALSE)