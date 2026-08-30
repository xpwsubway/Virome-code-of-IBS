# ==============================================================================
# Environment Setup & Package Loading
# ==============================================================================
if (!requireNamespace("vegan", quietly = TRUE)) install.packages("vegan")
if (!requireNamespace("dplyr", quietly = TRUE)) install.packages("dplyr")
if (!requireNamespace("ggplot2", quietly = TRUE)) install.packages("ggplot2")
if (!requireNamespace("maaslin3", quietly = TRUE)) install.packages("maaslin3")

library(MMUPHin)
library(vegan)
library(dplyr)
library(ggplot2)
library(maaslin3)
library(ggsignif) 
library(parallel)

# ==============================================================================
# Data Preprocessing & Alignment
# ==============================================================================
votu_abd <- read.csv("vOTU_table.csv", row.names = 1, check.names = FALSE)
metadata <- read.csv("metadata.csv", row.names = 1, check.names = FALSE)

common_samples <- intersect(rownames(metadata), colnames(votu_abd))
votu_abd <- votu_abd[, common_samples, drop = FALSE]
metadata <- metadata[common_samples, , drop = FALSE]

if (!identical(colnames(votu_abd), rownames(metadata))) {
  stop("Error: Sample IDs between abundance table and metadata do not match.")
}

detect_rate <- rowMeans(votu_abd > 0)
votu_abd_filtered <- votu_abd[detect_rate >= 0.1, ]

# ==============================================================================
# Batch Effect Correction
# ==============================================================================
fit_adjust_batch <- adjust_batch(
  feature_abd = votu_abd_filtered,  
  batch = "Cohort",
  covariates = "Group",
  data = metadata,
  control = list(
    zero_inflation = TRUE,
    verbose = FALSE
  )
)

votu_abd_adj <- fit_adjust_batch$feature_abd_adj
write.csv(votu_abd_adj, "Adjusted_vOTU_table_for_Analysis.csv", row.names = TRUE)

# ==============================================================================
# Alpha Diversity Analysis (Stratified by Cohort)
# ==============================================================================
metadata$Shannon <- diversity(t(votu_abd_filtered), index = "shannon")

valid_cohorts <- metadata %>%
  group_by(Cohort) %>%
  filter(n_distinct(Group) > 1) %>%
  pull(Cohort) %>%
  unique()

stat_results <- data.frame(
  Cohort = character(),
  Estimate_IBS = numeric(),
  Std_Error = numeric(),
  P_value_Adjusted = numeric(),
  stringsAsFactors = FALSE
)

metadata$Group <- factor(metadata$Group, levels = c("Control", "IBS"))

for (cohort_name in valid_cohorts) {
  
  cohort_data <- metadata %>% filter(Cohort == cohort_name)
  
  model <- lm(Shannon ~ Group + Sequencing_depth, data = cohort_data)
  model_summary <- summary(model)
  group_stat <- model_summary$coefficients["GroupIBS", ]
  
  adj_p_val <- group_stat["Pr(>|t|)"]
  estimate  <- group_stat["Estimate"]
  std_err   <- group_stat["Std. Error"]
  
  stat_results <- rbind(stat_results, data.frame(
    Cohort = cohort_name,
    Estimate_IBS = estimate,
    Std_Error = std_err,
    P_value_Adjusted = adj_p_val,
    stringsAsFactors = FALSE
  ))
  
  p_label <- ifelse(adj_p_val < 0.001, "P < 0.001", sprintf("P = %.3f", adj_p_val))
  
  y_max <- max(cohort_data$Shannon, na.rm = TRUE)
  y_min <- min(cohort_data$Shannon, na.rm = TRUE)
  y_pos <- y_max + 0.1 * (y_max - y_min)
  
  p <- ggplot(cohort_data, aes(x = Group, y = Shannon, fill = Group)) +
    geom_violin(trim = FALSE, alpha = 0.6, color = "black", linewidth = 0.5) +
    geom_jitter(shape = 21, size = 1.8, alpha = 0.8, width = 0.15, color = "black") +
    geom_signif(
      comparisons = list(c("Control", "IBS")),
      annotations = p_label,
      y_position = y_pos,
      tip_length = 0.02,
      textsize = 4,
      vjust = -0.2
    ) +
    scale_fill_manual(values = c("Control" = "#4DBBD5FF", "IBS" = "#E64B35FF")) +
    theme_classic() +
    labs(x = cohort_name, y = "Shannon Index") +
    theme(
      legend.position = c(0.85, 0.85),
      legend.title = element_blank(),
      legend.background = element_rect(fill = "transparent"),
      axis.title.x = element_text(size = 14, face = "bold", margin = margin(t = 10)),
      axis.title.y = element_text(size = 13, face = "bold"),
      axis.text = element_text(size = 11, color = "black")
    ) +
    ggtitle(NULL)
  
  tiff_filename <- paste0("Shannon_Violin_", cohort_name, ".tiff")
  ggsave(filename = tiff_filename, plot = p, device = "tiff", 
         width = 4.5, height = 5, dpi = 300, compression = "lzw")
}

write.csv(metadata, "Shannon_Index_All_Samples.csv", row.names = TRUE)
write.csv(stat_results, "Shannon_Adjusted_Comparison_Results.csv", row.names = FALSE)

# ==============================================================================
# Beta Diversity & ANOSIM Analysis (Stratified by Cohort)
# ==============================================================================
votu_abd_adj_pos <- votu_abd_adj
votu_abd_adj_pos[votu_abd_adj_pos < 0] <- 0
adj_matrix_t <- t(votu_abd_adj_pos)

common_samples <- intersect(rownames(adj_matrix_t), rownames(metadata))
adj_matrix_t <- adj_matrix_t[common_samples, , drop = FALSE]
metadata_beta <- metadata[common_samples, , drop = FALSE]
metadata_beta$Group <- factor(metadata_beta$Group, levels = c("Control", "IBS"))

valid_cohorts <- metadata_beta %>%
  group_by(Cohort) %>%
  filter(n_distinct(Group) > 1) %>% 
  pull(Cohort) %>%
  unique()

anosim_results <- data.frame(
  Cohort = character(),
  ANOSIM_R = numeric(),
  P_value = numeric(),
  stringsAsFactors = FALSE
)

for (cohort_name in valid_cohorts) {
  
  cohort_meta <- metadata_beta %>% filter(Cohort == cohort_name)
  cohort_samples <- rownames(cohort_meta)
  cohort_matrix <- adj_matrix_t[cohort_samples, , drop = FALSE]
  cohort_matrix <- cohort_matrix[, colSums(cohort_matrix) > 0, drop = FALSE]
  
  bc_dist <- vegdist(cohort_matrix, method = "bray")
  
  set.seed(123)
  anosim_res <- anosim(bc_dist, grouping = cohort_meta$Group, permutations = 999)
  r_stat <- round(anosim_res$statistic, 4)
  p_val <- anosim_res$signif
  
  anosim_results <- rbind(anosim_results, data.frame(
    Cohort = cohort_name,
    ANOSIM_R = r_stat,
    P_value = p_val,
    stringsAsFactors = FALSE
  ))
  
  p_label_anosim <- ifelse(p_val < 0.001, "P < 0.001", sprintf("P = %.3f", p_val))
  annotation_text <- sprintf("ANOSIM:\nR = %.3f\n%s", r_stat, p_label_anosim)
  
  pcoa <- cmdscale(bc_dist, k = 2, eig = TRUE)
  pc1_var <- round(pcoa$eig[1] / sum(pcoa$eig) * 100, 2)
  pc2_var <- round(pcoa$eig[2] / sum(pcoa$eig) * 100, 2)
  
  plot_data <- data.frame(
    Sample = rownames(pcoa$points),
    PC1 = pcoa$points[, 1],
    PC2 = pcoa$points[, 2]
  )
  plot_data <- merge(plot_data, cohort_meta, by.x = "Sample", by.y = "row.names")
  
  x_pos <- min(plot_data$PC1) - 0.03 * (max(plot_data$PC1) - min(plot_data$PC1))
  y_pos <- min(plot_data$PC2) - 0.03 * (max(plot_data$PC2) - min(plot_data$PC2))
  
  p_pcoa <- ggplot(plot_data, aes(x = PC1, y = PC2, color = Group, fill = Group)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey70", linewidth = 0.4) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey70", linewidth = 0.4) +
    stat_ellipse(level = 0.95, geom = "polygon", alpha = 0.08, show.legend = FALSE) +
    stat_ellipse(level = 0.95, geom = "path", linewidth = 0.8, show.legend = FALSE) +
    geom_point(size = 2.2, alpha = 0.85, shape = 21, color = "black", stroke = 0.4) +
    scale_fill_manual(values = c("Control" = "#4DBBD5FF", "IBS" = "#E64B35FF")) +
    scale_color_manual(values = c("Control" = "#4DBBD5FF", "IBS" = "#E64B35FF")) +
    labs(
      x = sprintf("PCoA1 (%.2f%%)\nCohort: %s", pc1_var, cohort_name),
      y = sprintf("PCoA2 (%.2f%%)", pc2_var)
    ) +
    theme_classic() +
    theme(
      legend.position = c(0.85, 0.85),
      legend.title = element_blank(),
      legend.background = element_rect(fill = "transparent", color = NA),
      legend.key = element_rect(fill = "transparent", color = NA),
      legend.key.size = unit(0.4, "cm"),
      legend.text = element_text(size = 9),
      axis.title = element_text(size = 12, face = "bold"),
      axis.text = element_text(size = 10, color = "black")
    ) +
    annotate("text", x = x_pos, y = y_pos, 
             label = annotation_text, hjust = 0, vjust = 0, size = 3.5, fontface = "italic") +
    ggtitle(NULL)
  
  tiff_filename <- paste0("Beta_PCoA_ANOSIM_", cohort_name, ".tiff")
  ggsave(filename = tiff_filename, plot = p_pcoa, device = "tiff",
         width = 5, height = 5, dpi = 300, compression = "lzw")
}

write.csv(anosim_results, "Beta_Diversity_ANOSIM_Results.csv", row.names = FALSE)

# ==============================================================================
# Pooled Analysis (All Cohorts Combined)
# ==============================================================================
num_cores <- 6

votu_abd_adj <- read.csv("Adjusted_vOTU_table_for_Analysis.csv", row.names = 1, check.names = FALSE)

common_samples <- intersect(rownames(metadata), colnames(votu_abd_adj))
votu_abd_adj <- votu_abd_adj[, common_samples, drop = FALSE]
metadata_pooled <- metadata[common_samples, , drop = FALSE]
metadata_pooled$Group <- factor(metadata_pooled$Group, levels = c("Control", "IBS"))

# Part A: Pooled Shannon Index
metadata_pooled$Shannon <- diversity(t(votu_abd_filtered[, common_samples]), index = "shannon")

model_pooled <- lm(Shannon ~ Group + Sequencing_depth, data = metadata_pooled)
model_summary_pooled <- summary(model_pooled)

group_stat_pooled <- model_summary_pooled$coefficients["GroupIBS", ]
adj_p_val_pooled <- group_stat_pooled["Pr(>|t|)"]
estimate_pooled  <- group_stat_pooled["Estimate"]

p_label_pooled <- ifelse(adj_p_val_pooled < 0.001, "P < 0.001", sprintf("P = %.3f", adj_p_val_pooled))

y_max_p <- max(metadata_pooled$Shannon, na.rm = TRUE)
y_min_p <- min(metadata_pooled$Shannon, na.rm = TRUE)
y_pos_p <- y_max_p + 0.1 * (y_max_p - y_min_p)

p_pooled_shannon <- ggplot(metadata_pooled, aes(x = Group, y = Shannon, fill = Group)) +
  geom_violin(trim = FALSE, alpha = 0.6, color = "black", linewidth = 0.5) +
  geom_jitter(shape = 21, size = 1.8, alpha = 0.8, width = 0.15, color = "black") +
  geom_signif(
    comparisons = list(c("Control", "IBS")),
    annotations = p_label_pooled,
    y_position = y_pos_p,
    tip_length = 0.02,
    textsize = 4,
    vjust = -0.2
  ) +
  scale_fill_manual(values = c("Control" = "#4DBBD5FF", "IBS" = "#E64B35FF")) +
  theme_classic() +
  labs(x = "All Cohorts Pooled (IBS vs HC)", y = "Shannon Index") +
  theme(
    legend.position = c(0.85, 0.85),
    legend.title = element_blank(),
    legend.background = element_rect(fill = "transparent", color = NA),
    axis.title.x = element_text(size = 13, face = "bold", margin = margin(t = 10)),
    axis.title.y = element_text(size = 13, face = "bold"),
    axis.text = element_text(size = 11, color = "black")
  ) +
  ggtitle(NULL)

ggsave(filename = "Shannon_Violin_Pooled_All_Cohorts.tiff", plot = p_pooled_shannon, device = "tiff", 
       width = 4.5, height = 5, dpi = 300, compression = "lzw")

# Part B: Pooled Beta Diversity & ANOSIM Analysis
votu_abd_adj_pos <- votu_abd_adj
votu_abd_adj_pos[votu_abd_adj_pos < 0] <- 0
adj_matrix_pooled_t <- t(votu_abd_adj_pos)

bc_dist_pooled <- vegdist(adj_matrix_pooled_t, method = "bray")

set.seed(123)
anosim_pooled <- anosim(bc_dist_pooled, grouping = metadata_pooled$Group, permutations = 999, parallel = num_cores)
r_stat_pooled <- round(anosim_pooled$statistic, 4)
p_val_anosim_pooled <- anosim_pooled$signif

p_label_anosim_pooled <- ifelse(p_val_anosim_pooled < 0.001, "P < 0.001", sprintf("P = %.3f", p_val_anosim_pooled))
annotation_text_pooled <- sprintf("ANOSIM (Pooled):\nR = %.3f\n%s", r_stat_pooled, p_label_anosim_pooled)

pcoa_pooled <- cmdscale(bc_dist_pooled, k = 2, eig = TRUE)
pc1_var_p <- round(pcoa_pooled$eig[1] / sum(pcoa_pooled$eig) * 100, 2)
pc2_var_p <- round(pcoa_pooled$eig[2] / sum(pcoa_pooled$eig) * 100, 2)

plot_data_pooled <- data.frame(
  Sample = rownames(pcoa_pooled$points),
  PC1 = pcoa_pooled$points[, 1],
  PC2 = pcoa_pooled$points[, 2]
)
plot_data_pooled <- merge(plot_data_pooled, metadata_pooled, by.x = "Sample", by.y = "row.names")

x_pos_p <- min(plot_data_pooled$PC1) - 0.03 * (max(plot_data_pooled$PC1) - min(plot_data_pooled$PC1))
y_pos_p <- min(plot_data_pooled$PC2) - 0.03 * (max(plot_data_pooled$PC2) - min(plot_data_pooled$PC2))

p_pcoa_pooled <- ggplot(plot_data_pooled, aes(x = PC1, y = PC2, color = Group, fill = Group)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey70", linewidth = 0.4) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey70", linewidth = 0.4) +
  stat_ellipse(level = 0.95, geom = "polygon", alpha = 0.08, show.legend = FALSE) +
  stat_ellipse(level = 0.95, geom = "path", linewidth = 0.8, show.legend = FALSE) +
  geom_point(size = 2.2, alpha = 0.85, shape = 21, color = "black", stroke = 0.4) +
  scale_fill_manual(values = c("Control" = "#4DBBD5FF", "IBS" = "#E64B35FF")) +
  scale_color_manual(values = c("Control" = "#4DBBD5FF", "IBS" = "#E64B35FF")) +
  labs(
    x = sprintf("PCoA1 (%.2f%%)\nAll Cohorts Pooled", pc1_var_p),
    y = sprintf("PCoA2 (%.2f%%)", pc2_var_p)
  ) +
  theme_classic() +
  theme(
    legend.position = c(0.85, 0.85),
    legend.title = element_blank(),
    legend.background = element_rect(fill = "transparent", color = NA),
    legend.key = element_rect(fill = "transparent", color = NA),
    legend.key.size = unit(0.4, "cm"),
    legend.text = element_text(size = 9),
    axis.title = element_text(size = 12, face = "bold"),
    axis.text = element_text(size = 10, color = "black")
  ) +
  annotate("text", x = x_pos_p, y = y_pos_p, 
           label = annotation_text_pooled, hjust = 0, vjust = 0, size = 3.5, fontface = "italic") +
  ggtitle(NULL)

ggsave(filename = "Beta_PCoA_ANOSIM_Pooled_All_Cohorts.tiff", plot = p_pcoa_pooled, device = "tiff",
       width = 5, height = 5, dpi = 300, compression = "lzw")