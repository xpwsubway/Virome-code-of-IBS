# ==============================================================================
# Environment Setup & Package Loading
# ==============================================================================
library(vegan)
library(dplyr)
library(ggplot2)
library(tidyr)
library(maaslin3)
library(patchwork)
library(utils)

# ==============================================================================
# Data Preprocessing & Sample Selection
# ==============================================================================
votu_abd_raw <- read.csv("vOTU_table.csv", row.names = 1, check.names = FALSE)
metadata <- read.csv("metadata.csv", row.names = 1, check.names = FALSE)

target_cohorts <- c("Hong_Kong_China", "Cambridge_UK", "Christchurch_New_Zealand")

target_meta <- metadata %>%
  filter(Cohort %in% target_cohorts) %>%
  filter(Disease_Status %in% c("Healthy_controls", "IBS_D"))

target_meta$Cohort <- factor(target_meta$Cohort, levels = target_cohorts)
target_meta$Disease_Status <- factor(target_meta$Disease_Status, levels = c("Healthy_controls", "IBS_D"))

target_samples <- rownames(target_meta)
target_matrix_raw <- votu_abd_raw[, target_samples, drop = FALSE]

target_meta$Group_Combo <- as.factor(paste(target_meta$Cohort, target_meta$Disease_Status, sep = "_"))

# ==============================================================================
# Beta Diversity Analysis (ANOSIM) & PCoA Plotting
# ==============================================================================
detect_rate <- rowMeans(target_matrix_raw > 0)
votu_abd_beta_filtered <- target_matrix_raw[detect_rate >= 0.2, ]
votu_abd_beta_filtered[votu_abd_beta_filtered < 0] <- 0
votu_abd_beta_filtered <- votu_abd_beta_filtered[rowSums(votu_abd_beta_filtered) > 0, , drop = FALSE]

bc_dist <- vegdist(t(votu_abd_beta_filtered), method = "bray")

set.seed(123)
anosim_res <- anosim(bc_dist, grouping = target_meta$Group_Combo, permutations = 999)

anosim_df <- data.frame(
  Test = "Global_Group_Combo",
  Statistic_R = round(anosim_res$statistic, 4),
  P_value = anosim_res$signif
)
write.csv(anosim_df, "MultiRegion_Interaction_ANOSIM_Results.csv", row.names = FALSE)

pcoa <- cmdscale(bc_dist, k = 2, eig = TRUE)
plot_data_pcoa <- data.frame(Sample = rownames(pcoa$points), PC1 = pcoa$points[, 1], PC2 = pcoa$points[, 2])
plot_data_pcoa <- merge(plot_data_pcoa, target_meta, by.x = "Sample", by.y = "row.names")

p_label_beta <- ifelse(anosim_res$signif < 0.001, "P < 0.001", sprintf("P = %.3f", anosim_res$signif))
annot_beta <- sprintf("ANOSIM\nR = %.3f\n%s", anosim_res$statistic, p_label_beta)

p_beta <- ggplot(plot_data_pcoa, aes(x = PC1, y = PC2, color = Group_Combo, fill = Group_Combo, shape = Cohort)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey70") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey70") +
  stat_ellipse(level = 0.95, geom = "polygon", alpha = 0.1, show.legend = FALSE) +
  stat_ellipse(level = 0.95, geom = "path", linewidth = 1, show.legend = FALSE) +
  geom_point(size = 2.5, alpha = 0.8) +
  theme_classic() +
  labs(title = "Multi-Region IBS-D Heterogeneity (PCoA)",
       x = sprintf("PCoA1 (%.1f%%)", pcoa$eig[1]/sum(pcoa$eig)*100), 
       y = sprintf("PCoA2 (%.1f%%)", pcoa$eig[2]/sum(pcoa$eig)*100)) +
  theme(
    legend.position = "right",
    legend.background = element_rect(fill = "transparent", color = NA),
    legend.key = element_rect(fill = "transparent", color = NA),
    legend.title = element_blank()
  ) +
  annotate("text", x = min(plot_data_pcoa$PC1), y = min(plot_data_pcoa$PC2), 
           label = annot_beta, hjust = 0, vjust = 0, size = 4, fontface = "italic")

ggsave("MultiRegion_Interaction_Beta_PCoA.tiff", plot = p_beta, width = 8, height = 5.5, dpi = 300, compression = "lzw")

# ==============================================================================
# Differential Abundance Analysis (MaAsLin3)
# ==============================================================================
fit_maaslin <- maaslin3(
  input_data = target_matrix_raw,
  input_metadata = target_meta,
  output = "MaAsLin3_MultiRegion_Output",
  formula = "~ Sequencing_depth + Cohort * Disease_Status",
  reference = "Cohort,Hong_Kong_China;Disease_Status,Healthy_controls", 
  min_prevalence = 0.2,
  evaluate_only = "abundance",
  warn_prevalence = FALSE,
  normalization = "TSS", 
  transform = "LOG",
  standardize = FALSE
)

maaslin_res <- fit_maaslin$fit_data_abundance$results
multi_interaction_hits <- maaslin_res %>%
  filter(grepl(":", name)) %>% 
  arrange(qval_individual)

write.csv(multi_interaction_hits, "MaAsLin3_MultiRegion_Interaction_Significant_vOTUs.csv", row.names = FALSE)

if(nrow(multi_interaction_hits) > 0 && multi_interaction_hits$qval_individual[1] < 0.1) {
  top_feature <- multi_interaction_hits$feature[1]
  tss_matrix <- apply(target_matrix_raw, 2, function(x) x / sum(x))
  plot_box_data <- target_meta %>%
    mutate(Abundance = tss_matrix[top_feature, rownames(target_meta)])
  
  p_box <- ggplot(plot_box_data, aes(x = Cohort, y = Abundance, fill = Disease_Status)) +
    geom_boxplot(alpha = 0.7, outlier.shape = NA) +
    geom_point(position = position_jitterdodge(jitter.width = 0.2), size = 1.5, alpha = 0.6) +
    scale_fill_manual(values = c("Healthy_controls" = "#4DBBD5FF", "IBS_D" = "#E64B35FF")) +
    theme_classic() +
    labs(title = paste0("Multi-Region Specific Biomarker:\n", top_feature),
         y = "Relative Abundance (TSS)", x = "Cohort / Region") +
    theme(
      legend.position = "top",
      legend.background = element_rect(fill = "transparent", color = NA),
      plot.title = element_text(face = "bold", hjust = 0.5),
      axis.text.x = element_text(angle = 15, hjust = 1)
    )
  
  ggsave("MultiRegion_Top1_Interaction_Biomarker.tiff", plot = p_box, width = 6, height = 5.5, dpi = 300, compression = "lzw")
}

# ==============================================================================
# Target vOTU Extraction Pipeline
# ==============================================================================
sig_res <- fit_maaslin$fit_data_abundance$results
if (!"feature" %in% colnames(sig_res) && "VOTU" %in% colnames(sig_res)) {
  sig_res <- sig_res %>% rename(feature = VOTU)
}

target_sig_features <- sig_res %>%
  filter(
    qval_individual < 0.05 & 
      name %in% c("Disease_StatusIBS_D", 
                  "CohortCambridge_UK:Disease_StatusIBS_D", 
                  "CohortChristchurch_New_Zealand:Disease_StatusIBS_D")
  ) %>%
  pull(feature) %>%
  unique()

all_res <- sig_res
extracted_results <- all_res %>%
  filter(
    feature %in% target_sig_features,
    name %in% c("Disease_StatusIBS_D", 
                "CohortCambridge_UK:Disease_StatusIBS_D", 
                "CohortChristchurch_New_Zealand:Disease_StatusIBS_D")
  )

if (file.exists("PhaGCN_taxonomy.tsv")) {
  tax_df <- read.csv("PhaGCN_taxonomy.tsv", sep = "\t", header = TRUE)
  colnames(tax_df)[1] <- "feature"
  tax_col_name <- intersect(c("taxonomy", "group"), colnames(tax_df))
  if(length(tax_col_name) > 0) {
    tax_df <- tax_df %>% rename(taxonomy = !!tax_col_name[1])
  } else {
    colnames(tax_df)[2] <- "taxonomy"
  }
  
  extracted_results <- extracted_results %>%
    left_join(tax_df %>% select(feature, taxonomy), by = "feature")
}

output_filename <- "Extracted_All_Significant_vOTU_Target_Results.csv"
write.csv(extracted_results, output_filename, row.names = FALSE)

# ==============================================================================
# Taxonomy Annotation & Label Formatting
# ==============================================================================
ext_res <- read.csv("Extracted_All_Significant_vOTU_Target_Results.csv")

if (!"VOTU" %in% colnames(sig_res)) sig_res <- sig_res %>% rename(VOTU = feature)
if (!"VOTU" %in% colnames(ext_res)) ext_res <- ext_res %>% rename(VOTU = feature)

sig_res_mapped <- sig_res %>%
  filter(qval_individual < 0.05) %>%
  mutate(
    Cohort = case_when(
      name == "Disease_StatusIBS_D" ~ "Hong Kong (CN)",
      name == "CohortCambridge_UK:Disease_StatusIBS_D" ~ "Cambridge (UK)",
      name == "CohortChristchurch_New_Zealand:Disease_StatusIBS_D" ~ "Christchurch (NZ)",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(Cohort))

if (file.exists("PhaGCN_taxonomy.tsv")) {
  tax_df <- read.csv("PhaGCN_taxonomy.tsv", sep = "\t", header = TRUE)
  colnames(tax_df)[1] <- "VOTU"
  colnames(tax_df)[2] <- "taxonomy"
  
  if ("taxonomy" %in% colnames(ext_res)) ext_res <- ext_res %>% select(-taxonomy)
  ext_res <- ext_res %>% left_join(tax_df %>% select(VOTU, taxonomy), by = "VOTU")
  
  if ("taxonomy" %in% colnames(sig_res_mapped)) sig_res_mapped <- sig_res_mapped %>% select(-taxonomy)
  sig_res_mapped <- sig_res_mapped %>% left_join(tax_df %>% select(VOTU, taxonomy), by = "VOTU")
} else {
  ext_res$taxonomy <- NA
  sig_res_mapped$taxonomy <- NA
}

format_label_func <- function(votu, tax) {
  case_when(
    is.na(tax) | tax == "" | tax == "NA" ~ as.character(votu),
    grepl("like", tax, ignore.case = TRUE) ~ paste0(votu, " (Unclassified ", tax, ")"),
    TRUE ~ paste0(votu, " (", tax, ")")
  )
}

sig_res_mapped <- sig_res_mapped %>%
  mutate(
    taxonomy = as.character(taxonomy),
    formatted_label = format_label_func(VOTU, taxonomy)
  )

ext_res_annotated <- ext_res %>%
  mutate(
    taxonomy = as.character(taxonomy),
    formatted_label = format_label_func(VOTU, taxonomy),
    Source_Cohort = case_when(
      name == "Disease_StatusIBS_D" ~ "Hong Kong (CN)",
      name == "CohortCambridge_UK:Disease_StatusIBS_D" ~ "Cambridge (UK)",
      name == "CohortChristchurch_New_Zealand:Disease_StatusIBS_D" ~ "Christchurch (NZ)",
      TRUE ~ "Other"
    )
  )

cohort_colors <- c(
  "Hong Kong (CN)" = "#3B4992FF", 
  "Cambridge (UK)" = "#EE0000FF", 
  "Christchurch (NZ)" = "#008B45FF"
)

cohorts_to_plot <- c("Hong Kong (CN)", "Cambridge (UK)", "Christchurch (NZ)")

# ==============================================================================
# Full Significant vOTUs Forest Plots (Highlighted by Cohort)
# ==============================================================================
for (target_cohort in cohorts_to_plot) {
  top_votus_current <- sig_res_mapped %>%
    filter(Cohort == target_cohort) %>%
    group_by(Cohort) %>%
    group_modify(~ {
      df_pos <- .x %>% slice_max(order_by = coef, n = 10000, with_ties = FALSE)
      df_neg <- .x %>% slice_min(order_by = coef, n = 10000, with_ties = FALSE)
      bind_rows(df_pos, df_neg)
    }) %>%
    ungroup() %>%
    pull(VOTU) %>%
    unique()
  
  if (length(top_votus_current) == 0) next
  
  plot_data <- ext_res_annotated %>%
    filter(VOTU %in% top_votus_current, Source_Cohort != "Other") %>%
    mutate(Is_Target = ifelse(Source_Cohort == target_cohort, "Target", "Other"))
  
  baseline_order <- plot_data %>%
    filter(Source_Cohort == target_cohort) %>%
    group_by(formatted_label) %>%
    summarise(ref_coef = mean(coef, na.rm = TRUE)) %>%
    arrange(ref_coef) %>%
    pull(formatted_label)
  
  plot_data <- plot_data %>%
    mutate(formatted_label = factor(formatted_label, levels = baseline_order)) %>%
    filter(!is.na(formatted_label))
  
  p_cohort_forest <- ggplot(plot_data, aes(x = coef, y = formatted_label, color = Source_Cohort, group = Source_Cohort)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray55", linewidth = 0.5) +
    geom_point(aes(size = Is_Target), position = position_dodge(width = 0.4), alpha = 0.9) +
    scale_size_manual(values = c("Target" = 2.2, "Other" = 1.2), guide = "none") +
    geom_errorbarh(
      aes(xmin = coef - 1.96 * stderr, xmax = coef + 1.96 * stderr, linewidth = Is_Target),
      height = 0.15,
      position = position_dodge(width = 0.4),
      alpha = 0.85
    ) +
    scale_linewidth_manual(values = c("Target" = 0.9, "Other" = 0.3), guide = "none") +
    scale_color_manual(values = cohort_colors) +
    theme_bw(base_size = 8) +
    labs(
      title = sprintf("All Significant vOTUs Multi-Cohort Comparison (Highlighted: %s)", target_cohort),
      x = "Effect Size (Regression Coefficient ± 95% CI)",
      y = "vOTU & Taxonomy Annotation",
      color = "Cohort / Region"
    ) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 10),
      axis.text.y = element_text(size = 5.5, face = "italic", color = "black"),
      axis.text.x = element_text(size = 8, face = "bold"),
      legend.position = "bottom",
      legend.title = element_blank(),
      panel.grid.minor = element_blank()
    )
  
  safe_filename_prefix <- gsub("[ ()/]", "_", target_cohort)
  tiff_name <- paste0("Plot_All_Highlighted_Forest_", safe_filename_prefix, ".tiff")
  calculated_height <- max(8, length(baseline_order) * 0.05)
  
  ggsave(filename = tiff_name, plot = p_cohort_forest, width = 10, height = calculated_height, 
         dpi = 300, compression = "lzw", limitsize = FALSE)
}

# ==============================================================================
# Top 20 Targeted Forest Plots (Highlighted by Cohort)
# ==============================================================================
for (target_cohort in cohorts_to_plot) {
  top_votus_current <- sig_res_mapped %>%
    filter(Cohort == target_cohort) %>%
    group_by(Cohort) %>%
    group_modify(~ {
      df_pos <- .x %>% slice_max(order_by = coef, n = 10, with_ties = FALSE)
      df_neg <- .x %>% slice_min(order_by = coef, n = 10, with_ties = FALSE)
      bind_rows(df_pos, df_neg)
    }) %>%
    ungroup() %>%
    pull(VOTU) %>%
    unique()
  
  if (length(top_votus_current) == 0) next
  
  plot_data <- ext_res_annotated %>%
    filter(VOTU %in% top_votus_current, Source_Cohort != "Other") %>%
    mutate(Is_Target = ifelse(Source_Cohort == target_cohort, "Target", "Other"))
  
  baseline_order <- plot_data %>%
    filter(Source_Cohort == target_cohort) %>%
    group_by(formatted_label) %>%
    summarise(ref_coef = mean(coef, na.rm = TRUE)) %>%
    arrange(ref_coef) %>%
    pull(formatted_label)
  
  plot_data <- plot_data %>%
    mutate(formatted_label = factor(formatted_label, levels = baseline_order)) %>%
    filter(!is.na(formatted_label))
  
  p_cohort_forest <- ggplot(plot_data, aes(x = coef, y = formatted_label, color = Source_Cohort, group = Source_Cohort)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray55", linewidth = 0.6) +
    geom_point(aes(size = Is_Target), position = position_dodge(width = 0.4), alpha = 0.9) +
    scale_size_manual(values = c("Target" = 3.0, "Other" = 1.6), guide = "none") +
    geom_errorbarh(
      aes(xmin = coef - 1.96 * stderr, xmax = coef + 1.96 * stderr, linewidth = Is_Target),
      height = 0.2,
      position = position_dodge(width = 0.4),
      alpha = 0.85
    ) +
    scale_linewidth_manual(values = c("Target" = 1.2, "Other" = 0.4), guide = "none") +
    scale_color_manual(values = cohort_colors) +
    theme_bw(base_size = 10) +
    labs(
      title = sprintf("Targeted Multi-Cohort Comparison (Highlighted: %s)", target_cohort),
      x = "Effect Size (Regression Coefficient ± 95% CI)",
      y = "vOTU & Taxonomy Annotation",
      color = "Cohort / Region"
    ) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 11),
      axis.text.y = element_text(size = 7.5, face = "italic", color = "black"),
      axis.text.x = element_text(size = 9, face = "bold"),
      legend.position = "bottom",
      legend.title = element_blank(),
      panel.grid.minor = element_blank()
    )
  
  safe_filename_prefix <- gsub("[ ()/]", "_", target_cohort)
  tiff_name <- paste0("Plot_Highlighted_Forest_", safe_filename_prefix, ".tiff")
  ggsave(filename = tiff_name, plot = p_cohort_forest, width = 9, height = max(6, length(baseline_order) * 0.28), dpi = 300, compression = "lzw")
}

# ==============================================================================
# Composite Side-by-Side Plots (LEFSe Barplot + Forest Plot)
# ==============================================================================
for (target_cohort in cohorts_to_plot) {
  top_votus_df <- sig_res_mapped %>%
    filter(Cohort == target_cohort) %>%
    group_by(Cohort) %>%
    group_modify(~ {
      df_pos <- .x %>% slice_max(order_by = coef, n = 10, with_ties = FALSE)
      df_neg <- .x %>% slice_min(order_by = coef, n = 10, with_ties = FALSE)
      bind_rows(df_pos, df_neg)
    }) %>%
    ungroup() %>%
    distinct(VOTU, .keep_all = TRUE)
  
  top_votus_current <- top_votus_df$VOTU
  if (length(top_votus_current) == 0) next
  
  baseline_order_df <- top_votus_df %>% arrange(coef)
  ordered_labels <- baseline_order_df$formatted_label
  
  lefse_plot_data <- baseline_order_df %>%
    mutate(formatted_label = factor(formatted_label, levels = ordered_labels), Cohort = target_cohort)
  
  p_left_lefse <- ggplot(lefse_plot_data, aes(x = formatted_label, y = coef, fill = Cohort)) +
    geom_col(width = 0.75, alpha = 0.85, color = "black", linewidth = 0.15) +
    coord_flip() +
    scale_fill_manual(values = cohort_colors) +
    geom_hline(yintercept = 0, color = "black", linewidth = 0.5) +
    theme_bw(base_size = 10) +
    labs(title = sprintf("A. %s", target_cohort), x = "vOTU & Taxonomy Annotation", y = "Effect Size (Coefficient)") +
    theme(
      legend.position = "none",
      plot.title = element_text(face = "bold", hjust = 0.5, size = 11),
      axis.text.y = element_text(size = 7.5, face = "italic", color = "black"),
      axis.text.x = element_text(size = 8, face = "bold"),
      panel.grid.minor = element_blank()
    )
  
  forest_plot_data <- ext_res_annotated %>%
    filter(VOTU %in% top_votus_current, Source_Cohort != "Other") %>%
    mutate(
      formatted_label = factor(formatted_label, levels = ordered_labels),
      Is_Target = ifelse(Source_Cohort == target_cohort, "Target", "Other")
    ) %>%
    filter(!is.na(formatted_label))
  
  p_right_forest <- ggplot(forest_plot_data, aes(x = coef, y = formatted_label, color = Source_Cohort, group = Source_Cohort)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray55", linewidth = 0.6) +
    geom_point(aes(size = Is_Target), position = position_dodge(width = 0.4), alpha = 0.9) +
    scale_size_manual(values = c("Target" = 2.8, "Other" = 1.5), guide = "none") +
    geom_errorbarh(
      aes(xmin = coef - 1.96 * stderr, xmax = coef + 1.96 * stderr, linewidth = Is_Target),
      height = 0.2, position = position_dodge(width = 0.4), alpha = 0.85
    ) +
    scale_linewidth_manual(values = c("Target" = 1.1, "Other" = 0.4), guide = "none") +
    scale_color_manual(values = cohort_colors) +
    theme_bw(base_size = 10) +
    labs(title = sprintf("B. Multi-Cohort Comparison (Base: %s)", target_cohort), x = "Effect Size (Coefficient ± 95% CI)", y = "", color = "Cohort / Region") +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 11),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.text.x = element_text(size = 8, face = "bold"),
      legend.position = "bottom",
      legend.title = element_blank(),
      panel.grid.minor = element_blank()
    )
  
  p_combined <- p_left_lefse + p_right_forest + 
    plot_layout(widths = c(1.1, 1.2), guides = "collect") & 
    theme(legend.position = "bottom")
  
  safe_filename_prefix <- gsub("[ ()/]", "_", target_cohort)
  tiff_name <- paste0("Plot_Masterpiece_Combined_", safe_filename_prefix, ".tiff")
  ggsave(filename = tiff_name, plot = p_combined, width = 15, height = max(7, length(ordered_labels) * 0.28), dpi = 300, compression = "lzw")
}

# ==============================================================================
# Master Grand Vertical Plot (3-Cohort Stacking)
# ==============================================================================
plot_list <- list()

for (target_cohort in cohorts_to_plot) {
  top_votus_df <- sig_res_mapped %>%
    filter(Cohort == target_cohort) %>%
    group_by(Cohort) %>%
    group_modify(~ {
      df_pos <- .x %>% slice_max(order_by = coef, n = 10, with_ties = FALSE)
      df_neg <- .x %>% slice_min(order_by = coef, n = 10, with_ties = FALSE)
      bind_rows(df_pos, df_neg)
    }) %>%
    ungroup() %>%
    distinct(VOTU, .keep_all = TRUE)
  
  top_votus_current <- top_votus_df$VOTU
  if (length(top_votus_current) == 0) next
  
  baseline_order_df <- top_votus_df %>% arrange(coef)
  ordered_labels <- baseline_order_df$formatted_label
  
  lefse_plot_data <- baseline_order_df %>%
    mutate(formatted_label = factor(formatted_label, levels = ordered_labels), Cohort = target_cohort)
  
  p_left_lefse <- ggplot(lefse_plot_data, aes(x = formatted_label, y = coef, fill = Cohort)) +
    geom_col(width = 0.75, alpha = 0.85, color = "black", linewidth = 0.15) +
    coord_flip() +
    scale_fill_manual(values = cohort_colors) +
    geom_hline(yintercept = 0, color = "black", linewidth = 0.5) +
    theme_bw(base_size = 9) +
    labs(title = sprintf("%s", target_cohort), x = NULL, y = "Effect Size") +
    theme(
      legend.position = "none",
      plot.title = element_text(face = "bold", hjust = 0.5, size = 10),
      axis.text.y = element_text(size = 7, face = "italic", color = "black"),
      axis.text.x = element_text(size = 8, face = "bold"),
      panel.grid.minor = element_blank()
    )
  
  forest_plot_data <- ext_res_annotated %>%
    filter(VOTU %in% top_votus_current, Source_Cohort != "Other") %>%
    mutate(
      formatted_label = factor(formatted_label, levels = ordered_labels),
      Is_Target = ifelse(Source_Cohort == target_cohort, "Target", "Other")
    ) %>%
    filter(!is.na(formatted_label))
  
  p_right_forest <- ggplot(forest_plot_data, aes(x = coef, y = formatted_label, color = Source_Cohort, group = Source_Cohort)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray55", linewidth = 0.6) +
    geom_point(aes(size = Is_Target), position = position_dodge(width = 0.4), alpha = 0.9) +
    scale_size_manual(values = c("Target" = 2.5, "Other" = 1.3), guide = "none") +
    geom_errorbarh(
      aes(xmin = coef - 1.96 * stderr, xmax = coef + 1.96 * stderr, linewidth = Is_Target),
      height = 0.2, position = position_dodge(width = 0.4), alpha = 0.85
    ) +
    scale_linewidth_manual(values = c("Target" = 1.0, "Other" = 0.35), guide = "none") +
    scale_color_manual(values = cohort_colors) +
    theme_bw(base_size = 9) +
    labs(title = sprintf("Multi-Cohort Comparison (Base: %s)", target_cohort), x = "Effect Size (Coefficient ± 95% CI)", y = NULL, color = "Cohort / Region") +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 10),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.text.x = element_text(size = 8, face = "bold"),
      legend.position = "right",
      legend.title = element_blank(),
      panel.grid.minor = element_blank()
    )
  
  p_sub_combined <- p_left_lefse + p_right_forest + 
    plot_layout(widths = c(1.1, 1.3), guides = "collect")
  
  plot_list[[target_cohort]] <- p_sub_combined
}

if (length(plot_list) > 0) {
  final_grand_plot <- wrap_plots(plot_list, ncol = 1) + 
    plot_annotation(title = "") &
    theme(
      plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
      legend.position = "bottom"
    )
  
  ggsave(filename = "Plot_Grand_Vertical_Masterpiece.tiff", plot = final_grand_plot, 
         width = 12, height = 18, dpi = 300, compression = "lzw")
}