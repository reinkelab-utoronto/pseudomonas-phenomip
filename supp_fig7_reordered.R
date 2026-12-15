library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)

# NOTE: This script assumes `merged_pc`, `h2_df`, and `pathogen_name` 
# are already loaded in your environment prior to running.

# pool_colors, cond_colors and label_conditions come from figure_style.R
if (!exists("cond_colors")) source("figure_style.R")

# ==============================================================================
# PANEL A: overall_PCA
# ==============================================================================
merged_pc_noMO <- merged_pc %>%
  filter(!condition == "MO")

R1_normalised_df <- merged_pc_noMO %>%
  filter(replicate_group == "R1") %>%
  group_by(strain, condition, generation) %>%
  summarise(mean_z_score = mean(z_score_value), .groups = "drop") %>%
  mutate(replicate_group = "R1")

R2_normalised_df <- merged_pc_noMO %>%
  filter(replicate_group == "R2") %>%
  group_by(strain, condition, generation) %>%
  summarise(mean_z_score = mean(z_score_value), .groups = "drop") %>%
  mutate(replicate_group = "R2")

mean_normalised_df <- rbind(R1_normalised_df, R2_normalised_df)

wide_df <- mean_normalised_df %>%
  unite("group", condition, generation, replicate_group, sep = "_") %>%
  pivot_wider(names_from = group, values_from = mean_z_score, values_fill = list(z_score_value = 0))

#pca_data <- wide_df %>% select(-strain)
pca_result_overall <- prcomp(pca_data, scale. = TRUE)

variance_explained <- pca_result_overall$sdev^2 / sum(pca_result_overall$sdev^2)

metadata <- data.frame(
  group = colnames(pca_data),
  condition = gsub("^(.*?)_\\d+_R\\d+", "\\1", colnames(pca_data)),
  generation = as.numeric(gsub("^.*?_(\\d+)_R\\d+", "\\1", colnames(pca_data))),
  replicate = gsub("^.*?_\\d+_(R\\d+)", "\\1", colnames(pca_data))
)

pca_loadings_metadata <- cbind(as.data.frame(pca_result_overall$rotation), metadata)

overall_PCA <- ggplot(pca_loadings_metadata, aes(x = PC1, y = PC2, shape = replicate, colour = condition)) +
  geom_point(size = 1.5, alpha = 0.8) +
  scale_condition_colour(name = "Condition") +      # same key as Figure 2
  facet_wrap(~ generation, labeller = as_labeller(function(x) paste("generation", x))) +
  labs(
    x = paste0("PC1 (", round(variance_explained[1] * 100, 2), "%)"),
    y = paste0("PC2 (", round(variance_explained[2] * 100, 2), "%)"),
    shape = "Replicate",
    color = "Condition"
  ) +
  theme_bw(base_size = 8) +
  theme(
    legend.position = "bottom",
    legend.key.size = unit(3, "mm"),
    axis.title = element_text(size = 8),
    axis.text = element_text(size = 6),
    legend.text = element_text(size = 6),
    legend.title = element_text(size = 8),
    strip.text = element_text(size = 8, face = "bold"),
    plot.title = element_text(size = 8, face = "bold")
  )

# ==============================================================================
# DATA PREP
# ==============================================================================
#mean_zscore_df <- merged_pc %>%
#  group_by(strain, condition, generation, pool) %>%
#  summarise(mean_z_score = mean(z_score_value, na.rm = TRUE), .groups = "drop")
#
#merged_pc_G7G9 <- mean_zscore_df %>%
#  pivot_wider(
#    names_from = generation,
#    values_from = mean_z_score,
#    names_prefix = "mean_zscore_G"
#  )
#
## ==============================================================================
## varianceby_PC1p (by condition)
## ==============================================================================
#PC_condition <- c()
#variance_byPC1_cond <- c()
#
#for (each_condition in unique(merged_pc_G7G9$condition)) {
#  condition_data <- merged_pc_G7G9 %>% filter(condition == each_condition)  
#  
#  if(nrow(condition_data) > 0) {
#    pca_result_cond <- prcomp(condition_data[, c("mean_zscore_G7", "mean_zscore_G9")], center = TRUE, scale. = TRUE)
#    
#    std_devs <- pca_result_cond$sdev
#    var_explained_pc1_percent <- ((std_devs[1]^2) / sum(std_devs^2)) * 100
#    
#    PC_condition <- append(PC_condition, each_condition)
#    variance_byPC1_cond <- c(variance_byPC1_cond, var_explained_pc1_percent)
#  }
#}
#
#PCA_stats_cond <- data.frame(
#  condition = PC_condition,
#  variance_explained_by_PC1 = variance_byPC1_cond
#)
#
#varianceby_PC1p_condition <- ggplot(PCA_stats_cond, aes(x = condition, y = variance_explained_by_PC1)) +
#  geom_bar(stat = "identity", position = "dodge") +  
#  geom_text(aes(label = round(variance_explained_by_PC1, 2)), 
#            position = position_dodge(width = 0.9), 
#            vjust = -0.5, size = 5 / .pt) +  
#  labs(
#    y = "Variance explained by PC1"
#  ) +
#  theme_bw(base_size = 8) +
#  theme(
#    legend.position = "none",
#    axis.title = element_text(size = 8),
#    axis.text = element_text(size = 6),
#    axis.text.x = element_text(angle = 45, hjust = 1),
#    plot.title = element_text(size = 8, face = "bold")
#  )
#
## ==============================================================================
##  varianceby_PC1p (by cluster)
## ==============================================================================
#merged_pc_G7G9$cluster <- ifelse(merged_pc_G7G9$condition %in% c("PA", "PV"), "non-MYBs", "MYBs")
#
#merged_pc_G7G9_median_clust <- merged_pc_G7G9 %>%
#  group_by(strain, cluster) %>%
#  summarise(
#    median_zscore_G7 = median(mean_zscore_G7, na.rm = TRUE),
#    median_zscore_G9 = median(mean_zscore_G9, na.rm = TRUE),
#    .groups = "drop"
#  )
#
#cluster_name_list <- c()
#variance_byPC1_clust <- c()
#
#for (each_cluster in unique(merged_pc_G7G9_median_clust$cluster)) {
#  cluster_data <- merged_pc_G7G9_median_clust %>% filter(cluster == each_cluster)
#  
#  if(nrow(cluster_data) > 0) {
#    pca_result_clust <- prcomp(cluster_data[, c("median_zscore_G7", "median_zscore_G9")], center = TRUE, scale. = TRUE)
#    
#    std_devs <- pca_result_clust$sdev
#    var_explained_pc1_percent <- ((std_devs[1]^2) / sum(std_devs^2)) * 100
#    
#    cluster_name_list <- append(cluster_name_list, each_cluster)
#    variance_byPC1_clust <- c(variance_byPC1_clust, var_explained_pc1_percent)
#  }
#}
#
#PCA_stats_clust <- data.frame(
#  cluster_name = cluster_name_list,
#  variance_explained_by_PC1 = variance_byPC1_clust
#)
#
#varianceby_PC1p_cluster <- ggplot(PCA_stats_clust, aes(x = cluster_name, y = variance_explained_by_PC1)) +
#  geom_bar(stat = "identity", position = "dodge") +  
#  geom_text(aes(label = round(variance_explained_by_PC1, 2)), 
#            position = position_dodge(width = 0.9), 
#            vjust = -0.5, size = 5 / .pt) +  
#  labs(
#    y = "Variance explained by PC1",
#    x = "Cluster"
#  ) +
#  theme_bw(base_size = 8) +
#  theme(
#    legend.position = "none",
#    axis.title = element_text(size = 8),
#    axis.text = element_text(size = 6),
#    plot.title = element_text(size = 8, face = "bold")
#  )

# ==============================================================================
# PANEL B: broad-sense heritability per trait, with 95% CIs (Aaron's supp_fig7B_by_trait.R)
# ==============================================================================
# One H2 per pathogen and metric, from all wild isolates together (not one per pool):
#   standardised difference ~ pool + (1 | strain)        (pool is a fixed effect)
#   H2 = strain variance / (strain variance + residual variance)
# 95% CI: percentile bootstrap, resampling strains (both replicates together) within each pool.
# The three control strains are in every pool and are left out (118 wild isolates).
library(lme4)

set.seed(20261124)
n_boot        <- 1000          # bootstrap resamples (a few minutes; lower it while testing)
drop_controls <- TRUE
control_strains <- c("CB4856", "JU1400", "VC20019")
s7_conditions <- c("PA", "PV", "M395", "M114", "M117")        # same order as Figure 2
s7_condition_labels <- c(PA   = "italic('P. aeruginosa')~PA14",
                         PV   = "italic('P. vranovensis')~BIGb446",
                         M395 = "italic('P. canadensis')~MYb395",
                         M114 = "italic('P. poae')~MYb114",
                         M117 = "italic('P. poae')~MYb117")
s7_axis_labels <- function(x) parse(text = s7_condition_labels[as.character(x)])

h2_input <- bind_rows(
  total_auc_df        %>% transmute(strain, pool, condition, z_score, method = "AUC"),
  total_regression_df %>% transmute(strain, pool, condition, z_score, method = "Slope")
) %>%
  filter(condition != "MO") %>%
  filter(!(drop_controls & strain %in% control_strains)) %>%
  mutate(strain_id = paste(strain, pool, sep = "_"))

h2_from_model <- function(df) {
  vc <- as.data.frame(VarCorr(suppressMessages(
    lmer(z_score ~ pool + (1 | strain_id), data = df))))
  vc$vcov[vc$grp == "strain_id"] / sum(vc$vcov)
}

boot_h2 <- function(df) {
  by_strain   <- split(df, df$strain_id)
  strain_pool <- unique(df[, c("strain_id", "pool")])
  ids_by_pool <- split(strain_pool$strain_id, strain_pool$pool)
  replicate(n_boot, {
    ids <- unlist(lapply(ids_by_pool, function(x) sample(x, length(x), replace = TRUE)))
    bs <- bind_rows(lapply(seq_along(ids), function(i) {
      d <- by_strain[[ids[i]]]; d$strain_id <- paste0("b", i); d
    }))
    h2_from_model(bs)
  })
}

# Also used for Data S36 (one row per metric x pathogen: H2 and its 95% CI)
h2_df_supp <- h2_input %>%
  group_by(method, condition) %>%
  group_modify(~ {
    b <- boot_h2(.x)
    data.frame(n_strains = n_distinct(.x$strain_id),
               H2 = h2_from_model(.x),
               ci_low = unname(quantile(b, 0.025)),
               ci_high = unname(quantile(b, 0.975)))
  }) %>%
  ungroup() %>%
  mutate(condition = factor(condition, levels = s7_conditions),
         method = factor(method, levels = c("AUC", "Slope")))

y_floor <- floor(min(h2_df_supp$ci_low) * 10) / 10

total_h2_plot <- ggplot(h2_df_supp, aes(x = condition, y = H2)) +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0.12, linewidth = 0.4) +
  geom_point(size = 1.8) +
  geom_text(aes(y = ci_high, label = sprintf("%.2f", H2)), vjust = -0.8, size = 6 / .pt) +
  facet_grid(~ method) +
  scale_x_discrete(labels = s7_axis_labels) +
  scale_y_continuous(limits = c(0, 1.08), breaks = seq(0, 1, 0.2),
                     expand = expansion(mult = c(0, 0))) +
  labs(y = expression("Broad-sense heritability (" * italic(H)^2 * ")"), x = NULL) +
  theme_bw(base_size = 8) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    axis.title = element_text(size = 8),
    axis.text = element_text(size = 6),
    axis.text.x = element_text(angle = 30, hjust = 1),
    strip.text = element_text(size = 8, face = "bold")
  )

# ==============================================================================
# PANELS C-D: Spearman correlations between pathogens (bacterial part of the former Supp. Fig. S17)
# ==============================================================================
# Standardised AUC (C) and slope (D) differences of the 118 wild isolates, correlated between every
# pair of pathogens. BH correction within each metric (10 pairs); non-significant cells are left blank.
spearman_pairs <- function(df, metric) {
  wide <- df %>% filter(condition %in% s7_conditions) %>%
    dplyr::select(strain, condition, average) %>%
    tidyr::pivot_wider(names_from = condition, values_from = average)
  pairs <- t(combn(s7_conditions, 2))
  out <- bind_rows(lapply(seq_len(nrow(pairs)), function(i) {
    a <- pairs[i, 1]; b <- pairs[i, 2]
    ok <- complete.cases(wide[[a]], wide[[b]])
    ct <- suppressWarnings(cor.test(wide[[a]][ok], wide[[b]][ok], method = "spearman"))
    tibble::tibble(Metric = metric, condition_1 = a, condition_2 = b, n = sum(ok),
                   spearman_rho = unname(ct$estimate), p_unadj = ct$p.value)
  }))
  out %>% mutate(p_adj_BH = p.adjust(p_unadj, method = "BH"),
                 signif = dplyr::case_when(p_adj_BH < 0.001 ~ "***", p_adj_BH < 0.01 ~ "**",
                                           p_adj_BH < 0.05 ~ "*", TRUE ~ "ns"))
}

stats_s7_cor <- bind_rows(
  spearman_pairs(total_correlation_df_auc_no_control,        "AUC"),     # Panel B
  spearman_pairs(total_correlation_df_regression_no_control, "Slope")    # Panel C
)

cor_panel <- function(metric, legend = FALSE) {
  d <- stats_s7_cor %>% filter(Metric == metric) %>%
    mutate(x = factor(condition_2, levels = s7_conditions),
           y = factor(condition_1, levels = rev(s7_conditions)),
           label = ifelse(signif == "ns", "", sprintf("%.2f", spearman_rho)),
           fill_rho = ifelse(signif == "ns", NA, spearman_rho))      # blank = not significant
  ggplot(d, aes(x = x, y = y)) +
    geom_tile(aes(fill = fill_rho), colour = "grey20", linewidth = 0.25) +
    geom_text(aes(label = label), size = 6 / .pt) +
    scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0, limits = c(-1, 1),
                         na.value = "white", name = expression("Spearman's " * rho)) +
    scale_x_discrete(labels = s7_axis_labels, drop = TRUE) +
    scale_y_discrete(labels = s7_axis_labels, drop = TRUE) +
    # (no coord_fixed: the tiles stretch to fill the row)
    labs(x = NULL, y = NULL, title = paste0("Standardised ", ifelse(metric == "AUC", "AUC", "slope"), " difference")) +
    theme_bw(base_size = 8) +
    theme(panel.grid = element_blank(),
          axis.text = element_text(size = 6),
          axis.text.x = element_text(angle = 30, hjust = 1),
          plot.title = element_text(size = 8, face = "plain", hjust = 0.5),
          legend.title = element_text(size = 8), legend.text = element_text(size = 6),
          legend.key.height = unit(3, "mm"), legend.key.width = unit(8, "mm"),
          legend.position = if (legend) "bottom" else "none")
}
cor_auc_plot   <- cor_panel("AUC")
cor_slope_plot <- cor_panel("Slope")

# ==============================================================================
# ASSEMBLE - Patchwork (2 full-width rows: A on top, B on bottom)
# ==============================================================================
# Panels B (varianceby_PC1p_condition) and C (varianceby_PC1p_cluster) removed
# from the layout below. Their generating code above is left untouched in case
# you want them back later. The species tree panel (formerly tagged B here)
# has moved to main_figure1.R.

# Layout: A (PCA) on top, B (heritability) in the middle, C and D (correlations) side by side below

# B and C share one rho colour legend (collected within that row only). C carries its own letter,
# because the B-C row is wrapped as a single element below.
cor_auc_plot   <- cor_panel("AUC",   legend = TRUE)
cor_slope_plot <- cor_panel("Slope", legend = TRUE) +
  labs(tag = "C") +
  theme(plot.tag = element_text(size = 10, face = "plain"), plot.tag.position = "topleft")
cor_row <- cor_auc_plot + cor_slope_plot + plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

# Order follows the Results: the correlations between pathogens come before heritability.
# Each row is wrapped as one element, so that (1) every row gets exactly a third of the page, including
# its axis labels and legends, and (2) rows don't line up their y-axes with each other (B-C's long
# pathogen names would otherwise push A's and D's axis titles and letters far to the left).
# The wrapped rows take A, B and D; C is the tag set by hand on the second correlation panel above.
supp_fig7 <- wrap_elements(full = overall_PCA) +
  wrap_elements(full = cor_row) +
  wrap_elements(full = total_h2_plot) +
  plot_layout(ncol = 1, heights = c(1, 1, 1)) +   # each row gets a third of the page
  plot_annotation(tag_levels = list(c("A", "B", "D"))) &
  theme(plot.tag = element_text(size = 10, face = "plain"),
        plot.tag.position = "topleft")

# Export with settings matching Main Figure 1
ggsave("supp_fig7.pdf",
       plot = supp_fig7,
       width = 180,
       height = 220,
       units = "mm",
       device = cairo_pdf)
