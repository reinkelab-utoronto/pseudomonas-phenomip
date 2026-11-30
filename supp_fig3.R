library(ggplot2)
library(dplyr)
library(patchwork)
library(scales)

pool_colors <- c("pool1" = "purple", "pool2" = "green", "pool3" = "orange", "control" = "pink")

# Full pathogen names (species in italics), in the same order as Figure 2
s3_conditions <- c("PA", "PV", "M395", "M114", "M117")
s3_condition_labels <- c(PA   = "italic('P. aeruginosa')~PA14",
                         PV   = "italic('P. vranovensis')~BIGb446",
                         M395 = "italic('P. canadensis')~MYb395",
                         M114 = "italic('P. poae')~MYb114",
                         M117 = "italic('P. poae')~MYb117")
# Two-line versions for the panel A strips (species over strain)
s3_condition_strips <- c(PA   = "atop(italic('P. aeruginosa'), PA14)",
                         PV   = "atop(italic('P. vranovensis'), BIGb446)",
                         M395 = "atop(italic('P. canadensis'), MYb395)",
                         M114 = "atop(italic('P. poae'), MYb114)",
                         M117 = "atop(italic('P. poae'), MYb117)")
s3_method_labels <- c(AUC = "AUC", regression = "Slope", "AUC z-score" = "AUC", "regression z-score" = "Slope")
s3_labeller <- labeller(condition = as_labeller(s3_condition_strips, label_parsed),
                        method    = as_labeller(s3_method_labels))

# --- Panel A ---
total_correlation_df_forplotting <- total_correlation_df
total_correlation_df_forplotting <- total_correlation_df_forplotting %>%
  filter(!condition == "MO") %>%
  mutate(condition = factor(condition, levels = s3_conditions))

r2_data <- total_correlation_df_forplotting %>%
  group_by(method, condition) %>%
  summarize(r2 = summary(lm(z_R2 ~ z_R1))$r.squared) %>%
  mutate(label = paste0("R² = ", round(r2, 3)))

total_correlation_p <- ggplot(total_correlation_df_forplotting, aes(x = z_R1, y = z_R2, color = pool)) +
  geom_point() +
  geom_smooth(method = "lm", se = FALSE, color = "black", fullrange = FALSE, linewidth = 0.5) +
  facet_grid(method ~ condition, labeller = s3_labeller) +   # pathogens as columns
  scale_color_manual(values = pool_colors, name = "Pool") +
  labs(
    x = "Standardised difference (replicate 1)",
    y = "Standardised difference (replicate 2)"
  ) +
  geom_text(data = r2_data, aes(x = -Inf, y = Inf, label = label),       # top-left corner, clear of the points
            inherit.aes = FALSE, hjust = -0.1, vjust = 1.5, size = 7 / .pt, color = "red") +
  theme_bw(base_size = 8) +
  theme(
    legend.position = "bottom",
    axis.title = element_text(size = 8),
    axis.text = element_text(size = 6),
    strip.text = element_text(size = 8, face = "bold"),
    plot.title = element_text(size = 8, face = "bold"),
    plot.subtitle = element_text(size = 8),
    legend.title = element_text(size = 8),
    legend.text = element_text(size = 6)
  )

# --- Panel B ---
filtered_df_noMO <- filtered_df %>%
  filter(!condition == "MO")

filtered_df_noMO$method <- as.character(filtered_df_noMO$method)
filtered_df_noMO$method[filtered_df_noMO$method == "regression slope"] <- "regression"
filtered_df_noMO$condition <- factor(as.character(filtered_df_noMO$condition), levels = s3_conditions)
# One heatmap per metric, so each colour legend can name its own score
heat_metric <- function(m, legend_name, strip_right) {
  ggplot(filtered_df_noMO %>% filter(method == m), aes(x = condition, y = pool, fill = metric)) +
    geom_tile() +
    # same capped scale as Figure 2 (values beyond +/-10 shown at the ends)
    scale_fill_gradient2(
      low = "blue", mid = "white", high = "red", midpoint = 0,
      limits = c(-10, 10), breaks = c(-10, -5, 0, 5, 10),
      labels = c("\u2264 \u221210", "\u22125", "0", "5", "\u2265 10"),
      oob = squish,
      name = legend_name
    ) +
    scale_x_discrete(labels = function(x) parse(text = s3_condition_labels[x])) +
    facet_grid(strain ~ method, scale = "free", labeller = labeller(method = as_labeller(s3_method_labels))) +
    labs(x = NULL, y = NULL) +
    guides(fill = guide_colourbar(title.position = "top", title.hjust = 0.5)) +
    theme_bw(base_size = 8) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 6),
      axis.text.y = element_text(size = 6),
      axis.title = element_text(size = 8),
      strip.text = element_text(size = 8, face = "bold"),
      strip.text.y = if (strip_right) element_text(size = 7, face = "bold", angle = 0) else element_blank(),   # horizontal so the strain names fit
      strip.background.y = if (strip_right) element_rect() else element_blank(),
      legend.position = "bottom",
      legend.key.width = unit(8, "mm"),
      legend.key.height = unit(2.5, "mm"),
      legend.text = element_text(size = 6),
      legend.title = element_text(size = 8)
    )
}
heat_auc   <- heat_metric("AUC",        "Standardised AUC difference",   strip_right = FALSE)
heat_slope <- heat_metric("regression", "Standardised slope difference", strip_right = TRUE)

# side by side, wrapped as one element so it takes a single panel letter (B)
heat_slope <- heat_slope + theme(plot.margin = margin(5.5, 12, 5.5, 5.5))   # room for the strain labels on the right
controls_heatmap <- wrap_elements(full = heat_auc + heat_slope + plot_layout(nrow = 1))

# --- Patchwork assembly ---
# Panel A takes 2/3 of vertical space, panel B takes 1/3
final_supp_fig3 <- total_correlation_p / controls_heatmap +
  plot_layout(heights = c(1, 0.95)) +
  plot_annotation(tag_levels = 'A') &
  theme(plot.tag = element_text(size = 10, face = "plain"),
        plot.tag.position = "topleft")

# View the result
final_supp_fig3

# Export
#ggsave("supp_fig3.pdf",
#       plot = final_supp_fig3,
#       width = 180,
#       height = 200,
#       units = "mm",
#       device = cairo_pdf)
save_figure(final_supp_fig3, "supp_fig3.pdf", rows = 3)


# ==============================================================================
# Stats for Supp Fig 3A (replicate correlation per method x condition, no MO)
# ==============================================================================

# Stats table: one row per facet
stats_supp3a <- total_correlation_df_forplotting %>%
  dplyr::group_by(method, condition) %>%
  dplyr::summarize(
    n            = sum(complete.cases(z_R1, z_R2)),
    r2           = summary(lm(z_R2 ~ z_R1))$r.squared,   # same R² as the plot labels
    pearson_r    = cor(z_R1, z_R2, use = "complete.obs"),
    pearson_p    = cor.test(z_R1, z_R2)$p.value,
    spearman_rho = cor(z_R1, z_R2, method = "spearman", use = "complete.obs"),
    spearman_p   = cor.test(z_R1, z_R2, method = "spearman", exact = FALSE)$p.value,
    .groups = "drop"
  )

# Normality: z_R1, z_R2 and regression residuals, per facet
normality_supp3a <- total_correlation_df_forplotting %>%
  dplyr::group_by(method, condition) %>%
  dplyr::mutate(residual = resid(lm(z_R2 ~ z_R1, na.action = na.exclude))) %>%
  dplyr::ungroup() %>%
  tidyr::pivot_longer(c(z_R1, z_R2, residual),
                      names_to = "variable", values_to = "value") %>%
  dplyr::group_by(method, condition, variable) %>%
  dplyr::summarize(
    n         = sum(!is.na(value)),
    shapiro_W = unname(safe_shapiro(value)["W"]),
    shapiro_p = unname(safe_shapiro(value)["p"]),
    .groups = "drop"
  )

stats_supp3a
normality_supp3a