# supp_fig9_reordered.R  -  Supp. Fig. S9 (based on Aaron's supp_fig_divergence_combined.R)
# One figure for all conditions, replacing the five per-condition divergence plots (old S10-S14).
#   A  scatter of the standardised difference against genome-wide variant count (log scale),
#      one panel per condition (columns) and fitness metric (rows)
#   B  heatmap of Spearman rho for every divergence metric x condition x fitness metric
#
# Needs: total_location_df  (strain, condition, method, average, pool) from worldmapv2.R
#        wild_isolate_variants.csv            (Lee et al. 2021 divergence metrics)
#        (swept-haplotype fraction left out: include_swept <- FALSE)

library(ggplot2)
library(dplyr)
library(tidyr)
library(cowplot)

include_swept <- FALSE  # the five Lee et al. divergence metrics only (no swept-haplotype file)

pool_colors <- c("pool1" = "purple", "pool2" = "green", "pool3" = "orange", "control" = "pink")
# Same pathogen order and names as Figure 2 (species in italics, parsed as plotmath)
condition_labels <- c("PA"   = "italic('P. aeruginosa')~PA14",
                      "PV"   = "italic('P. vranovensis')~BIGb446",
                      "M395" = "italic('P. canadensis')~MYb395",
                      "M114" = "italic('P. poae')~MYb114",
                      "M117" = "italic('P. poae')~MYb117")
condition_strips <- c("PA"   = "atop(italic('P. aeruginosa'), PA14)",
                      "PV"   = "atop(italic('P. vranovensis'), BIGb446)",
                      "M395" = "atop(italic('P. canadensis'), MYb395)",
                      "M114" = "atop(italic('P. poae'), MYb114)",
                      "M117" = "atop(italic('P. poae'), MYb117)")
method_labels <- c("AUC" = "AUC", "regression" = "Slope")

# ---- data -------------------------------------------------------------------
div <- read.csv("wild_isolate_variants.csv", check.names = TRUE, fileEncoding = "UTF-8-BOM")
names(div)[1] <- "strain"
metric_cols <- c("Genome.wide.variants"               = "Genome-wide variants",
                 "Divergent.region.variants"          = "Divergent-region variants",
                 "Hyper.divergent.genome..kb."        = "Hyper-divergent genome (kb)",
                 "Fraction.hyper.divergent"           = "Fraction hyper-divergent",
                 "Fraction.divergent.region.variants" = "Fraction divergent-region variants")
div <- div[, c("strain", names(metric_cols))]
if (include_swept) {
  div <- dplyr::left_join(div, read.csv("swept_fraction_by_strain.csv"), by = "strain")
  metric_cols <- c(metric_cols, "swept_fraction" = "Swept-haplotype fraction")
}

fit <- total_location_df %>%
  dplyr::filter(condition != "MO", method %in% c("AUC", "regression")) %>%
  dplyr::mutate(condition = factor(condition, levels = names(condition_labels)),
                method    = factor(method, levels = names(method_labels))) %>%
  dplyr::inner_join(div, by = "strain")

# ---- Spearman for every metric x condition x method ---------------------------
div_spearman <- fit %>%
  tidyr::pivot_longer(dplyr::all_of(names(metric_cols)), names_to = "metric", values_to = "value") %>%
  dplyr::filter(!is.na(value), !is.na(average)) %>%
  dplyr::group_by(metric, condition, method) %>%
  dplyr::summarise(n   = dplyr::n(),
                   rho = suppressWarnings(cor(value, average, method = "spearman")),
                   p   = suppressWarnings(cor.test(value, average, method = "spearman", exact = FALSE)$p.value),
                   .groups = "drop") %>%
  dplyr::mutate(p_adjusted = p.adjust(p, method = "BH"),          # across every test in the figure
                metric     = factor(metric_cols[metric], levels = rev(unname(metric_cols))),
                label      = sprintf("%.2f%s", rho, ifelse(p_adjusted < 0.05, "*", "")))

# ---- A: scatter grid ----------------------------------------------------------
panel_stats <- div_spearman %>%
  dplyr::filter(metric == "Genome-wide variants") %>%
  dplyr::mutate(text = sprintf("rho == %.2f*','~~italic(p) == %s", rho,
                               ifelse(p < 0.001, sprintf("%.0e", p), sprintf("%.2f", p))))
panel_stats$text <- gsub("e-0?", " %*% 10^-", panel_stats$text)

p_scatter <- ggplot(fit, aes(x = Genome.wide.variants, y = average)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_point(aes(color = pool), size = 1.1, alpha = 0.6, stroke = 0) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "grey25", linewidth = 0.4) +
  geom_text(data = panel_stats, aes(x = Inf, y = Inf, label = text), parse = TRUE,
            hjust = 1.05, vjust = 1.4, size = 6 / .pt) +
  facet_grid(method ~ condition, scales = "free_y",
             labeller = labeller(condition = as_labeller(condition_strips, label_parsed),
                                 method = as_labeller(method_labels))) +
  scale_x_log10(breaks = c(1e5, 2e5, 4e5), labels = c("100k", "200k", "400k")) +
  scale_color_manual(values = pool_colors, name = "Pool") +
  labs(x = "Genome-wide variants (log scale)", y = "Standardised difference vs.\nuninfected control") +
  theme_bw(base_size = 7) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(linewidth = 0.2),
        strip.background = element_rect(fill = "grey85"),
        strip.text = element_text(face = "bold", size = 7),
        legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
        legend.key.size = unit(3, "mm")) +
  guides(color = guide_legend(override.aes = list(size = 2, alpha = 1)))

# ---- B: heatmap of rho --------------------------------------------------------
p_heat <- ggplot(div_spearman, aes(x = condition, y = metric, fill = rho)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = label, fontface = ifelse(p_adjusted < 0.05, "bold", "plain")), size = 6 / .pt) +
  facet_grid(. ~ method, labeller = labeller(method = method_labels)) +
  scale_x_discrete(labels = function(x) parse(text = condition_labels[x]), expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                       limits = c(-0.5, 0.5), oob = scales::squish,
                       name = expression("Spearman " * rho)) +
  labs(x = NULL, y = NULL) +
  theme_bw(base_size = 7) +
  theme(panel.grid = element_blank(),
        strip.background = element_rect(fill = "grey85"),
        strip.text = element_text(face = "bold", size = 7),
        axis.text.x = element_text(angle = 30, hjust = 1),
        legend.key.height = unit(3, "mm"), legend.key.width = unit(8, "mm"),
        legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))

divergence_combined <- cowplot::plot_grid(p_scatter, p_heat, ncol = 1, rel_heights = c(1.35, 1),
                                          labels = c("A", "B"), label_size = 10,
                                          label_fontface = "plain")   # same letter style as the other figures

ggsave("supp_fig9.pdf", divergence_combined,
       width = 180, height = 170, units = "mm", device = cairo_pdf)

# ---- objects for supp_data.R --------------------------------------------------------------
data_supp9_divergence  <- fit %>%
  dplyr::select(strain, pool, condition, method, standardised_difference = average,
                dplyr::all_of(names(metric_cols)))
stats_supp9_divergence <- div_spearman %>%
  dplyr::mutate(metric = as.character(metric)) %>%
  dplyr::select(metric, condition, method, n, spearman_rho = rho, p_unadj = p, p_adjusted_BH = p_adjusted)
