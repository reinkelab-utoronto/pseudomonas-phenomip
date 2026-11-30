# ==============================================================================
# main_figure2_alt.R  -  Figure 2, alternative layout, sized for PLOS Genetics
#
# Based on Aaron's main_figure2_alt.R. Run from the master script after making_zscores.R and
# significance_limma.R (needs total_correlation_df_auc_no_control,
# total_correlation_df_regression_no_control, abundance_df_withg4 and phenomip_significance).
# Writes Figure_2_Final.pdf and the objects used by supp_data.R
# (tree_2a_df, heat_2a_df, four_strain_averaged, normality_2a, fig2_significance).
#
# Dots: strain x pathogen pairs with FDR < fdr_threshold from the moderated t-tests in
# significance_limma.R (AUC block: auc_FDR; Slope block: slope_FDR).
#
# PLOS main-figure requirements this script is built to (journals.plos.org/.../s/figures):
#   format      TIFF (LZW compressed, flattened, RGB 8 bit, no alpha) or EPS
#   width       6.68 - 19.05 cm  (789 - 2250 px at 300 dpi)
#   height      <= 22.23 cm      (2625 px at 300 dpi)
#   resolution  300 - 600 dpi
#   file size   < 10 MB
#   text        Arial, Times or Symbol only, 8 - 12 pt
#   file name   Fig2.tif ; no figure number, title or caption inside the file
# ==============================================================================
library(ggplot2); library(dplyr); library(tidyr); library(patchwork); library(scales); library(ggdendro)

# ---- settings ----------------------------------------------------------------
pdf_file      <- "Figure_2_Final.pdf"
fig_width_mm  <- FIG_WIDTH_MM   # figure_style.R
fig_height_mm <- fig_height(3)  # 3 rows of panels
fig_dpi       <- 600        # PLOS allows 300 - 600; 600 is advised for small text and line art
fig_font      <- FIG_FONT   # figure_style.R ("" = device default; set it there for submission)
txt           <- FIG_BASE_SIZE  # titles, strip and legend titles (figure_style.R)
txt_small     <- FIG_SMALL_SIZE # axis and legend text, as in the other figures
tag_size      <- FIG_TAG_SIZE   # panel letters: same as every other figure (figure_style.R)

# significance threshold comes from significance_limma.R (fdr_threshold, 0.05)

featured     <- c("JU2610", "ED3005", "JU2522", "WN2050", "JU2250")   # strains shown in panel B

# Which strains go in the heatmap: |z| > z_cutoff on at least `min_pathogens` pathogens.
z_cutoff      <- 5
min_pathogens <- 1          # was 2 in main_figure2.R
metric_rule   <- "either"   # "either": the rule holds for AUC or for slope (90 strains); "both": for AUC and for slope (74 strains)

short_pathogen_labels <- TRUE   # TRUE: "PA14", "BIGb446", ... beside the heatmap (full names stay in the panel B legend);
                                # frees width so the strain names can be about 1 pt larger
min_strain_pt <- 5              # smallest size you will accept for the strain names
row_distance <- "cosine"    # "cosine" or "euclidean" (as in main_figure2.R)

stopifnot(fig_width_mm >= 66.8, fig_width_mm <= 190.5, fig_height_mm <= 222.3,
          fig_dpi >= 300, fig_dpi <= 600, txt >= 8, tag_size <= 12)
if (nzchar(fig_font) && requireNamespace("systemfonts", quietly = TRUE) &&
    !grepl(tolower(fig_font), basename(systemfonts::match_font(fig_font)$path), ignore.case = TRUE))
  warning(fig_font, " was not found on this computer; a substitute font will be drawn instead.")

fig2_cond_labels <- c(
  MO   = "'Uninfected control'",
  PA   = "italic('P. aeruginosa')~'PA14'",
  PV   = "italic('P. vranovensis')~'BIGb446'",
  M395 = "italic('P. canadensis')~'MYb395'",
  M114 = "italic('P. poae')~'MYb114'",
  M117 = "italic('P. poae')~'MYb117'"
)
label_conditions <- function(x) parse(text = fig2_cond_labels[as.character(x)])
short_labels <- c(PA = "PA14", PV = "BIGb446", M395 = "MYb395", M114 = "MYb114", M117 = "MYb117")
heatmap_row_labels <- if (short_pathogen_labels) function(x) unname(short_labels[as.character(x)]) else label_conditions

# Line colours follow the condition tree: the PA14 / P. vranovensis pair in purples,
# the two P. poae strains in greens, MYb395 in orange, the control in grey.
cond_colors <- c(MO = "grey45", PA = "#762A83", PV = "#AF8DC3",
                 M395 = "#E08214", M114 = "#1B7837", M117 = "#5AAE61")
cond_linetypes <- c(MO = "22", PA = "solid", PV = "solid", M395 = "solid", M114 = "solid", M117 = "solid")

# ---- data (same filter as main_figure2.R) --------------------------------------
heat_df <- bind_rows(
  total_correlation_df_auc_no_control        %>% filter(condition != "MO") %>% mutate(Metric = "AUC"),
  total_correlation_df_regression_no_control %>% filter(condition != "MO") %>% mutate(Metric = "Slope")
) %>%
  mutate(strain = as.character(strain), condition = as.character(condition)) %>%
  group_by(strain, Metric) %>% mutate(passes = sum(abs(average) > z_cutoff) >= min_pathogens) %>%
  group_by(strain) %>% filter(if (metric_rule == "both") all(passes) else any(passes)) %>% ungroup() %>% dplyr::select(-passes)

clust_matrix <- heat_df %>%
  group_by(strain, condition) %>% summarise(average = mean(average), .groups = "drop") %>%
  pivot_wider(names_from = condition, values_from = average) %>%
  tibble::column_to_rownames("strain") %>% as.matrix()

strain_dist <- if (row_distance == "cosine") {
  row_norm <- sqrt(rowSums(clust_matrix^2))
  as.dist(1 - (clust_matrix %*% t(clust_matrix)) / (row_norm %o% row_norm))
} else dist(clust_matrix)
strain_hclust    <- hclust(strain_dist, method = "average")
condition_hclust <- hclust(dist(t(clust_matrix)), method = "average")

strain_order <- rownames(clust_matrix)[strain_hclust$order]       # left -> right
cond_order   <- colnames(clust_matrix)[condition_hclust$order]    # top  -> bottom
n_strain <- length(strain_order); n_cond <- length(cond_order)
x_limits <- c(-1.2, n_strain + 0.5)                                # room at the left for the colour keys

# Strain-name size: the largest (up to `txt`) that fits the column width without names touching.
left_mm   <- if (short_pathogen_labels) 18 else 37                 # space taken by the labels left of the heatmap
column_mm <- (fig_width_mm - left_mm - 4) / 1.05 / (n_strain + 1.7)
strain_pt <- min(txt, floor(2 * 0.80 * column_mm / (0.716 * 0.3528)) / 2)     # capital-letter height = 0.716 x point size
if (strain_pt < min_strain_pt) stop(sprintf("%d strains only fit at %.1f pt, below min_strain_pt = %s.", n_strain, strain_pt, min_strain_pt))
dot_size  <- max(0.6, 0.95 * column_mm / 2.6)                      # significance dots shrink with the columns
message(sprintf("Heatmap: %d strains, columns %.2f mm wide, strain names at %.1f pt", n_strain, column_mm, strain_pt))

heat_df <- heat_df %>%
  mutate(pos = match(strain, strain_order),
         condition = factor(condition, levels = rev(cond_order)),
         Metric = factor(Metric, levels = c("AUC", "Slope")))

# ---- significance calls: AUC and slope tested separately (significance_limma.R) ------------
sig_label <- sprintf("FDR < %s vs. uninfected control", format(fdr_threshold))     # legend text for the dots
sig_calls <- bind_rows(
  phenomip_significance %>% filter(control == "no") %>% transmute(strain, condition_chr = condition, Metric = "AUC",   FDR = auc_FDR),
  phenomip_significance %>% filter(control == "no") %>% transmute(strain, condition_chr = condition, Metric = "Slope", FDR = slope_FDR))

sig_df <- heat_df %>%
  mutate(condition_chr = as.character(condition), Metric_chr = as.character(Metric)) %>%
  left_join(sig_calls %>% rename(Metric_chr = Metric), by = c("strain", "condition_chr", "Metric_chr"))
if (anyNA(sig_df$FDR)) warning(sum(is.na(sig_df$FDR)), " heatmap cells have no significance result")
fig2_significance <- sig_df %>% dplyr::select(strain, condition = condition_chr, Metric = Metric_chr, standardised_difference = average, FDR)
sig_df <- sig_df %>% filter(!is.na(FDR), FDR < fdr_threshold)       # one dot per significant cell, in its own block

# ---- A1: strain dendrogram (top) -----------------------------------------------
strain_segments <- dendro_data(as.dendrogram(strain_hclust), type = "rectangle")$segments
strain_tree <- ggplot(strain_segments) +
  geom_segment(aes(x = x, y = y, xend = xend, yend = yend), linewidth = 0.25, lineend = "square") +
  scale_x_continuous(limits = x_limits, expand = c(0, 0)) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.02))) +
  theme_void(base_size = txt, base_family = fig_font) + theme(plot.margin = margin(0, 0, 0, 0))

# ---- A2: heatmap ---------------------------------------------------------------
is_featured <- strain_order %in% featured
heatmap_2a <- ggplot(heat_df, aes(x = pos, y = condition)) +
  geom_tile(aes(fill = average), colour = "white", linewidth = 0.15) +
  geom_point(data = sig_df, aes(shape = sig_label), size = dot_size, stroke = 0.25,               # significant pairs
             fill = "black", colour = "white") +
  scale_shape_manual(values = setNames(21, sig_label), name = NULL) +
  geom_rect(data = data.frame(pos = which(is_featured)), inherit.aes = FALSE,                 # box the panel-B strains
            aes(xmin = pos - 0.5, xmax = pos + 0.5, ymin = 0.5, ymax = n_cond + 0.5),
            fill = NA, colour = "black", linewidth = 0.45) +
  geom_point(data = data.frame(condition = factor(cond_order, levels = rev(cond_order))),     # colour key for panel B
             aes(x = -0.35, colour = condition), shape = 15, size = 2.1, show.legend = FALSE) +
  scale_colour_manual(values = cond_colors) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                       limits = c(-10, 10), oob = squish, breaks = c(-10, -5, 0, 5, 10),
                       labels = c("\u2264 \u221210", "\u22125", "0", "5", "\u2265 10"),
                       name = "Standardised difference vs. uninfected control (blue: less fit on the pathogen; red: fitter)") +
  scale_x_continuous(breaks = seq_len(n_strain), labels = strain_order, limits = x_limits, expand = c(0, 0)) +
  scale_y_discrete(labels = heatmap_row_labels, expand = c(0, 0)) +
  facet_grid(Metric ~ ., switch = "y") +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = txt, base_family = fig_font) +
  theme(
    panel.grid = element_blank(), panel.spacing.y = unit(2, "mm"),
    strip.placement = "outside", strip.text.y.left = element_text(size = txt, face = "bold", angle = 90),
    axis.text.y = element_text(size = txt_small, colour = "black"),
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = strain_pt,
                               face = ifelse(is_featured, "bold", "plain"),
                               colour = ifelse(is_featured, "black", "grey30")),
    axis.ticks = element_blank(),
    legend.position = "top", legend.justification = "right",
    legend.title = element_text(size = txt), legend.text = element_text(size = txt_small),
    legend.key.height = unit(2.5, "mm"), legend.key.width = unit(13, "mm"),
    legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, -4, 0),
    legend.box = "horizontal", legend.box.just = "bottom", legend.spacing.x = unit(4, "mm"),
    plot.margin = margin(0, 0, 0, 0)
  ) +
  guides(fill = guide_colourbar(title.position = "top", title.hjust = 1, order = 2))
# key for the dots: a narrow key so the label sits next to it (the setting moved between ggplot2 versions)
dot_key <- list(size = 1.6, fill = "black", colour = "black")
heatmap_2a <- heatmap_2a + guides(shape = if (packageVersion("ggplot2") >= "3.5.0") {
  guide_legend(order = 1, override.aes = dot_key, theme = theme(legend.key.width = unit(3, "mm")))
} else guide_legend(order = 1, override.aes = dot_key, keywidth = unit(3, "mm")))

# ---- A3: condition dendrogram (right), one copy per metric so it lines up -------
cond_segments <- dendro_data(as.dendrogram(condition_hclust), type = "rectangle")$segments
cond_tree <- bind_rows(mutate(cond_segments, Metric = "AUC"), mutate(cond_segments, Metric = "Slope")) %>%
  mutate(Metric = factor(Metric, levels = c("AUC", "Slope"))) %>%
  ggplot() +
  geom_segment(aes(x = y, y = n_cond + 1 - x, xend = yend, yend = n_cond + 1 - xend), linewidth = 0.25, lineend = "square") +
  scale_y_continuous(limits = c(0.5, n_cond + 0.5), expand = c(0, 0)) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.05))) +
  facet_grid(Metric ~ .) +
  theme_void(base_size = txt, base_family = fig_font) +
  theme(strip.text = element_blank(), panel.spacing.y = unit(2, "mm"), plot.margin = margin(0, 0, 0, 0))

# ---- B: growth curves ------------------------------------------------------------
curve_df <- abundance_df_withg4 %>%
  filter(strain %in% featured) %>%
  group_by(strain, condition, generation) %>%
  summarise(mean = mean(abundance, na.rm = TRUE), lo = min(abundance, na.rm = TRUE),
            hi = max(abundance, na.rm = TRUE), .groups = "drop") %>%
  mutate(strain = factor(strain, levels = strain_order[is_featured]),            # same left-to-right order as panel A
         condition = factor(condition, levels = c("MO", cond_order)))

curves <- ggplot(curve_df, aes(x = generation, y = mean, colour = condition, group = condition)) +
  geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.3) +
  geom_linerange(aes(ymin = lo, ymax = hi), linewidth = 0.35, alpha = 0.55, show.legend = FALSE) +   # replicate range
  geom_line(aes(linetype = condition), linewidth = 0.55) +
  geom_point(size = 0.9) +
  scale_colour_manual(values = cond_colors, labels = label_conditions, name = NULL) +
  scale_linetype_manual(values = cond_linetypes, labels = label_conditions, name = NULL) +
  scale_x_continuous(breaks = c(4, 5, 7, 9)) +
  facet_wrap(~ strain, nrow = 1) +
  labs(x = "Generation",
       y = expression(atop("Median-centred strain abundance", "(" * log[2] * " fold change vs. generation 4)"))) +
  theme_bw(base_size = txt, base_family = fig_font) +
  theme(
    panel.grid.minor = element_blank(), panel.grid.major = element_line(linewidth = 0.2),
    strip.text = element_text(size = txt, face = "bold"), strip.background = element_rect(fill = "grey92", linewidth = 0.3),
    axis.title = element_text(size = txt), axis.text = element_text(size = txt_small, colour = "black"),
    legend.position = "bottom", legend.text = element_text(size = txt_small), legend.key.width = unit(7, "mm"),
    legend.key.height = unit(3.5, "mm"), legend.margin = margin(-4, 0, 0, 0)
  ) +
  guides(colour = guide_legend(nrow = 2, byrow = TRUE), linetype = guide_legend(nrow = 2, byrow = TRUE))
# left-align the legend labels (the setting moved between ggplot2 versions)
curves <- curves + if (packageVersion("ggplot2") >= "3.5.0") theme(legend.text = element_text(size = txt_small, hjust = 0)) else theme(legend.text.align = 0)

# ---- objects for supp_data.R (Data S6-S8, Stats S5) ------------------------------------
tree_2a_df <- data.frame(newick = ape::write.tree(ape::as.phylo(strain_hclust), file = ""))
heat_2a_df <- heat_df %>% dplyr::select(pool, strain, condition, Metric, standardised_difference = average) %>%
  mutate(condition = as.character(condition), Metric = as.character(Metric))
four_strain_averaged <- curve_df %>% mutate(strain = as.character(strain), condition = as.character(condition)) %>%
  rename(mean_abundance = mean, min_replicate = lo, max_replicate = hi)
normality_2a <- heat_2a_df %>% group_by(Metric) %>%
  summarise(n = n(), shapiro_W = unname(shapiro.test(standardised_difference)$statistic),
            shapiro_p = shapiro.test(standardised_difference)$p.value, .groups = "drop")

# ---- assemble ----------------------------------------------------------------------
panel_a <- strain_tree + plot_spacer() + heatmap_2a + cond_tree +
  plot_layout(ncol = 2, widths = c(1, 0.05), heights = c(0.42, 1), guides = "collect") &
  theme(legend.position = "top", legend.justification = "right")

figure_2_alt <- wrap_elements(full = panel_a) / wrap_elements(full = curves) +
  plot_layout(heights = c(1.22, 1)) +
  plot_annotation(tag_levels = "A",
                  theme = theme(plot.margin = margin(2, 2, 2, 2, "pt"))) &     # 2-pt white border, as PLOS recommends
  theme(plot.tag = element_text(size = tag_size, face = "plain", family = fig_font))

# ---- save -----------------------------------------------------------------------------
# For a PLOS submission a TIFF can be made with save_figure(figure_2_alt, "Fig2.tif", rows = 3).
save_figure(figure_2_alt, pdf_file, rows = 2)
