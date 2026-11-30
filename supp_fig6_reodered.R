# ==============================================================================
# supp_fig6_reodered.R  -  Supp. Fig. S6 (based on Aaron's supp_fig6_alt.R), in the style of Figure 2
#
# All wild isolates, ordered by the CaeNDR phylogeny, full page height. Colours: standardised AUC /
# slope difference vs. the uninfected control; dots: FDR < 0.05 from significance_limma.R
# (AUC block: auc_FDR; Slope block: slope_FDR). Pool is shown by the coloured square at each tip.
#
# Run from the master script after significance_limma.R (needs total_correlation_df_auc_no_control,
# total_correlation_df_regression_no_control and phenomip_significance), with
# WI.20231213.hard-filter.isotype.min4.tree in the working folder. Needs ape but not ggtree.
# Writes supp_fig6.pdf and the objects used by supp_data.R (worm_species_newick,
# combined_heat_df_allstrains, normality_S6, s6_significance).
# ==============================================================================
library(ggplot2); library(dplyr); library(tidyr); library(patchwork); library(scales); library(ggdendro); library(ape)

# ---- settings ----------------------------------------------------------------
fig_file      <- "supp_fig6.pdf"
fig_width_mm  <- 190.5      # full page width
fig_height_mm <- 222        # full page height (the PLOS main-figure maximum is 222.3)
fig_dpi       <- 600
fig_font      <- "Arial"
txt           <- 8          # all text except the strain names, in points
min_strain_pt <- 5          # smallest size you will accept for the strain names

tree_file <- "WI.20231213.hard-filter.isotype.min4.tree"
short_labels <- c(PA = "PA14", PV = "BIGb446", M395 = "MYb395", M114 = "MYb114", M117 = "MYb117")
pool_colors  <- c(pool1 = "purple", pool2 = "green3", pool3 = "orange")
pool_labels  <- c(pool1 = "Pool 1", pool2 = "Pool 2", pool3 = "Pool 3")

if (!file.exists(tree_file)) stop("Cannot find ", tree_file, " in ", getwd())
if (requireNamespace("systemfonts", quietly = TRUE) &&
    !grepl("arial", basename(systemfonts::match_font(fig_font)$path), ignore.case = TRUE))
  warning("Arial was not found on this computer; a substitute font will be drawn instead.")

# ---- data: every strain, no z-score filter ------------------------------------------
heat_df <- bind_rows(
  total_correlation_df_auc_no_control        %>% filter(condition != "MO") %>% mutate(Metric = "AUC"),
  total_correlation_df_regression_no_control %>% filter(condition != "MO") %>% mutate(Metric = "Slope")
) %>% mutate(strain = as.character(strain), condition = as.character(condition), pool = as.character(pool))

# ---- phylogeny: pruned to these strains, drawn as a cladogram like ggtree(branch.length = "none") ----
s6_phylo <- read.tree(tree_file)
not_in_tree <- setdiff(unique(heat_df$strain), s6_phylo$tip.label)
if (length(not_in_tree) > 0) {
  warning("Not in the tree, so left out of the figure: ", paste(not_in_tree, collapse = ", "))
  heat_df <- filter(heat_df, !strain %in% not_in_tree)
}
s6_phylo <- drop.tip(s6_phylo, setdiff(s6_phylo$tip.label, unique(heat_df$strain)))
s6_phylo <- reorder(ladderize(s6_phylo, right = FALSE), "cladewise")
n_tip    <- Ntip(s6_phylo)
node_y   <- node.height(s6_phylo)                         # tips at 1..n (bottom to top), nodes midway between their branches
node_x   <- node.depth(s6_phylo, method = 2)              # 1 at the tips, largest at the root
node_x   <- max(node_x) - node_x                      # root at the left (0), all tips aligned at the right
tree_segments <- bind_rows(
  data.frame(x = node_x[s6_phylo$edge[, 1]], xend = node_x[s6_phylo$edge[, 2]], y = node_y[s6_phylo$edge[, 2]], yend = node_y[s6_phylo$edge[, 2]]),  # across
  data.frame(x = node_x[s6_phylo$edge[, 1]], xend = node_x[s6_phylo$edge[, 1]], y = node_y[s6_phylo$edge[, 1]], yend = node_y[s6_phylo$edge[, 2]]))  # up/down
strain_y     <- setNames(node_y[seq_len(n_tip)], s6_phylo$tip.label)
strain_order <- names(sort(strain_y))                 # bottom -> top
y_limits     <- c(0.5, n_tip + 0.5)
tips <- data.frame(strain = names(strain_y), y = unname(strain_y), x = max(node_x)) %>%
  left_join(distinct(heat_df, strain, pool), by = "strain")

# ---- condition order and tree (clustered on all strains, as in the main figure) -------------
clust_matrix <- heat_df %>%
  group_by(strain, condition) %>% summarise(average = mean(average), .groups = "drop") %>%
  pivot_wider(names_from = condition, values_from = average) %>%
  tibble::column_to_rownames("strain") %>% as.matrix()
condition_hclust <- hclust(dist(t(clust_matrix)), method = "average")
cond_order <- colnames(clust_matrix)[condition_hclust$order]      # left -> right
n_cond <- length(cond_order)

heat_df <- heat_df %>%
  mutate(y = unname(strain_y[strain]), pos = match(condition, cond_order),
         Metric = factor(Metric, levels = c("AUC", "Slope")))

# ---- significance calls: AUC and slope tested separately ------------------------------------
# fdr_threshold comes from significance_limma.R (0.05)
sig_label <- sprintf("FDR < %s vs. uninfected control", format(fdr_threshold))
sig_calls <- bind_rows(
  phenomip_significance %>% filter(control == "no") %>% transmute(strain, condition, Metric_chr = "AUC",   FDR = auc_FDR),
  phenomip_significance %>% filter(control == "no") %>% transmute(strain, condition, Metric_chr = "Slope", FDR = slope_FDR))
sig_df <- heat_df %>% mutate(Metric_chr = as.character(Metric)) %>%
  left_join(sig_calls, by = c("strain", "condition", "Metric_chr"))
if (anyNA(sig_df$FDR)) warning(sum(is.na(sig_df$FDR)), " heatmap cells have no significance result")
s6_significance <- sig_df %>% dplyr::select(strain, condition, Metric = Metric_chr, standardised_difference = average, FDR)
sig_df <- sig_df %>% filter(!is.na(FDR), FDR < fdr_threshold)

# ---- strain-name size: the largest (up to `txt`) that fits the row height ---------------------
row_mm    <- (fig_height_mm - 26) / n_tip                               # 26 mm = legend, block titles, condition tree, axis labels
strain_pt <- min(txt, floor(2 * 0.84 * row_mm / (0.716 * 0.3528)) / 2)  # capital-letter height = 0.716 x point size
if (strain_pt < min_strain_pt) stop(sprintf("%d strains only fit at %.1f pt, below min_strain_pt = %s.", n_tip, strain_pt, min_strain_pt))
dot_size  <- max(0.55, 0.95 * row_mm / 2.6)
message(sprintf("S6: %d strains, rows %.2f mm tall, strain names at %.1f pt", n_tip, row_mm, strain_pt))

# legend entries with a narrow key, so each label sits next to its symbol (the setting moved between ggplot2 versions)
narrow_key <- function(order, key) {
  if (packageVersion("ggplot2") >= "3.5.0") guide_legend(order = order, override.aes = key, theme = theme(legend.key.width = unit(3, "mm")))
  else guide_legend(order = order, override.aes = key, keywidth = unit(3, "mm"))
}

# ---- left: phylogeny, tip dots coloured by pool ---------------------------------------------
s6_tree_plot <- ggplot() +
  geom_segment(data = tree_segments, aes(x = x, y = y, xend = xend, yend = yend), linewidth = 0.25, lineend = "square") +
  geom_point(data = tips, aes(x = x + 0.9, y = y, colour = pool), shape = 15, size = dot_size * 1.5) +
  scale_colour_manual(values = pool_colors, labels = pool_labels, name = NULL) +
  scale_y_continuous(limits = y_limits, expand = c(0, 0)) +
  scale_x_continuous(expand = expansion(mult = c(0.02, 0.03))) +
  theme_void(base_size = txt, base_family = fig_font) +
  theme(plot.margin = margin(0, 0, 0, 0), legend.text = element_text(size = txt)) +
  guides(colour = narrow_key(1, list(size = 2.2)))

# ---- right: heatmap ---------------------------------------------------------------------------
s6_heatmap <- ggplot(heat_df, aes(x = pos, y = y)) +
  geom_tile(aes(fill = average), colour = "white", linewidth = 0.12) +
  geom_point(data = sig_df, aes(shape = sig_label), size = dot_size, stroke = 0.22, fill = "black", colour = "white") +
  scale_shape_manual(values = setNames(21, sig_label), name = NULL) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                       limits = c(-10, 10), oob = squish, breaks = c(-10, -5, 0, 5, 10),
                       labels = c("\u2264 \u221210", "\u22125", "0", "5", "\u2265 10"),
                       name = "Standardised difference vs. uninfected control\n(blue: less fit on the pathogen; red: fitter)") +
  scale_x_continuous(breaks = seq_len(n_cond), labels = unname(short_labels[cond_order]), expand = c(0, 0)) +
  scale_y_continuous(breaks = seq_len(n_tip), labels = strain_order, limits = y_limits, expand = c(0, 0)) +
  facet_grid(. ~ Metric) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = txt, base_family = fig_font) +
  theme(
    panel.grid = element_blank(), panel.spacing.x = unit(2.5, "mm"), strip.text = element_blank(),
    axis.text.x = element_text(size = txt, colour = "black"),
    axis.text.y = element_text(size = strain_pt, colour = "black", hjust = 0, margin = margin(0, 1.5, 0, 0.5)),
    axis.ticks = element_blank(),
    legend.title = element_text(size = txt, lineheight = 1.05), legend.text = element_text(size = txt),
    legend.key.height = unit(2.5, "mm"), legend.key.width = unit(11, "mm"),
    plot.margin = margin(0, 0, 0, 0)
  ) +
  guides(fill = guide_colourbar(title.position = "top", title.hjust = 0, order = 3),
         shape = narrow_key(2, list(size = 1.6, fill = "black", colour = "black")))

# ---- top: condition tree above each block, carrying the block titles ---------------------------
cond_segments <- dendro_data(as.dendrogram(condition_hclust), type = "rectangle")$segments
cond_tree <- bind_rows(mutate(cond_segments, Metric = "AUC"), mutate(cond_segments, Metric = "Slope")) %>%
  mutate(Metric = factor(Metric, levels = c("AUC", "Slope"))) %>%
  ggplot() +
  geom_segment(aes(x = x, y = y, xend = xend, yend = yend), linewidth = 0.25, lineend = "square") +
  scale_x_continuous(limits = c(0.5, n_cond + 0.5), expand = c(0, 0)) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.05))) +
  facet_grid(. ~ Metric) +
  theme_void(base_size = txt, base_family = fig_font) +
  theme(strip.text = element_text(size = txt, face = "bold", margin = margin(0, 0, 1.5, 0)),
        panel.spacing.x = unit(2.5, "mm"), plot.margin = margin(0, 0, 0, 0))

# ---- assemble ------------------------------------------------------------------------------------
s6_fig <- plot_spacer() + cond_tree + s6_tree_plot + s6_heatmap +
  plot_layout(ncol = 2, widths = c(0.24, 1), heights = c(0.03, 1), guides = "collect") +
  plot_annotation(theme = theme(plot.margin = margin(2, 2, 2, 2, "pt"))) &
  theme(legend.position = "top", legend.box = "horizontal", legend.box.just = "center",
        legend.margin = margin(0, 4, 0, 4, "mm"), legend.box.margin = margin(0, 0, 0, 0))

# ---- save ------------------------------------------------------------------------------------------
# PDF for now; for the PLOS submission a TIFF can be made with ggsave("S6_Fig.tif", ..., device = ragg::agg_tiff,
# compression = "lzw", bg = "white", dpi = fig_dpi)
ggsave(fig_file, s6_fig, device = cairo_pdf, width = fig_width_mm, height = fig_height_mm, units = "mm")

# ---- objects for supp_data.R (Data S33-S34, Stats S23) ------------------------------------------------
worm_species_newick <- write.tree(s6_phylo, file = "")
combined_heat_df_allstrains <- heat_df %>%
  dplyr::select(pool, strain, condition, Metric, average) %>%
  dplyr::mutate(Metric = as.character(Metric)) %>%
  dplyr::rename(standardised_difference = average)
normality_S6 <- combined_heat_df_allstrains %>%
  dplyr::group_by(Metric) %>%
  dplyr::summarize(
    n         = sum(!is.na(standardised_difference)),
    shapiro_W = unname(shapiro.test(standardised_difference)$statistic),
    shapiro_p = shapiro.test(standardised_difference)$p.value,
    .groups = "drop"
  )
