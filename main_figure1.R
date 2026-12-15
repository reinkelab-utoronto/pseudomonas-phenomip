library(ggplot2)
library(dplyr)
library(patchwork)
library(ggtree)   # needed for Panel B (species tree), moved in from supp_fig6.R
library(ape)      # needed for read.tree()

pool_colors <- c("pool1" = "purple", "pool2" = "green", "pool3" = "orange", "control" = "pink")

# Shapes and full names for each pathogen, shared by panels D and E
# (species names in italics; strain names upright)
cond_shapes <- c(PA = 7, PV = 8, M395 = 3, M114 = 17, M117 = 16)
cond_labels <- parse(text = c(
  PA   = "italic('P. aeruginosa')~'PA14'",
  PV   = "italic('P. vranovensis')~'BIGb446'",
  M395 = "italic('P. canadensis')~'MYb395'",
  M114 = "italic('P. poae')~'MYb114'",
  M117 = "italic('P. poae')~'MYb117'"
))
scale_condition_shape <- scale_shape_manual(values = cond_shapes, breaks = names(cond_shapes),
                                            labels = cond_labels, name = "Condition")

# Facet strips for panels D and E. The stored value stays "regression", because
# supp_fig3/6/7 read total_correlation_df after this script runs; only the label
# shown changes, matching supp_fig9_reordered.R.
metric_labeller <- ggplot2::as_labeller(c(AUC = "AUC", regression = "Slope"))

# Figure 1a - World Map, with a zoomed inset over Europe
# The European isolates sit on top of one another at world scale, so the same points are
# redrawn, much larger, in an inset below the map.
#
# coord_quickmap fixes the map at roughly 3:1, while panel A's slot is about 1.5:1, so the
# map letterboxes and leaves a white band above and below it. inset_layout = "below" puts
# the inset in that band, which is otherwise wasted; "inmap" is the older version that
# drops it into the empty South Pacific inside the map itself.
#
# ---- inset settings -----------------------------------------------------------
inset_layout <- "below"        # "below" (uses the white space) or "inmap"
eu_xlim      <- c(-12, 22)     # longitude range the inset shows
eu_ylim      <- c(36, 58)      # latitude range the inset shows
inset_width  <- 0.55           # "below": inset width as a fraction of the panel
inset_height <- 0.85           # "below": inset height relative to the map above it
inset_box    <- list(xmin = -180, xmax = -100, ymin = -50, ymax = 5)   # "inmap" only
inset_point  <- 1.3            # point size inside the inset
show_zoom_lines <- TRUE        # leader lines joining the box on the map to the inset

# Leader lines, in fractions of panel A: (0,0) is its bottom-left, (1,1) its top-right.
# Two lines, drawn from the corners of the box on the world map to the matching corners of
# the inset. They are tangents of the two rectangles, so they never cross. The numbers are
# measured off a render, so nudge them if you change inset_width, inset_height or eu_*.
zoom_lines <- data.frame(
  x    = c(0.462, 0.539),   # on the world map: box top-left x,  box bottom-right x
  y    = c(0.919, 0.845),   #                   box top-left y,  box bottom-right y
  xend = c(0.165, 0.411),   # on the inset:     top-left x,      bottom-right x
  yend = c(0.551, 0.204)    #                   top-left y,      bottom-right y
)
# -------------------------------------------------------------------------------

in_eu <- with(joint_coordinates_divergence,
              !is.na(longitude) & !is.na(latitude) &
              longitude >= eu_xlim[1] & longitude <= eu_xlim[2] &
              latitude  >= eu_ylim[1] & latitude  <= eu_ylim[2])
near_eu <- with(joint_coordinates_divergence,
                !is.na(longitude) & !is.na(latitude) &
                longitude > -32 & longitude < 45 & latitude > 25 & latitude < 72)
message("Figure 1A inset: ", sum(in_eu), " of ", nrow(joint_coordinates_divergence),
        " strains fall inside the Europe box.")
if (any(near_eu & !in_eu))
  message("  European-area strains left OUTSIDE the box (widen eu_xlim / eu_ylim to include them): ",
          paste(sort(unique(joint_coordinates_divergence$strain[near_eu & !in_eu])), collapse = ", "))

# Hollow points with a white rim: where two strains still overlap you see two rings rather
# than one blob, and the positions stay true (no jitter).
europe_inset <- ggplot() +
  geom_polygon(data = world_map,
               aes(x = long, y = lat, group = group),
               fill = "grey90", colour = "white", linewidth = 0.25) +
  geom_point(data = joint_coordinates_divergence,
             aes(x = longitude, y = latitude, fill = pool),
             shape = 21, size = inset_point, stroke = 0.25, colour = "white", alpha = 0.95) +
  scale_fill_manual(values = pool_colors, guide = "none") +
  coord_quickmap(xlim = eu_xlim, ylim = eu_ylim, expand = FALSE) +
  theme_void(base_size = 8) +
  # The border goes on the PANEL, not plot.background: coord_quickmap shrinks the panel to
  # the map's aspect ratio inside its cell, so a panel border hugs the map, while a plot
  # background rect would box in the empty cell around it (and swallow the legend).
  theme(panel.border = element_rect(fill = NA, colour = "grey30", linewidth = 0.4),
        plot.background = element_rect(fill = "white", colour = NA),
        plot.margin = margin(1, 1, 1, 1))

map <- ggplot() +
  geom_polygon(data = world_map,
               aes(x = long, y = lat, group = group),
               fill = "grey90",
               colour = "white",
               linewidth = 0.15) +
  geom_point(data = joint_coordinates_divergence,
             aes(x = longitude, y = latitude, colour = pool),
             size = 0.7,
             alpha = 0.9) +
  # the region the inset magnifies
  annotate("rect", xmin = eu_xlim[1], xmax = eu_xlim[2], ymin = eu_ylim[1], ymax = eu_ylim[2],
           fill = NA, colour = "grey30", linewidth = 0.3) +
  scale_colour_manual(values = pool_colors, name = "Pool") +
  guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1))) +   # legend dots stay readable
  coord_quickmap(xlim = c(-180, 190), ylim = c(-50, 72), expand = FALSE) +
  theme_void(base_size = 8) +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 8),
    legend.text = element_text(size = 6)
  )

if (inset_layout == "inmap") {
  map <- map +
    annotate("segment", x = eu_xlim[1], y = eu_ylim[1],
             xend = inset_box$xmax, yend = inset_box$ymax,
             colour = "grey30", linewidth = 0.2, linetype = "22") +
    annotation_custom(ggplotGrob(europe_inset),
                      xmin = inset_box$xmin, xmax = inset_box$xmax,
                      ymin = inset_box$ymin, ymax = inset_box$ymax)
  panel_1a <- map
} else {
  # Map on top, inset in the white band below it, one shared legend at the foot.
  # wrap_elements() makes the pair behave as a single plot, so the A-E tags in the
  # outer layout are unaffected.
  spacer_w <- max(0.01, 1 - inset_width)
  panel_1a_core <- (map + europe_inset + patchwork::plot_spacer() +
                      patchwork::plot_layout(design = "AA\nB#",
                                             heights = c(1, inset_height),
                                             widths  = c(inset_width, spacer_w),
                                             guides  = "collect")) &
    theme(legend.position = "bottom")

  # The lines are drawn with grid straight onto the composed panel, in npc units
  # ((0,0) bottom-left, (1,1) top-right of panel A). inset_element() cannot be used here:
  # added to a patchwork it attaches to the LAST plot in the composition, which is the
  # plot_spacer(), so the lines silently vanish.
  if (show_zoom_lines) {
    panel_1a <- patchwork::wrap_elements(full = grid::grobTree(
      patchwork::patchworkGrob(panel_1a_core),
      grid::segmentsGrob(x0 = zoom_lines$x,    y0 = zoom_lines$y,
                         x1 = zoom_lines$xend, y1 = zoom_lines$yend,
                         default.units = "npc",
                         gp = grid::gpar(col = "grey30", lwd = 0.85))
    ))
  } else {
    panel_1a <- patchwork::wrap_elements(full = panel_1a_core)
  }
}

# joint_coordinates_divergence stacks the AUC and regression tables (worldmapv2.R),
# so every strain appears once per metric. The location of a strain is the same in
# both, so distinct() gives one row per strain for S1 Table.
coords <- joint_coordinates_divergence %>%
  dplyr::select(strain, pool, longitude, latitude, origin) %>%
  dplyr::distinct()

#addWorksheet(supp_data, "Table S2 (Figure 1A)")
#writeData(supp_data, "Table S2 (Figure 1A)", coords)


# ==============================================================================
# Figure 1b - Species Tree (moved in from supp_fig6.R, was Supp Fig 6B)
# ==============================================================================
# Read the tree from your file path
bac_species_tree <- read.tree("SpeciesTree_rooted copy.tree")

# 1. Replace all underscores with spaces
bac_species_tree$tip.label <- gsub("_", " ", bac_species_tree$tip.label)

# 2. Change "Psuedomonas" to "P." to save space
bac_species_tree$tip.label <- gsub("Psuedomonas", "P.", bac_species_tree$tip.label)

# Newick for S2 Table, taken BEFORE the tip labels are turned into plotmath
# expressions below; otherwise the published tree carries the plotting code.
tree_df <- data.frame(newick = write.tree(bac_species_tree, file = ""))

# 3. Format the labels into plotmath syntax to italicize Genus/abbr. and species
bac_species_tree$tip.label <- gsub("^(\\S+)\\s+(\\S+)\\s+(.*)$", "italic('\\1 \\2')~'\\3'", bac_species_tree$tip.label)

# Plot the tree using ggtree
panel_1b_species_tree <- ggtree(bac_species_tree) +
  geom_tiplab(size = 6 / .pt, align = FALSE, parse = TRUE) +  
  geom_nodelab(size = 6 / .pt, vjust = -0.5, hjust = -0.2) + 
  theme_tree2(base_size = 8) +                  
  theme(
    plot.title = element_text(size = 8, face = "bold"),
    axis.text.x = element_text(size = 6),
    axis.title.x = element_text(size = 8),
    plot.margin = margin(5, 5, 5, 5),
    plot.tag = element_text(size = 10, face = "plain")
  ) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.8)))

panel_1b_species_tree_wrapped <- wrap_elements(panel_1b_species_tree) +
  theme(plot.tag = element_text(size = 10, face = "plain"))

#addWorksheet(supp_data, "Table S2 (Figure 1A)")
#writeData(supp_data, "Table S2 (Figure 1A)", coords)

# tree_df was written above, from the un-relabelled tree.

# Figure 1d - Correlation 
total_correlation_df$method[total_correlation_df$method == "regression z-score"] <- "regression"
total_correlation_df$method[total_correlation_df$method == "AUC z-score"] <- "AUC"

# Pathogen conditions only. total_correlation_df also has uninfected (MO) rows, which pair mock plates
# with each other: they are not strain x pathogen effects and are not drawn (the shape scale has no MO
# entry), but they were previously included in R^2 and the regression line.
fig1d_df <- total_correlation_df %>% dplyr::filter(condition != "MO")

r2_data_overall <- fig1d_df %>%
  group_by(method) %>%
  summarize(r2 = summary(lm(z_R2 ~ z_R1))$r.squared) %>%
  mutate(label = paste0("R² = ", round(r2, 3)))

total_correlation_p_overall <- ggplot(
  fig1d_df,
  aes(x = z_R1, y = z_R2, color = pool, shape = condition)
) +
  scale_color_manual(values = pool_colors, name = "Pool") + 
  scale_condition_shape +                          # full pathogen names, shapes shared with panel E
  guides(shape = "none") +                         # shown once, centred below D and E (see assembly)
  geom_point() +
  facet_grid(~method, labeller = metric_labeller) +
  geom_smooth(
    data = fig1d_df,
    aes(x = z_R1, y = z_R2),
    method = "lm",
    se = FALSE,
    color = "red",
    fullrange = TRUE,
    linewidth = 0.5,
    inherit.aes = FALSE
  ) +
  labs(
    x = "Standardised difference (replicate 1)",
    y = "Standardised difference (replicate 2)",
    shape = "Condition"
  ) +
  geom_text(
    data = r2_data_overall,
    aes(x = Inf, y = -Inf, label = label),
    inherit.aes = FALSE,
    hjust = 1.1,
    vjust = -0.5,
    size = 8 / .pt,
    color = "black"
  ) +
  theme_bw(base_size = 8) +
  theme(
    legend.position = "bottom",  
    legend.box = "vertical",
    axis.title = element_text(size = 8),      
    axis.text = element_text(size = 6),       
    strip.text = element_text(size = 8, face = "bold"),
    plot.title = element_text(size = 8, face = "bold"), 
    plot.subtitle = element_text(size = 8),   
    legend.title = element_text(size = 8),    
    legend.text = element_text(size = 6)
  )

normality_df_1d <- fig1d_df %>%
  group_by(method) %>%
  mutate(residual = resid(lm(z_R2 ~ z_R1, na.action = na.exclude))) %>%
  ungroup() %>%
  pivot_longer(c(z_R1, z_R2, residual),
               names_to = "variable", values_to = "value") %>%
  group_by(method, variable) %>%
  summarize(
    n           = sum(!is.na(value)),
    shapiro_W   = unname(shapiro.test(value)$statistic),
    shapiro_p   = shapiro.test(value)$p.value,
    .groups = "drop"
  )

normality_df_1d


# Figure 1e
# 1. Source the scripts into isolated environments
env_auc <- new.env()
env_reg <- new.env()

source("minipheno/correlation_allstatsAUC.R", local = env_auc)
source("minipheno/correlation_allstatsregression.R", local = env_reg)

# The correlation labels come from the sourced scripts, which spell out "rho".
# Draw the Greek letter instead, as in Supp. Fig. S1 and the other figures.
greek_rho <- function(x) gsub("\\brho\\b", "\u03c1", x)


# 2. Extract Data
df_auc <- env_auc$plot_df %>% mutate(Metric = "AUC")
df_reg <- env_reg$plot_df %>% mutate(Metric = "regression")
combined_plot_df <- bind_rows(df_auc, df_reg)
combined_df <- combined_plot_df
colnames(combined_df) <- c("strain", "condition", "PhenoMIP standardised difference",
                           "mini-PhenoMIP standardised difference", "Metric")

# 3. Extract Labels
label_df <- data.frame(
  Metric = c("AUC", "regression"),
  label = greek_rho(c(env_auc$global_label_avg, env_reg$global_label_avg))
)

# 4. Build Figure 1e
fig_1e <- ggplot(combined_plot_df, aes(x = pheno6_z, y = mini_z)) +
  geom_point(aes(colour = strain, shape = condition), size = 2, alpha = 0.8) +
  scale_condition_shape +                          # same shapes as panel D (legend hidden below)
  geom_smooth(method = "lm", se = TRUE, color = "red", fill = "pink", fullrange = TRUE, linewidth = 0.5) +
  geom_text(data = label_df, 
            aes(x = Inf, y = -Inf, label = label),
            inherit.aes = FALSE, 
            hjust = 1.1,
            vjust = -0.15,
            size = 8 / .pt) +
  facet_wrap(~ Metric, labeller = metric_labeller) +
  scale_x_continuous(expand = expansion(mult = 0.05)) +
  labs(x = "PhenoMIP mean standardised difference",
       y = "Mini-PhenoMIP mean standardised difference", colour = "Strain") +  theme_bw(base_size = 8) +
  theme(
    legend.position = "bottom",
    legend.key.size = unit(3, "mm"),          
    axis.title = element_text(size = 8),
    axis.text = element_text(size = 6),
    strip.text = element_text(size = 8, face = "bold"),
    legend.title = element_text(size = 8),
    legend.text = element_text(size = 6)
  ) +
  guides(colour = guide_legend(nrow = 4, byrow = TRUE), shape = "none")

get_stats <- function(env, metric) {
  d <- env$plot_df
  data.frame(
    Metric       = metric,
    n            = sum(complete.cases(d$pheno6_z, d$mini_z)),
    pearson_r    = env$r_global_avg,
    pearson_p    = cor.test(d$pheno6_z, d$mini_z, method = "pearson")$p.value,
    r2           = env$r2_global_avg,
    spearman_rho = env$rho_global_avg,
    spearman_p   = cor.test(d$pheno6_z, d$mini_z, method = "spearman", exact = FALSE)$p.value
  )
}

r2_data_1e <- dplyr::bind_rows(
  get_stats(env_auc, "AUC"),
  get_stats(env_reg, "regression")
)

# Per-condition breakdown (label column dropped: its line breaks look messy in Excel)
stats_s5_by_condition <- dplyr::bind_rows(
  env_auc$stats_df_avg %>% dplyr::mutate(Metric = "AUC"),
  env_reg$stats_df_avg %>% dplyr::mutate(Metric = "regression")
) %>%
  dplyr::select(Metric, condition, R, R2, rho)


normality_df_1e <- combined_df %>%
  dplyr::group_by(Metric) %>%
  dplyr::mutate(residual = resid(lm(`mini-PhenoMIP standardised difference` ~
                                      `PhenoMIP standardised difference`,
                                    na.action = na.exclude))) %>%
  dplyr::ungroup() %>%
  tidyr::pivot_longer(c(`PhenoMIP standardised difference`,
                        `mini-PhenoMIP standardised difference`, residual),
                      names_to = "variable", values_to = "value") %>%
  dplyr::group_by(Metric, variable) %>%
  dplyr::summarize(
    n         = sum(!is.na(value)),
    shapiro_W = unname(shapiro.test(value)$statistic),
    shapiro_p = shapiro.test(value)$p.value,
    .groups = "drop"
  )

normality_df_1e

# --- Shared condition legend for panels D and E ---
# Drawn from a small helper plot and placed centred below both panels
condition_legend_plot <- ggplot(data.frame(condition = names(cond_shapes), x = 1, y = 1),
                                aes(x, y, shape = condition)) +
  geom_point() +
  scale_condition_shape +
  guides(shape = guide_legend(nrow = 1)) +         # one row; use nrow = 2 if it is too wide
  theme_void(base_size = 8) +
  theme(legend.position = "bottom",
        legend.title = element_text(size = 8),
        legend.text = element_text(size = 6))

legend_grob <- ggplotGrob(condition_legend_plot)
keep <- grepl("guide-box", legend_grob$layout$name) &
  !vapply(legend_grob$grobs, inherits, logical(1), "zeroGrob")
condition_legend <- wrap_elements(full = legend_grob$grobs[[which(keep)[1]]]) +
  theme(plot.margin = margin(t = -8, r = 0, b = 0, l = 0))   # negative top margin = closer to D and E
# --- Patchwork Assembly ---

# 1. Panel C: the BioRender schematic, read from figures/Figure_1C.png.
#    wrap_elements() makes the image a patchwork panel, so it is tagged "C" like the others.
#    The image keeps its own proportions (rasterGrob with no width/height set) and is centred
#    in the panel area of row 2. To change the schematic, replace the PNG and rerun.
schematic_file <- file.path("figures", "Figure_1C.png")
if (!file.exists(schematic_file))
  stop("Panel 1C schematic not found: ", schematic_file,
       " (run from the project folder; the PNG is in figures/)")
if (!requireNamespace("png", quietly = TRUE))
  stop("Package 'png' is needed to read the panel 1C schematic: install.packages(\"png\")")
panel_1c_schematic <- wrap_elements(
  panel = grid::rasterGrob(png::readPNG(schematic_file), interpolate = TRUE)
)

# 2. Layout for 3 rows:
# Row 1: A (Map, with the Europe inset) and B (Species Tree) split the columns
# Row 2: C (BioRender schematic) spans both columns
# Row 3: D (Correlation 1) and E (Correlation 2) split the columns
# Row 4: F, the shared condition legend, centred across both columns
layout_design <- "
  AB
  CC
  DE
  FF
"

# 3. Assembly
final_figure <- panel_1a + panel_1b_species_tree_wrapped + panel_1c_schematic + total_correlation_p_overall + fig_1e +
  condition_legend +
  plot_layout(design = layout_design, heights = c(1, 1, 1, 0.04)) +   # last row: legend only
  plot_annotation(tag_levels = list(c("A", "B", "C", "D", "E", ""))) &   # "" = no letter for the legend
  theme(
    plot.tag = element_text(size = 10, face = "plain"),
    plot.tag.position = "topleft"
  )


# Export with a larger height to accommodate the 3 full rows
#ggsave("Figure_1_Final.pdf", 
#       plot = final_figure, 
#       width = 180, 
#       height = 220, 
#       units = "mm", 
#       device = cairo_pdf)
save_figure(final_figure, "Figure_1_Final.pdf", rows = 3)