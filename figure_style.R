# ==============================================================================
# figure_style.R  -  one place for figure size, fonts and saving
#
# source("figure_style.R") near the top of pheno6_bac_v3.R, before the figure
# scripts, then end each figure script with:
#
#   save_figure(final_figure_3, "Figure_3_Final.pdf", rows = 3)
#
# rows = how many rows of panels the figure has (1, 2 or 3): the height is
# 220 mm for 3 rows, 2/3 of that for 2 rows and 1/3 for 1 row, so a row of
# panels is the same height in every figure. Use fractions for in-between
# layouts (e.g. rows = 2.5).
# ==============================================================================

# ------------------------------------------------------------------------------
# Shared colours and labels
#
# Every plot that colours by pathogen condition uses cond_colors, so a reader
# who learns the key in Figure 2 can carry it to every other panel. Before this
# was shared there were four different palettes: Figure 2, Supp. Fig. S7A (the
# ggplot default), the mini-PhenoMIP growth curves and the per-pool violins.
#
# The colours follow the pathogen tree in Figure 1B: the P. aeruginosa /
# P. vranovensis pair in purples, the two P. poae strains in greens, MYb395 in
# orange, the uninfected control in grey.
# ------------------------------------------------------------------------------
cond_colors <- c(MO = "grey45", PA = "#762A83", PV = "#AF8DC3",
                 M395 = "#E08214", M114 = "#1B7837", M117 = "#5AAE61")

cond_linetypes <- c(MO = "22", PA = "solid", PV = "solid",
                    M395 = "solid", M114 = "solid", M117 = "solid")

pool_colors <- c("pool1" = "purple", "pool2" = "green", "pool3" = "orange",
                 "control" = "pink")

# Full names, as plotmath so the species is italic and the strain upright
fig2_cond_labels <- c(
  MO   = "'Uninfected control'",
  PA   = "italic('P. aeruginosa')~'PA14'",
  PV   = "italic('P. vranovensis')~'BIGb446'",
  M395 = "italic('P. canadensis')~'MYb395'",
  M114 = "italic('P. poae')~'MYb114'",
  M117 = "italic('P. poae')~'MYb117'"
)
label_conditions <- function(x) parse(text = fig2_cond_labels[as.character(x)])

# Strain names alone, for axes with no room for the species
short_labels <- c(PA = "PA14", PV = "BIGb446", M395 = "MYb395",
                  M114 = "MYb114", M117 = "MYb117")

# Use in place of scale_colour_manual(): `+ scale_condition_colour()`.
# full_names = FALSE keeps the short codes (PA, PV, ...) in the legend.
scale_condition_colour <- function(name = NULL, full_names = TRUE, ...) {
  ggplot2::scale_colour_manual(
    values = cond_colors, name = name,
    labels = if (full_names) label_conditions else ggplot2::waiver(), ...)
}
scale_condition_fill <- function(name = NULL, full_names = TRUE, ...) {
  ggplot2::scale_fill_manual(
    values = cond_colors, name = name,
    labels = if (full_names) label_conditions else ggplot2::waiver(), ...)
}

FIG_WIDTH_MM   <- 180     # single column of a two-column page, full width
FIG_HEIGHT_MM  <- 220     # a full page: three rows of panels
FIG_DPI        <- 600     # only used by raster formats (.tif, .png); PDF is vector

# Text sizes (pt). 8 pt is the smallest most journals accept for labels.
FIG_BASE_SIZE  <- 8       # axis titles, strip and legend titles
FIG_SMALL_SIZE <- 6       # axis text, legend text, in-panel annotations
FIG_TAG_SIZE   <- 10      # panel letters (A, B, C ...)
FIG_FONT       <- ""      # "" = device default; set to "Arial" or "Helvetica" for submission

fig_height <- function(rows = 3) FIG_HEIGHT_MM * rows / 3

# Shared theme: use as `+ theme_paper()` in place of theme_bw(base_size = 8).
theme_paper <- function(base_size = FIG_BASE_SIZE, base_family = FIG_FONT) {
  theme_bw(base_size = base_size, base_family = base_family) +
    theme(
      axis.title       = element_text(size = base_size),
      axis.text        = element_text(size = FIG_SMALL_SIZE),
      strip.text       = element_text(size = base_size, face = "bold"),
      legend.title     = element_text(size = base_size),
      legend.text      = element_text(size = FIG_SMALL_SIZE),
      legend.key.size  = unit(3, "mm"),
      legend.position  = "bottom",
      plot.title       = element_text(size = base_size, face = "plain", hjust = 0),
      plot.tag         = element_text(size = FIG_TAG_SIZE, face = "plain"),
      panel.grid.minor = element_blank()
    )
}

# Save one figure. file: ".pdf" (vector, for the manuscript) or ".tif"/".png"
# (raster at FIG_DPI, for submission systems that ask for them).
save_figure <- function(plot, file, rows = 3, width = FIG_WIDTH_MM, height = NULL) {
  if (is.null(height)) height <- fig_height(rows)
  ext <- tolower(tools::file_ext(file))
  if (ext == "pdf") {
    ggsave(file, plot, width = width, height = height, units = "mm", device = cairo_pdf)
  } else if (ext == "tif" || ext == "tiff") {
    ggsave(file, plot, width = width, height = height, units = "mm", dpi = FIG_DPI,
           device = ragg::agg_tiff, compression = "lzw", background = "white")
  } else {
    ggsave(file, plot, width = width, height = height, units = "mm", dpi = FIG_DPI, bg = "white")
  }
  message(sprintf("%s: %.0f x %.0f mm (%g rows)", file, width, height, rows))
  invisible(file)
}
