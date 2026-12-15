library(tidyverse)
library(QTLseqr)
library(patchwork)

# ==============================================================================
# 0. Shared Plot Styling
# ==============================================================================
my_plot_theme <- theme_bw(base_size = 8) +
  theme(
    legend.position = "bottom",
    plot.title      = element_blank(), # Removes default QTLseqr titles
    axis.title      = element_text(size = 8),
    axis.text       = element_text(size = 6),
    strip.text      = element_text(size = 8, face = "bold"),
    legend.title    = element_text(size = 8),
    legend.text     = element_text(size = 6),
    legend.key.size = unit(3, "mm"),
    plot.margin     = margin(5, 5, 5, 5)
  )

# ==============================================================================
# 1. Load Pre-Calculated Data
# ==============================================================================
ju2610_low_data <- read.csv("JU2610_uni_vs_low_results.csv")
ed3005_low_data <- read.csv("ED3005_uni_vs_low_results.csv")

# Panel titles, in the style of the main figures
TITLE_JU2610 <- bquote("JU2610, " * italic("P. poae") * " MYb114 (33%)")
TITLE_ED3005 <- bquote("ED3005, " * italic("P. poae") * " MYb114 (33%)")

# ==============================================================================
# 1b. QTL regions (G', q < 0.01)
# ==============================================================================
# Same helper, constants and q as main_figure3.R, main_figure4.R and
# supp_fig18_reordered.R, so the shaded bands and the key here match the main
# figures exactly. Without this, these low-dose panels carried no shading while the
# matching main-figure panels did, which reads as though the lower dose found
# nothing. add_qtl_shading() is a no-op when a population has no region at q < 0.01,
# so a genuinely empty panel still shows no band.
QTL_Q     <- 0.01                              # same q as the threshold line
QTL_LABEL <- "QTL region (G', q < 0.01)"       # legend text
QTL_SHADE <- "grey78"                          # shading colour

qtl_regions <- function(SNPset, q = QTL_Q) {
  if (!any(SNPset$qvalue < q, na.rm = TRUE)) {
    return(tibble(CHROM = character(), start = numeric(), end = numeric(),
                  posMaxGprime = numeric(), length = numeric()))
  }
  suppressWarnings(getQTLTable(SNPset = SNPset, method = "Gprime",
                               alpha = q, export = FALSE)) %>%
    ungroup() %>%
    transmute(CHROM = as.character(CHROM), start, end, posMaxGprime, length)
}

# Shaded band behind the QTLseqr line for each region
add_qtl_shading <- function(p, regions) {
  if (nrow(regions) == 0) return(p)
  band <- geom_rect(data = regions,
                    aes(xmin = start, xmax = end, ymin = -Inf, ymax = Inf,
                        fill = QTL_LABEL),
                    inherit.aes = FALSE, alpha = 0.55)
  p$layers <- c(list(band), p$layers)          # band goes underneath the lines
  p + scale_fill_manual(values = setNames(QTL_SHADE, QTL_LABEL), name = NULL)
}

ju2610_low_regions <- qtl_regions(ju2610_low_data)
ed3005_low_regions <- qtl_regions(ed3005_low_data)

# ==============================================================================
# 2. Build the Plots
# ==============================================================================

# JU2610
# QTLseqr's plotQTLStats() puts the axis title on the scale itself, with
# scale_x_continuous(name = "Genomic Position (Mb)"). A scale's own name takes
# precedence over labs(), so labs(x = ...) has no effect on these panels. Rename the
# scale in place instead, which keeps QTLseqr's Mb breaks and formatting.
if (!exists("rename_x_axis")) rename_x_axis <- function(p, label = "Genomic position (Mb)") {
  for (s in p$scales$scales) if ("x" %in% s$aesthetics) s$name <- label
  p
}

p3a <- add_qtl_shading(plotQTLStats(SNPset = ju2610_low_data, var = "Gprime", plotThreshold = TRUE, q = 0.01), ju2610_low_regions) + 
  my_plot_theme +
  ggtitle(TITLE_JU2610) +
  theme(plot.title = element_text(size = 8, face = "plain", hjust = 0))

p3b <- add_qtl_shading(plotQTLStats(SNPset = ju2610_low_data, var = "deltaSNP", plotIntervals = TRUE), ju2610_low_regions) + 
  my_plot_theme +
  theme(plot.title = element_blank())

# ED3005
p3c <- add_qtl_shading(plotQTLStats(SNPset = ed3005_low_data, var = "Gprime", plotThreshold = TRUE, q = 0.01), ed3005_low_regions) + 
  my_plot_theme +
  ggtitle(TITLE_ED3005) +
  theme(plot.title = element_text(size = 8, face = "plain", hjust = 0))

p3d <- add_qtl_shading(plotQTLStats(SNPset = ed3005_low_data, var = "deltaSNP", plotIntervals = TRUE), ed3005_low_regions) + 
  my_plot_theme +
  theme(plot.title = element_blank())

p3a <- rename_x_axis(p3a)
p3b <- rename_x_axis(p3b)
p3c <- rename_x_axis(p3c)
p3d <- rename_x_axis(p3d)

# ==============================================================================
# 3. Patchwork Assembly
# ==============================================================================

# ==============================================================================
# 3. Patchwork Assembly
# ==============================================================================
# One column per strain, as in the main figures: G' on top of delta(SNP-index)
layout_design <- "
  AC
  BD
"
final_figure_3 <- p3a + p3b + p3c + p3d +
  plot_layout(design = layout_design, guides = "collect") +
  plot_annotation(
    tag_levels = 'A',
    theme = theme(
      plot.tag = element_text(size = 10, face = "plain"), 
      plot.tag.position = "topleft"                          
    )
  ) &
  theme(
    legend.position = "bottom",
    legend.box = "horizontal"
  )
# Export
if (exists("save_figure")) {
  save_figure(final_figure_3, "supp_fig12.pdf", rows = 2)
} else {
  ggsave("supp_fig12.pdf", plot = final_figure_3, width = 180, height = 220 * 2 / 3,
         units = "mm", device = cairo_pdf)
}




library(QTLseqr)

# JU2610
ju2610_low_qtl <- getQTLTable(
  SNPset   = ju2610_low_data,
  method   = "Gprime",
  alpha    = 0.01,        # same q you used in plotQTLStats
  export   = TRUE,
  fileName = "ju2610_low_qtl_low_regions.csv"
)

# ED3005
ed3005_low_qtl <- getQTLTable(
  SNPset   = ed3005_low_data,
  method   = "Gprime",
  alpha    = 0.01,
  export   = TRUE,
  fileName = "ed3005_low_qtl_low_regions.csv"
)

