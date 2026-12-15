# ==============================================================================
# Figure 4 (based on Aaron's mock-up), with three layout changes and Supp. Fig. S26C-D moved in:
#   1. QTL regions (G', q < 0.01) shaded in A-D and marked on the panel E genotype tracks
#   2. Pathogen and dose in the panel titles
#   3. Delta(SNP-index) stacked under G' (one column per strain)
#   4. Panel E: PA14 phenotypes plus the MYb114 specificity test (former Supp. Fig. S26C-D)
#      as extra columns; JU2610 is the MYb114-sensitive positive control (MYb114 only)
# ==============================================================================
library(tidyverse)
library(QTLseqr)
library(patchwork)
library(DescTools)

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
# 1. Load Data (G8: Uninfected vs 50% Pathogen)
# ==============================================================================
# Loading the saved CSVs from your pipeline
ju2522_data <- read.csv("JU2522_G8_uni_vs_half_results.csv")
wn2050_data <- read.csv("WN2050_G8_uni_vs_half_results.csv")

# fileEncoding = "UTF-8-BOM": these CSVs start with a byte-order mark (harmless on a Mac, needed on Linux)
JU2522_embryo      <- read.csv("JU2522_RILs_PA14_avg_embryos.csv",     check.names = FALSE, fileEncoding = "UTF-8-BOM")
JU2522_gravid      <- read.csv("JU2522_RILs_PA14_gravid.csv",          check.names = FALSE, fileEncoding = "UTF-8-BOM")
JU2522_embryo_M114 <- read.csv("JU2522_RILs_specificity_embryos.csv",  check.names = FALSE, fileEncoding = "UTF-8-BOM")
JU2522_gravid_M114 <- read.csv("JU2522_RILs_specificity_gravid.csv",   check.names = FALSE, fileEncoding = "UTF-8-BOM")
geno_raw           <- readr::read_tsv("JU2522_RILs_joint.filtered.tsv", show_col_types = FALSE)

# ---- Settings for panel E ----
PARENT <- "JU2522"   # --B strain in vk hmm (gt = 2)
DONOR  <- "JYIS8"    # --A strain in vk hmm (gt = 1)
DONOR_LABEL <- "N2"   # how the donor is labelled on the plot

# Samples shown in panel E (names as they appear in the genotype file)
KEEP_SAMPLES <- c("JYIS8", "JU2522", "JU2522_RIL_J21", "JU2522_RIL_J24")

# Phenotype files call the donor "N2" (same strain as JYIS8 in sequencing)
PHENO_ALIASES <- c(N2 = DONOR)

# Positive control in the MYb114 test only (no genotype; empty in the PA14 and genotype columns)
EXTRA_LINES <- c("JU2610")

# Chromosomes shown (in this order) in the genotype panel
GENO_CHROM <- c("III", "X")

# ---- MOCK-UP CHANGE 2: pathogen / dose shown in the titles ----
# Edit these three lines if the wording should differ. The RIL assay dose is
# not recorded in the phenotype files, so panel E names the pathogen only.
TITLE_JU2522 <- bquote("JU2522, " * italic("P. aeruginosa") * " PA14 (50%)")
TITLE_WN2050 <- bquote("WN2050, " * italic("P. aeruginosa") * " PA14 (50%)")
TITLE_RILS   <- "JU2522 RILs"   # above panel E; panel F (MYb114 test) has its own title
TITLE_PA14   <- bquote(italic("P. aeruginosa") * " PA14")
TITLE_M114   <- bquote(italic("P. poae") * " MYb114")

# ---- MOCK-UP CHANGE 1: QTL regions ----
QTL_Q          <- 0.01                              # same q as the threshold line
QTL_LABEL      <- "QTL region (G', q < 0.01)"       # legend text
QTL_SHADE      <- "grey78"                          # shading in panels A-D
QTL_MIN_LENGTH <- 1e6   # regions shorter than this (bp) are not drawn on the
                        # panel E tracks (they are still shaded in A-B)

# Measures in panel E (left to right) and their labels in the supplementary tables
MEASURES_4E <- c("PA14_Embryo", "PA14_Gravid", "M114_Embryo", "M114_Gravid")
panel_labels_4e <- c(PA14_Embryo = "E: Average normalised embryo number, P. aeruginosa PA14",
                     PA14_Gravid = "E: % gravid, P. aeruginosa PA14",
                     M114_Embryo = "E: Average normalised embryo number, P. poae MYb114",
                     M114_Gravid = "E: % gravid, P. poae MYb114")

# Figure size and the share of the height given to panels A-D vs panel E
FIG4_HEIGHT_MM   <- 190
FIG4_HEIGHT_ABCD <- 2
FIG4_HEIGHT_E    <- 1.4   # 1.4 / (2 + 1.4) = 41% of the page, as in Figure 5

# ==============================================================================
# 2. Build the Plots
# ==============================================================================

# --- Panels A-D: QTL plots ---

# MOCK-UP CHANGE 1: significant regions straight from QTLseqr (same call as
# the QTL table export in section 4). Returns an empty table if nothing passes.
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
ju2522_regions <- qtl_regions(ju2522_data)
wn2050_regions <- qtl_regions(wn2050_data)

# MOCK-UP CHANGE 1: put a shaded band behind the QTLseqr line for each region
add_qtl_shading <- function(p, regions) {
  if (nrow(regions) == 0) return(p)
  band <- geom_rect(data = regions,
                    aes(xmin = start, xmax = end, ymin = -Inf, ymax = Inf,
                        fill = QTL_LABEL),
                    inherit.aes = FALSE, alpha = 0.55)
  p$layers <- c(list(band), p$layers)          # band goes underneath the lines
  p + scale_fill_manual(values = setNames(QTL_SHADE, QTL_LABEL), name = NULL)
}

# MOCK-UP CHANGE 3: G' on top (no x-axis), Delta(SNP-index) directly below it
# (no chromosome strips), so each chromosome lines up vertically.
top_of_stack <- theme(axis.title.x = element_blank(),
                      axis.text.x  = element_blank(),
                      axis.ticks.x = element_blank(),
                      plot.margin  = margin(t = 5, r = 5, b = 1, l = 5),
                      plot.title   = element_text(size = 8, face = "plain", hjust = 0))
bottom_of_stack <- theme(strip.background = element_blank(),
                         strip.text       = element_blank(),
                         plot.margin      = margin(t = 1, r = 5, b = 5, l = 5))

# QTLseqr's plotQTLStats() puts the axis title on the scale itself, with
# scale_x_continuous(name = "Genomic Position (Mb)"). A scale's own name takes
# precedence over labs(), so labs(x = ...) has no effect on these panels. Rename the
# scale in place instead, which keeps QTLseqr's Mb breaks and formatting.
if (!exists("rename_x_axis")) rename_x_axis <- function(p, label = "Genomic position (Mb)") {
  for (s in p$scales$scales) if ("x" %in% s$aesthetics) s$name <- label
  p
}

gprime_panel <- function(SNPset, regions, title) {
  p <- plotQTLStats(SNPset = SNPset, var = "Gprime", plotThreshold = TRUE, q = QTL_Q)
  rename_x_axis(add_qtl_shading(p, regions) + my_plot_theme + ggtitle(title) + top_of_stack)
}
deltasnp_panel <- function(SNPset, regions) {
  p <- plotQTLStats(SNPset = SNPset, var = "deltaSNP", plotIntervals = TRUE)
  rename_x_axis(add_qtl_shading(p, regions) + my_plot_theme + bottom_of_stack)
}

# JU2522 (G8 half vs uni): A on top of B
p4a <- gprime_panel(ju2522_data, ju2522_regions, TITLE_JU2522)
p4b <- deltasnp_panel(ju2522_data, ju2522_regions)

# WN2050 (G8 half vs uni): C on top of D
p4c <- gprime_panel(wn2050_data, wn2050_regions, TITLE_WN2050)
p4d <- deltasnp_panel(wn2050_data, wn2050_regions)

# --- Panel E: Embryo + Gravid + Genotype ---

## One naming scheme for both the genotype and phenotype files:
## "JU2522_RIL_J11", "JU2522.RIL.J11", "RIL_J11" -> "RIL J11";
## "jyIs8" / "JYIS8" -> "JYIS8"
clean_name <- function(x) {
  x <- trimws(gsub("[._]+", " ", x))
  x <- sub(paste0("^", PARENT, " RIL"), "RIL", x)
  ifelse(toupper(x) == toupper(DONOR), DONOR, x)
}

## Genotype data (only the samples selected for panel E)
df_geno <- geno_raw %>%
  filter(chrom != "MtDNA",
         sample %in% KEEP_SAMPLES) %>%
  mutate(gt = ifelse(gt == 1, DONOR, PARENT),
         sample = clean_name(sample))

## Row order (top to bottom): donor, parent, then RILs by number (J21, J24)
rils   <- unique(df_geno$sample[grepl("^RIL ", df_geno$sample)])
ril_id <- sub("^RIL ", "", rils)
rils   <- rils[order(gsub("[0-9]", "", ril_id), as.numeric(gsub("[^0-9]", "", ril_id)))]

line_order <- rev(c(DONOR, PARENT, rils, EXTRA_LINES))   # reversed: first strain at the top

## JU2610 was assayed on MYb114 only, so it is left out of the PA14 panels rather than
## drawn as an empty row. The space it would have taken is kept as blank padding below,
## so the four shared lines stay on the same rows as in panel F and in the genotype tracks.
line_order_pa14 <- setdiff(line_order, EXTRA_LINES)

df_geno$sample <- factor(df_geno$sample, levels = line_order)
df_geno$index  <- as.numeric(df_geno$sample)

## Display-only relabel: "JYIS8" -> "N2"
display_label <- function(x) ifelse(x == DONOR, DONOR_LABEL, x)

## Reshape embryo + gravid to long format (individual replicates)
to_long <- function(df, measure_name) {
  df %>%
    pivot_longer(cols = everything(), names_to = "name", values_to = "value") %>%
    filter(!is.na(value)) %>%
    mutate(measure = measure_name)
}

combined_long <- bind_rows(to_long(JU2522_embryo,      "PA14_Embryo"),
                           to_long(JU2522_gravid,      "PA14_Gravid"),
                           to_long(JU2522_embryo_M114, "M114_Embryo"),
                           to_long(JU2522_gravid_M114, "M114_Gravid")) %>%
  mutate(name = clean_name(name),
         # "N2" -> "JYIS8"
         name = ifelse(name %in% names(PHENO_ALIASES), unname(PHENO_ALIASES[name]), name),
         # bare RIL IDs in the phenotype files (e.g. "J21") -> "RIL J21"
         name = ifelse(paste("RIL", name) %in% line_order, paste("RIL", name), name)) %>%
  # keep only the lines selected for panel E
  filter(name %in% line_order)

## Sanity check: every genotyped line needs all four measures; the extra lines need the MYb114 ones
required <- bind_rows(expand_grid(name = setdiff(line_order, EXTRA_LINES), measure = MEASURES_4E),
                      expand_grid(name = EXTRA_LINES, measure = c("M114_Embryo", "M114_Gravid")))
missing <- anti_join(required, distinct(combined_long, measure, name), by = c("name", "measure"))
if (nrow(missing) > 0) {
  stop("Missing phenotype data for: ", paste(missing$name, missing$measure, collapse = "; "),
       "\nCheck the column names in the phenotype files or add them to PHENO_ALIASES.")
}
combined_long <- combined_long %>% mutate(name = factor(name, levels = line_order))

## Summarise mean/SD per line per measure (for SD bars + mean point)
summary_df <- combined_long %>%
  group_by(measure, name) %>%
  summarise(mean = mean(value), sd = sd(value), n = n(), .groups = "drop")

## --- Binomial mixed model: every line vs the control, separately per measure ---
## The model is fitted in binomial_model_panels.R (see binomial_model.R); here the
## adjusted p-values are looked up, and the plotted means are checked against the
## data the model used. NOTE: keep "JYIS8" in all logic below; it must match the
## strain name used in the data for the joins to work.
if (!exists("binomial_p")) source("binomial_model_panels.R")
binomial_result <- function(df, measure_name, control_strain, figure, model_measure) {
  d <- df %>%
    filter(measure == measure_name, name != control_strain) %>%
    group_by(name) %>%
    summarise(mean = mean(value), .groups = "drop") %>%
    mutate(name = as.character(name))
  tibble(
    name    = d$name,
    measure = measure_name,
    p_adj   = binomial_p(figure, model_measure, d$name, d$mean)
  )
}

# "" (not "ns") so non-significant lines show no stars on the figure
stars_from_p <- function(p) {
  case_when(
    p < 0.001 ~ "***",
    p < 0.01  ~ "**",
    p < 0.05  ~ "*",
    TRUE ~ ""
  )
}

sig_donor <- map_dfr(MEASURES_4E, ~ binomial_result(
  combined_long, .x, DONOR,
  figure        = if (grepl("^PA14", .x)) "Fig 4E" else "Fig 4F",
  model_measure = if (grepl("Embryo$", .x)) "normalised embryo number" else "% gravid")) %>% mutate(stars_donor = stars_from_p(p_adj)) %>% dplyr::select(measure, name, stars_donor)

summary_df <- summary_df %>%
  mutate(name = as.character(name)) %>%
  left_join(sig_donor, by = c("measure", "name")) %>%
  mutate(stars_donor = replace_na(stars_donor, ""),
         name = factor(name, levels = line_order))

## MOCK-UP CHANGE 1: extra space above the top row of panel E for the QTL bar.
## The same amount is added to the phenotype panels so the rows stay aligned.
QTL_ROW <- 0.45

## Phenotype panel (embryo or gravid); stars = significance vs N2
# Genotype legend names the strain that was sequenced. The donor parent is ERT54;
# the y-axis row keeps DONOR_LABEL ("N2") because that row shows N2 phenotype data.
star_labels <- setNames(c(PARENT, "ERT54"), c(PARENT, DONOR))   # genotype legend labels

pheno_panel <- function(measure_name, x_label, title, y_labels_right = FALSE,
                        lines = line_order) {
  pts  <- combined_long %>% filter(measure == measure_name)
  summ <- summary_df    %>% filter(measure == measure_name)
  
  p <- ggplot() +
    geom_jitter(data = pts, aes(x = value, y = name),
                height = 0.2, width = 0, size = 0.6, alpha = 0.5, color = "gray50") +
    geom_errorbarh(data = summ, aes(xmin = mean - sd, xmax = mean + sd, y = name),
                   height = 0, color = "gray20", linewidth = 0.35) +
    geom_point(data = summ, aes(x = mean, y = name), size = 1.5, color = "black") +
    geom_text(data = summ,
              aes(x = mean + sd, y = name, label = stars_donor),
              hjust = -0.2, vjust = 0.75, size = 2.3) +
    # limits pin the row order; add = 0.5 lines rows up with the genotype panel
    # one row of blank space for every line this panel leaves out, so the row
    # pitch matches the panels that show them all
    scale_y_discrete(limits = lines,
                     expand = expansion(add = c(0.5 + length(setdiff(line_order, lines)),
                                                0.5 + QTL_ROW)),
                     position = if (y_labels_right) "right" else "left",
                     labels = display_label) +
    scale_x_continuous(expand = expansion(mult = c(0.05, 0.18))) +
    labs(x = x_label, y = NULL, title = title) +
    my_plot_theme +
    theme(panel.grid.minor = element_blank(),
          plot.title = element_text(size = 8, face = "plain", hjust = 0))
  
  if (!y_labels_right) {
    p <- p + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
  }
  p
}

# Each pathogen is named once, above its pair of panels (the title runs across both)
# Panel E = PA14 phenotypes + genotypes (row labels between them); panel F = the MYb114
# specificity test, to the right of the genotypes, on the same rows.
pa14_embryo_p <- pheno_panel("PA14_Embryo", "Average normalised\nembryo number", TITLE_PA14, lines = line_order_pa14)
pa14_gravid_p <- pheno_panel("PA14_Gravid", "% gravid",                     " ", y_labels_right = TRUE, lines = line_order_pa14)
m114_embryo_p <- pheno_panel("M114_Embryo", "Average normalised\nembryo number", TITLE_M114) +
  labs(tag = "F") +                                   # its own panel letter, inside panel E's row
  theme(plot.tag = element_text(size = 10, face = "plain"), plot.tag.position = "topleft")
m114_gravid_p <- pheno_panel("M114_Gravid", "% gravid",                     " ", y_labels_right = TRUE)   # row labels repeated for panel F

## Genotype panels: one small plot per chromosome (no facet strips), each
## with its chromosome in the x-axis title. Without strips, every panel in
## row E has the same top and bottom, so the x-axes stay attached and the
## "E" tag sits beside the panels as in Figure 5.
geno_fill <- scale_fill_manual(
  values = setNames(c("#0080FF", "#FF8000"), c(PARENT, DONOR)),
  limits = c(PARENT, DONOR),
  labels = star_labels,
  name   = "Genotype"
)

## MOCK-UP CHANGE 1: QTL regions on the chromosomes shown in panel E
geno_regions <- ju2522_regions %>%
  filter(CHROM %in% GENO_CHROM, length >= QTL_MIN_LENGTH)

geno_chrom_plot <- function(ch, last = FALSE) {
  n_rows <- length(line_order)
  reg    <- geno_regions %>% filter(CHROM == ch)
  edges  <- tibble(x = c(reg$start, reg$end))
  
  ggplot(df_geno %>% filter(chrom == ch)) +
    geom_rect(aes(xmin = start, xmax = end, ymin = index, ymax = index + 1, fill = gt)) +
    # region boundaries: white underlay so the dashes read on blue and orange
    geom_segment(data = edges, aes(x = x, xend = x, y = 1, yend = n_rows + 1),
                 colour = "white", linewidth = 0.7) +
    geom_segment(data = edges,
                 aes(x = x, xend = x, y = 1, yend = n_rows + 1, linetype = QTL_LABEL),
                 colour = "black", linewidth = 0.35) +
    # bar above the top row spanning the region, triangle at the G' peak
    geom_rect(data = reg,
              aes(xmin = start, xmax = end,
                  ymin = n_rows + 1 + 0.14, ymax = n_rows + 1 + 0.26),
              fill = "grey25") +
    geom_point(data = reg,
               aes(x = posMaxGprime, y = n_rows + 1 + 0.20, shape = "G' peak"),
               size = 1.8, fill = "white", colour = "black", stroke = 0.4) +
    scale_linetype_manual(values = setNames("dashed", QTL_LABEL), name = NULL) +
    scale_shape_manual(values = c("G' peak" = 25), name = NULL) +
    geno_fill +
    scale_x_continuous(labels = \(x) x / 1e6, expand = c(0, 0)) +
    scale_y_continuous(limits = c(1, n_rows + 1 + QTL_ROW), expand = c(0, 0)) +
    labs(x = paste0("Chr ", ch, " position (Mb)"), y = NULL, title = " ") +   # blank title keeps rows aligned
    my_plot_theme +
    theme(plot.title   = element_text(size = 8),
          axis.text.y  = element_blank(),
          axis.ticks.y = element_blank(),
          panel.grid   = element_blank(),
          plot.margin  = margin(t = 5, r = if (last) 5 else 1.5, b = 5, l = 1.5))
}

geno_plots <- map(seq_along(GENO_CHROM),
                  ~ geno_chrom_plot(GENO_CHROM[.x], last = .x == length(GENO_CHROM)))

# Width of each chromosome plot proportional to its length; together they
# take the same share of the row as the single genotype panel did (2 units)
chrom_len  <- map_dbl(GENO_CHROM, ~ max(df_geno$end[df_geno$chrom == .x]))
geno_width <- 2.4 * chrom_len / sum(chrom_len)

## Assemble panel E
# l = 14 on the embryo panel leaves room for the "E" tag on its left
pa14_embryo_p <- pa14_embryo_p + theme(plot.margin = margin(t = 1, r = 2, b = 1, l = 14))
pa14_gravid_p <- pa14_gravid_p + theme(plot.margin = margin(t = 1, r = 2, b = 1, l = 2))
m114_embryo_p <- m114_embryo_p + theme(plot.margin = margin(t = 1, r = 2, b = 1, l = 16))
m114_gravid_p <- m114_gravid_p + theme(plot.margin = margin(t = 1, r = 2, b = 1, l = 2))

panel_e_raw <- wrap_plots(c(list(pa14_embryo_p, pa14_gravid_p), geno_plots, list(m114_embryo_p, m114_gravid_p)), nrow = 1) +
  plot_layout(widths = c(1, 1, geno_width, 1, 1), guides = "collect") +
  # MOCK-UP CHANGE 2: pathogen named above panel E
  plot_annotation(title = TITLE_RILS,
                  # t = 12 drops the title to the level of the "E" tag; l = 14
                  # starts it at the left edge of the first panel
                  theme = theme(plot.title = element_text(size = 8, face = "plain",
                                                          margin = margin(t = 4, l = 14, b = 1)))) &
  theme(legend.position = "bottom", legend.box = "horizontal")

# wrap as one element so it gets a single tag ("E"), placed beside the
# top-left of the panels as in Figure 5
panel_e <- wrap_elements(full = panel_e_raw) +
  theme(
    plot.margin = margin(t = 0, r = 5, b = 2, l = 5),   # trimmed: the row was losing ~17 mm to margins
    plot.tag    = element_text(size = 10, face = "plain")
  )

# ==============================================================================
# 3. Patchwork Assembly
# ==============================================================================
# MOCK-UP CHANGE 3: one column per strain. A (G') sits on B (Delta SNP-index)
# for JU2522; C sits on D for WN2050. The interval / QTL legends are identical
# across panels, so they are collected and drawn once under the A-D block.
layout_abcd <- "
  AC
  BD
"
panels_abcd <- wrap_plots(A = p4a, B = p4b, C = p4c, D = p4d, design = layout_abcd) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.box = "horizontal",
        legend.margin = margin(t = 0, b = 0))

final_figure_4 <- panels_abcd / panel_e +
  plot_layout(heights = c(FIG4_HEIGHT_ABCD, FIG4_HEIGHT_E)) +   # panel E compressed vertically
  plot_annotation(tag_levels = 'A') &
  theme(
    plot.tag = element_text(size = 10, face = "plain"),
    plot.tag.position = "topleft"
  )

final_figure_4   # view in RStudio

# Export
#ggsave("Figure_4_Final.pdf",
#       plot = final_figure_4,
#       width = 180,
#       height = FIG4_HEIGHT_MM,
#       units = "mm",
#       device = cairo_pdf)
save_figure(final_figure_4, "Figure_4_Final.pdf", rows = 3)

# ==============================================================================
# 4. QTL Table Export
# ==============================================================================
# JU2522 (G8, uninfected vs half pathogen)
ju2522_qtl <- getQTLTable(
  SNPset   = ju2522_data,
  method   = "Gprime",
  alpha    = 0.01,
  export   = TRUE,
  fileName = "JU2522_G8_QTL_half_regions.csv"
)

# WN2050 (G8, uninfected vs half pathogen)
wn2050_qtl <- getQTLTable(
  SNPset   = wn2050_data,
  method   = "Gprime",
  alpha    = 0.01,
  export   = TRUE,
  fileName = "WN2050_G8_QTL_half_regions.csv"
)

JU2522_fitness     <- combined_long
JU2522_breakpoints <- df_geno
JU2522_summary     <- summary_df
df_geno_JU2522     <- df_geno

# ==============================================================================
# 5. Panel E stats: descriptives, Dunnett vs N2, normality, Levene
# ==============================================================================

# Shapiro-Wilk that returns NA instead of erroring when n < 3 or all values
# are identical (only defined here if you haven't defined it elsewhere)
if (!exists("safe_shapiro")) {
  safe_shapiro <- function(x) {
    x <- x[!is.na(x)]
    if (length(x) < 3 || length(x) > 5000 || length(unique(x)) < 2) {
      return(c(W = NA_real_, p = NA_real_))
    }
    t <- shapiro.test(x)
    c(W = unname(t$statistic), p = t$p.value)
  }
}

panel_e_stats <- function(fitness, donor, donor_label, line_order,
                          measures = c("Embryo", "Gravid")) {
  
  relabel <- function(x) ifelse(x == donor, donor_label, x)
  
  # Binomial mixed model output for one measure column, from the same fit that gives
  # the figure its asterisks (binomial_model_panels.R). PA14 columns are panel 4E,
  # MYb114 columns panel 4F.
  binomial_table <- function(m, suffix) {
    binomial_full(figure  = if (grepl("^PA14", m)) "Fig 4E" else "Fig 4F",
                  measure = if (grepl("Embryo$", m)) "normalised embryo number" else "% gravid",
                  suffix  = suffix,
                  strains   = fitness$name[fitness$measure == m]) %>%
      mutate(measure = m, .before = 1)
  }
  
  desc <- fitness %>%
    group_by(measure, name) %>%
    summarise(n = n(), mean = mean(value), sd = sd(value),
              median = median(value), .groups = "drop") %>%
    mutate(name = as.character(name))
  
  # Binomial mixed model vs the control only (the same fit as the figure's stars)
  stats <- desc %>%
    left_join(map_dfr(measures, ~ binomial_table(.x, donor_label)),
              by = c("measure", "name")) %>%
    mutate(name = factor(relabel(name), levels = relabel(rev(line_order)))) %>%
    arrange(measure, name)
  
  normality <- map_dfr(measures, function(m) {
    d <- fitness %>% filter(measure == m) %>% droplevels()
    per_line <- d %>%
      group_by(name) %>%
      summarise(n         = n(),
                shapiro_W = unname(safe_shapiro(value)["W"]),
                shapiro_p = unname(safe_shapiro(value)["p"]),
                .groups = "drop") %>%
      mutate(name = relabel(as.character(name)))
    res <- safe_shapiro(residuals(aov(value ~ name, data = d)))
    bind_rows(per_line,
              tibble(name = "All lines (ANOVA residuals)", n = nrow(d),
                     shapiro_W = unname(res["W"]), shapiro_p = unname(res["p"]))) %>%
      mutate(measure = m, .before = 1)
  })
  
  levene <- map_dfr(measures, function(m) {
    d <- fitness %>% filter(measure == m) %>% droplevels()
    lev <- DescTools::LeveneTest(value ~ name, data = d)
    tibble(measure = m, F_value = lev[1, "F value"],
           df1 = lev[1, "Df"], df2 = lev[2, "Df"], levene_p = lev[1, "Pr(>F)"])
  })
  
  list(stats = stats, normality = normality, levene = levene)
}

# Relabel "Embryo"/"Gravid" -> "E: Average normalised embryo number"/"E: % gravid"
# and call the column "panel", matching fig4e_raw below.
# (panel_e_stats() rebuilds the tables from scratch, so rerunning is safe.)
relabel_measure <- function(df) {
  df %>%
    mutate(measure = unname(panel_labels_4e[measure])) %>%
    rename(panel = measure)
}

# ---- Figure 4E ----
fig4e <- panel_e_stats(JU2522_fitness, donor = DONOR, donor_label = DONOR_LABEL,
                       line_order = line_order, measures = MEASURES_4E)
fig4e <- lapply(fig4e, relabel_measure)

fig4e$stats
fig4e$normality
fig4e$levene

# ==============================================================================
# 6. Raw data for supplementary data (same layout as fig3e_raw / fig5de$raw)
# ==============================================================================
fig4e_raw <- JU2522_fitness %>%
  arrange(factor(measure, levels = MEASURES_4E),
          factor(name, levels = rev(line_order))) %>%   # same order as the figure, top to bottom
  transmute(panel  = unname(panel_labels_4e[measure]),
            strain = display_label(as.character(name)),  # JYIS8 shown as "N2", as on the figure
            value)

fig4e_raw