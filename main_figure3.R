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
# 1. Load Data
# ==============================================================================
ju2610_data <- read.csv("JU2610_uni_vs_full_results.csv")
ed3005_data <- read.csv("ED3005_uni_vs_full_results.csv")

JU2610_embryo <- read.csv("JU2610_RILs_M114_avg_embryos.csv", check.names = FALSE, fileEncoding = "UTF-8-BOM")
JU2610_gravid <- read.csv("JU2610_RILs_M114_gravid.csv",      check.names = FALSE, fileEncoding = "UTF-8-BOM")
geno_raw      <- readr::read_tsv("JU2610_RILs_joint.filtered.tsv", show_col_types = FALSE)

# ---- Settings for panel E ----
PARENT <- "JU2610"   # --B strain in vk hmm (gt = 2)
DONOR  <- "JYIS8"    # --A strain in vk hmm (gt = 1)
DONOR_LABEL <- "N2"   # how the donor is labelled on the plot

# Phenotype files call the donor "N2" (same strain as JYIS8 in sequencing)
PHENO_ALIASES <- c(N2 = DONOR)

# Chromosomes shown (as facets, in this order) in the genotype panel
GENO_CHROM <- c("IV", "X")

# Pathogen and dose shown in the panel titles (following Aaron's Figure 4 mock-up)
TITLE_JU2610 <- bquote("JU2610, " * italic("P. poae") * " MYb114 (100%)")
TITLE_ED3005 <- bquote("ED3005, " * italic("P. poae") * " MYb114 (100%)")
TITLE_RILS   <- bquote("JU2610 RILs, " * italic("P. poae") * " MYb114")

# QTL regions (G', q < 0.01): shaded in A-D and marked on the panel E genotype tracks
QTL_Q          <- 0.01                              # same q as the threshold line
QTL_LABEL      <- "QTL region (G', q < 0.01)"       # legend text
QTL_SHADE      <- "grey78"                          # shading in panels A-D
QTL_MIN_LENGTH <- 1e6   # regions shorter than this (bp) are not drawn on the panel E tracks

# Panel labels used in the supplementary tables (same style as Figure 5D-E / Supp Fig 22)
panel_labels_3e <- c(Embryo = "E: Average normalised embryo number",
                     Gravid = "E: % gravid")

# Figure size and the share of the height given to panels A-D vs panel E
FIG3_HEIGHT_MM   <- 220
FIG3_HEIGHT_ABCD <- 2
FIG3_HEIGHT_E    <- 1

# ==============================================================================
# 2. Build the Plots
# ==============================================================================

# --- Panels A-D: QTL plots ---

# Significant regions straight from QTLseqr (same call as the QTL table export in section 4)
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
ju2610_regions <- qtl_regions(ju2610_data)
ed3005_regions <- qtl_regions(ed3005_data)

# Shaded band behind the QTLseqr line for each region
add_qtl_shading <- function(p, regions) {
  if (nrow(regions) == 0) return(p)
  band <- geom_rect(data = regions,
                    aes(xmin = start, xmax = end, ymin = -Inf, ymax = Inf, fill = QTL_LABEL),
                    inherit.aes = FALSE, alpha = 0.55)
  p$layers <- c(list(band), p$layers)          # band goes underneath the lines
  p + scale_fill_manual(values = setNames(QTL_SHADE, QTL_LABEL), name = NULL)
}

# G' on top (no x-axis), Delta(SNP-index) directly below it (no chromosome strips),
# so each chromosome lines up vertically within a strain's column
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

# JU2610 (100% MYb114 vs uninfected): A on top of B
p3a <- gprime_panel(ju2610_data, ju2610_regions, TITLE_JU2610)
p3b <- deltasnp_panel(ju2610_data, ju2610_regions)

# ED3005 (100% MYb114 vs uninfected): C on top of D
p3c <- gprime_panel(ed3005_data, ed3005_regions, TITLE_ED3005)
p3d <- deltasnp_panel(ed3005_data, ed3005_regions)

# --- Panel E: Embryo + Gravid + Genotype ---

## One naming scheme for both the genotype and phenotype files:
## "JU2610_RIL_JU13", "JU2610.RIL.JU13", "RIL_JU13" -> "RIL JU13";
## "jyIs8" / "JYIS8" -> "JYIS8"
clean_name <- function(x) {
  x <- trimws(gsub("[._]+", " ", x))
  x <- sub(paste0("^", PARENT, " RIL"), "RIL", x)
  ifelse(toupper(x) == toupper(DONOR), DONOR, x)
}

## Genotype data
df_geno <- geno_raw %>%
  filter(chrom != "MtDNA") %>%
  mutate(gt = ifelse(gt == 1, DONOR, PARENT),
         sample = clean_name(sample))

## Row order (top to bottom): donor, parent, then RILs by number (JU4, JU13, ...)
rils   <- unique(df_geno$sample[grepl("^RIL ", df_geno$sample)])
ril_id <- sub("^RIL ", "", rils)
rils   <- rils[order(gsub("[0-9]", "", ril_id), as.numeric(gsub("[^0-9]", "", ril_id)))]

line_order <- rev(c(DONOR, PARENT, rils))   # reversed: first strain at the top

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

combined_long <- bind_rows(to_long(JU2610_embryo, "Embryo"),
                           to_long(JU2610_gravid, "Gravid")) %>%
  mutate(name = clean_name(name),
         # "N2" -> "JYIS8"
         name = ifelse(name %in% names(PHENO_ALIASES), unname(PHENO_ALIASES[name]), name),
         # bare RIL IDs in the phenotype files (e.g. "JU13") -> "RIL JU13"
         name = ifelse(paste("RIL", name) %in% line_order, paste("RIL", name), name))

## Sanity check: every phenotype line must match a genotyped line
unmatched <- setdiff(unique(combined_long$name), line_order)
if (length(unmatched) > 0) {
  stop("These phenotype columns don't match any genotyped strain: ",
       paste(unmatched, collapse = ", "),
       "\nGenotyped strains: ", paste(rev(line_order), collapse = ", "),
       "\nAdd them to PHENO_ALIASES if they're another name for a genotyped strain.")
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

sig_donor <- bind_rows(
  binomial_result(combined_long, "Embryo", DONOR, "Fig 3E", "normalised embryo number"),
  binomial_result(combined_long, "Gravid", DONOR, "Fig 3E", "% gravid")
) %>% mutate(stars_donor = stars_from_p(p_adj)) %>% dplyr::select(measure, name, stars_donor)

summary_df <- summary_df %>%
  mutate(name = as.character(name)) %>%
  left_join(sig_donor, by = c("measure", "name")) %>%
  mutate(stars_donor = replace_na(stars_donor, ""),
         name = factor(name, levels = line_order))

## Extra space above the top row of panel E for the QTL bar; the same amount is added to the
## phenotype panels so the rows stay aligned.
QTL_ROW <- 0.45

## Phenotype panel (embryo or gravid); stars = significance vs N2
# Genotype legend names the strain that was sequenced. The donor parent is ERT54;
# the y-axis row keeps DONOR_LABEL ("N2") because that row shows N2 phenotype data.
star_labels <- setNames(c(PARENT, "ERT54"), c(PARENT, DONOR))   # genotype legend labels

pheno_panel <- function(measure_name, x_label, y_labels_right = FALSE) {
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
    scale_y_discrete(limits = line_order, expand = expansion(add = c(0.5, 0.5 + QTL_ROW)),
                     position = if (y_labels_right) "right" else "left",
                     labels = display_label) +
    scale_x_continuous(expand = expansion(mult = c(0.05, 0.18))) +
    labs(x = x_label, y = NULL) +
    my_plot_theme +
    theme(panel.grid.minor = element_blank())
  
  if (!y_labels_right) {
    p <- p + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
  }
  p
}

embryo_p <- pheno_panel("Embryo", "Average normalised embryo number")
gravid_p <- pheno_panel("Gravid", "% gravid", y_labels_right = TRUE)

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

## QTL regions on the chromosomes shown in panel E (JU2610 BSA)
geno_regions <- ju2610_regions %>%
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
              aes(xmin = start, xmax = end, ymin = n_rows + 1 + 0.14, ymax = n_rows + 1 + 0.26),
              fill = "grey25") +
    geom_point(data = reg,
               aes(x = posMaxGprime, y = n_rows + 1 + 0.20, shape = "G' peak"),
               size = 1.8, fill = "white", colour = "black", stroke = 0.4) +
    scale_linetype_manual(values = setNames("dashed", QTL_LABEL), name = NULL) +
    scale_shape_manual(values = c("G' peak" = 25), name = NULL) +
    geno_fill +
    scale_x_continuous(labels = \(x) x / 1e6, expand = c(0, 0)) +
    scale_y_continuous(limits = c(1, n_rows + 1 + QTL_ROW), expand = c(0, 0)) +
    labs(x = paste0("Chr ", ch, " position (Mb)"), y = NULL) +
    my_plot_theme +
    theme(axis.text.y  = element_blank(),
          axis.ticks.y = element_blank(),
          panel.grid   = element_blank(),
          plot.margin  = margin(t = 5, r = if (last) 5 else 1.5, b = 5, l = 1.5))
}

geno_plots <- map(seq_along(GENO_CHROM),
                  ~ geno_chrom_plot(GENO_CHROM[.x], last = .x == length(GENO_CHROM)))

# Width of each chromosome plot proportional to its length; together they
# take the same share of the row as the single genotype panel did (2 units)
chrom_len  <- map_dbl(GENO_CHROM, ~ max(df_geno$end[df_geno$chrom == .x]))
geno_width <- 2 * chrom_len / sum(chrom_len)

## Assemble panel E
# l = 14 on the embryo panel leaves room for the "E" tag on its left
embryo_p <- embryo_p + theme(plot.margin = margin(t = 5, r = 2, b = 5, l = 14))
gravid_p <- gravid_p + theme(plot.margin = margin(t = 5, r = 2, b = 5, l = 2))

panel_e_raw <- wrap_plots(c(list(embryo_p, gravid_p), geno_plots), nrow = 1) +
  plot_layout(widths = c(1, 1, geno_width), guides = "collect") +
  # pathogen named above panel E; t = 12 drops the title to the level of the "E" tag,
  # l = 14 starts it at the left edge of the first panel
  plot_annotation(title = TITLE_RILS,
                  theme = theme(plot.title = element_text(size = 8, face = "plain",
                                                          margin = margin(t = 12, l = 14, b = 2)))) &
  theme(legend.position = "bottom", legend.box = "horizontal")

# wrap as one element so it gets a single tag ("E"), placed beside the
# top-left of the panels as in Figure 5
panel_e <- wrap_elements(full = panel_e_raw) +
  theme(
    plot.margin = margin(t = 2, r = 5, b = 5, l = 5),   # the title row provides the top space
    plot.tag    = element_text(size = 10, face = "plain")
  )

# ==============================================================================
# 3. Patchwork Assembly
# ==============================================================================
# One column per strain: A (G') sits on B (Delta SNP-index) for JU2610; C on D for ED3005.
# The interval / QTL legends are identical across panels, so they are drawn once under A-D.
layout_abcd <- "
  AC
  BD
"
panels_abcd <- wrap_plots(A = p3a, B = p3b, C = p3c, D = p3d, design = layout_abcd) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.box = "horizontal",
        legend.margin = margin(t = 0, b = 0))

final_figure_3 <- panels_abcd / panel_e +
  plot_layout(heights = c(FIG3_HEIGHT_ABCD, FIG3_HEIGHT_E)) +   # panel E compressed vertically
  plot_annotation(tag_levels = 'A') &
  theme(
    plot.tag = element_text(size = 10, face = "plain"),
    plot.tag.position = "topleft"
  )

# Export
#ggsave("Figure_3_Final.pdf",
#       plot = final_figure_3,
#       width = 180,
#       height = FIG3_HEIGHT_MM,
#       units = "mm",
#       device = cairo_pdf)
save_figure(final_figure_3, "Figure_3_Final.pdf", rows = 3)

# ==============================================================================
# 4. QTL Table Export
# ==============================================================================
# JU2610
ju2610_qtl <- getQTLTable(
  SNPset   = ju2610_data,
  method   = "Gprime",
  alpha    = 0.01,        # same q you used in plotQTLStats
  export   = TRUE,
  fileName = "JU2610_QTL_regions.csv"
)

# ED3005
ed3005_qtl <- getQTLTable(
  SNPset   = ed3005_data,
  method   = "Gprime",
  alpha    = 0.01,
  export   = TRUE,
  fileName = "ED3005_QTL_regions.csv"
)

# Named copies of the panel E data (used by the tables below)
JU2610_fitness     <- combined_long
JU2610_breakpoints <- df_geno
JU2610_summary     <- summary_df

# ==============================================================================
# 5. Stats tables for panel E (supplementary data)
# ==============================================================================
measures_3e <- c("Embryo", "Gravid")

# Model measure name for each measure column of this script.
MODEL_MEASURE <- c(Embryo = "normalised embryo number", Gravid = "% gravid")

# Full binomial mixed model output (odds ratio, simultaneous 95% CI, adjusted p) vs
# the control, read from the fit in binomial_model_panels.R that also supplies the
# asterisks on the figure, so the table and the plot cannot disagree.
binomial_table <- function(measure_name, suffix) {
  binomial_full(figure  = "Fig 3E",
                measure = MODEL_MEASURE[[measure_name]],
                suffix  = suffix,
                strains   = JU2610_fitness$name[JU2610_fitness$measure == measure_name]) %>%
    mutate(measure = measure_name, .before = 1)
}

desc_3e <- JU2610_fitness %>%
  group_by(measure, name) %>%
  summarise(n = n(), mean = mean(value), sd = sd(value),
            median = median(value), .groups = "drop") %>%
  mutate(name = as.character(name))

# Binomial mixed model vs the control only (the same fit as the stars in the figure)
vs_N2 <- map_dfr(measures_3e, ~ binomial_table(.x, DONOR_LABEL))

stats_3e <- desc_3e %>%
  left_join(vs_N2, by = c("measure", "name")) %>%
  mutate(name = factor(display_label(name),
                       levels = display_label(rev(line_order)))) %>%  # same order as the figure, top to bottom
  arrange(measure, name)

# Shapiro-Wilk that returns NA instead of erroring (n < 3, or all values identical)
safe_shapiro <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) < 3 || length(x) > 5000 || sd(x) == 0) return(c(W = NA_real_, p = NA_real_))
  t <- shapiro.test(x)
  c(W = unname(t$statistic), p = t$p.value)
}

normality_3e <- map_dfr(measures_3e, function(m) {
  d <- JU2610_fitness %>% filter(measure == m) %>% droplevels()
  
  per_line <- d %>%
    group_by(name) %>%
    summarise(n         = n(),
              shapiro_W = unname(safe_shapiro(value)["W"]),
              shapiro_p = unname(safe_shapiro(value)["p"]),
              .groups = "drop") %>%
    mutate(name = display_label(as.character(name)))
  
  res <- safe_shapiro(residuals(aov(value ~ name, data = d)))
  
  bind_rows(per_line,
            tibble(name = "All lines (ANOVA residuals)", n = nrow(d),
                   shapiro_W = unname(res["W"]), shapiro_p = unname(res["p"]))) %>%
    mutate(measure = m, .before = 1)
})

levene_3e <- map_dfr(measures_3e, function(m) {
  d <- JU2610_fitness %>% filter(measure == m) %>% droplevels()
  lev <- DescTools::LeveneTest(value ~ name, data = d)
  tibble(measure = m,
         F_value  = lev[1, "F value"],
         df1      = lev[1, "Df"],
         df2      = lev[2, "Df"],
         levene_p = lev[1, "Pr(>F)"])
})

# Relabel "Embryo"/"Gravid" -> "E: Average normalised embryo number"/"E: % gravid"
# and call the column "panel", matching fig3e_raw below.
# (Section 5 rebuilds these tables from scratch, so rerunning is safe.)
relabel_measure <- function(df) {
  df %>%
    mutate(measure = unname(panel_labels_3e[measure])) %>%
    rename(panel = measure)
}

stats_3e     <- relabel_measure(stats_3e)
normality_3e <- relabel_measure(normality_3e)
levene_3e    <- relabel_measure(levene_3e)

stats_3e
normality_3e
levene_3e

# ==============================================================================
# 6. Raw data for supplementary data (same layout as fig5de$raw / data_s22)
# ==============================================================================
fig3e_raw <- JU2610_fitness %>%
  arrange(factor(measure, levels = c("Embryo", "Gravid")),
          factor(name, levels = rev(line_order))) %>%   # same order as the figure, top to bottom
  transmute(panel  = unname(panel_labels_3e[measure]),
            strain = display_label(as.character(name)),  # JYIS8 shown as "N2", as on the figure
            value)

fig3e_raw

# ==============================================================================
# 7. Other panel E tables in the same format
# ==============================================================================
# Mean/SD per line, as plotted (short version of stats_3e, without CIs)
summary_3e <- JU2610_summary %>%
  arrange(factor(measure, levels = c("Embryo", "Gravid")),
          factor(name, levels = rev(line_order))) %>%
  transmute(panel  = unname(panel_labels_3e[measure]),
            strain = display_label(as.character(name)),
            n, mean, sd,
            signif_vs_N2 = case_when(strain == DONOR_LABEL ~ NA_character_,   # control
                                     stars_donor == ""     ~ "ns",
                                     TRUE                  ~ stars_donor))

# Genotype blocks (donor shown as "N2", as on the figure; plotting column dropped)
breakpoints_3e <- JU2610_breakpoints %>%
  mutate(sample = display_label(as.character(sample)),
         gt     = display_label(gt)) %>%
  dplyr::select(-index) %>%
  rename(strain = sample, genotype = gt)

summary_3e
breakpoints_3e

# ==============================================================================
# Tables for the supplementary workbooks
# ==============================================================================
#   Data:  fig3e_raw (3E phenotypes), breakpoints_3e (3E genotypes),
#          ju2610_qtl, ju2610_data, ed3005_qtl, ed3005_data (3A-D)
#   Stats: stats_3e, normality_3e, levene_3e (summary_3e optional)