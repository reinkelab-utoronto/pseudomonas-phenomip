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
ju2250_data <- read.csv("JU2250_uni_vs_m_results.csv")

# fileEncoding = "UTF-8-BOM": these CSVs start with a byte-order mark (harmless on a Mac, needed on Linux)
JU2250_embryo <- read.csv("JU2250_RILs_avg_embryos.csv", check.names = FALSE, fileEncoding = "UTF-8-BOM")
JU2250_gravid <- read.csv("JU2250_RILs_gravid.csv",      check.names = FALSE, fileEncoding = "UTF-8-BOM")
geno_raw      <- readr::read_tsv("JU2250_RILs_joint.filtered.tsv", show_col_types = FALSE)

# Panels D/E: wild isolates on MYb395
M395_embryo_file <- "m395_wild_isolates_embryos.csv"   # <-- EDIT path if needed
M395_gravid_file <- "m395_wild_isolates_gravid.csv"    # <-- EDIT path if needed

# ---- Settings for panel C ----
PARENT <- "JU2250"   # --B strain in vk hmm (gt = 2)
DONOR  <- "JYIS8"    # --A strain in vk hmm (gt = 1)
DONOR_LABEL <- "ERT54"   # how the donor is labelled on the plot

# Phenotype files may call the donor "N2" (same strain as JYIS8 in sequencing)
PHENO_ALIASES <- c(N2 = DONOR)

# Genotyped samples to leave out of the plot (raw names in the TSV)
GENO_EXCLUDE <- c("JU2250_CAENDR")

# Chromosomes shown (in this order) in the genotype panel
GENO_CHROM <- c("X")

# Pathogen and dose in the panel titles (same style as Figures 3 and 4)
TITLE_JU2250   <- bquote("JU2250, " * italic("P. canadensis") * " MYb395 (100%)")
TITLE_RILS     <- bquote("JU2250 RILs, " * italic("P. canadensis") * " MYb395")
TITLE_ISOLATES <- bquote("Wild isolates, " * italic("P. canadensis") * " MYb395")

# QTL regions (G', q < 0.01): shaded in A-B and marked on the panel C genotype tracks if any exist.
# With the 20x depth filter, no JU2250 region reaches q < 0.01, so nothing is drawn.
QTL_Q          <- 0.01
QTL_LABEL      <- "QTL region (G', q < 0.01)"
QTL_SHADE      <- "grey78"
QTL_MIN_LENGTH <- 1e6

# Share of the figure height given to the A-B, C and D-E rows (the total comes from figure_style.R)
FIG5_HEIGHTS   <- c(1.1, 1.4, 1.1)

# Highest G' on each chromosome shown in panel C, marked with an arrow. No JU2250 region
# reaches q < 0.01 at the 20x depth filter, so the peak is marked but no region is shaded.
MARK_GPRIME_PEAK <- TRUE
PEAK_LABEL       <- "Highest G' (not significant)"

# ==============================================================================
# 2. Build the Plots
# ==============================================================================

# --- Panels A/B: QTL plots ---
# Significant regions straight from QTLseqr; an empty table if nothing passes q < 0.01
qtl_regions <- function(SNPset, q = QTL_Q) {
  if (!any(SNPset$qvalue < q, na.rm = TRUE)) {
    return(tibble(CHROM = character(), start = numeric(), end = numeric(),
                  posMaxGprime = numeric(), length = numeric()))
  }
  suppressWarnings(getQTLTable(SNPset = SNPset, method = "Gprime", alpha = q, export = FALSE)) %>%
    ungroup() %>%
    transmute(CHROM = as.character(CHROM), start, end, posMaxGprime, length)
}
ju2250_regions <- qtl_regions(ju2250_data)

add_qtl_shading <- function(p, regions) {
  if (nrow(regions) == 0) return(p)
  band <- geom_rect(data = regions,
                    aes(xmin = start, xmax = end, ymin = -Inf, ymax = Inf, fill = QTL_LABEL),
                    inherit.aes = FALSE, alpha = 0.55)
  p$layers <- c(list(band), p$layers)
  p + scale_fill_manual(values = setNames(QTL_SHADE, QTL_LABEL), name = NULL)
}

# A and B side by side (one strain only, so no column-per-strain stacking is needed)
title_theme <- theme(plot.title = element_text(size = 8, face = "plain", hjust = 0))
# QTLseqr's plotQTLStats() puts the axis title on the scale itself, with
# scale_x_continuous(name = "Genomic Position (Mb)"). A scale's own name takes
# precedence over labs(), so labs(x = ...) has no effect on these panels. Rename the
# scale in place instead, which keeps QTLseqr's Mb breaks and formatting.
if (!exists("rename_x_axis")) rename_x_axis <- function(p, label = "Genomic position (Mb)") {
  for (s in p$scales$scales) if ("x" %in% s$aesthetics) s$name <- label
  p
}

p5a <- add_qtl_shading(plotQTLStats(SNPset = ju2250_data, var = "Gprime", plotThreshold = TRUE, q = QTL_Q),
                       ju2250_regions) + my_plot_theme + ggtitle(TITLE_JU2250) + title_theme
p5b <- add_qtl_shading(plotQTLStats(SNPset = ju2250_data, var = "deltaSNP", plotIntervals = TRUE),
                       ju2250_regions) + my_plot_theme + ggtitle(TITLE_JU2250) + title_theme
p5a <- rename_x_axis(p5a)
p5b <- rename_x_axis(p5b)

# --- Panel C: Embryo + Gravid + Genotype ---

## One naming scheme for both the genotype and phenotype files:
## "JU_NIL_A1_S20_L001.sorted.bam", "JU.RIL.A1", "JU RIL A1" -> "RIL A1";
## "JU2250_S30_L001.sorted.bam" -> "JU2250"; "jyIs8" / "JYIS8" -> "JYIS8"
clean_name <- function(x) {
  x <- sub("_S[0-9]+_L[0-9]+\\.sorted\\.bam$", "", x)   # old BAM-style names
  x <- gsub("NIL", "RIL", x)
  x <- trimws(gsub("[._-]+", " ", x))
  x <- sub("^\\S+ RIL ", "RIL ", x)                     # "JU RIL A1" -> "RIL A1"
  ifelse(toupper(x) == toupper(DONOR), DONOR, x)
}

## Genotype data
df_geno <- geno_raw %>%
  filter(chrom != "MtDNA", !sample %in% GENO_EXCLUDE) %>%
  mutate(gt = ifelse(gt == 1, DONOR, PARENT),
         sample = clean_name(sample))

## Row order (top to bottom): donor, parent, then RILs by letter then number (A1 ... B5)
rils   <- unique(df_geno$sample[grepl("^RIL ", df_geno$sample)])
ril_id <- sub("^RIL ", "", rils)
rils   <- rils[order(gsub("[0-9]", "", ril_id), as.numeric(gsub("[^0-9]", "", ril_id)))]

line_order <- rev(c(DONOR, PARENT, rils))   # reversed: first strain at the top

df_geno$sample <- factor(df_geno$sample, levels = line_order)
df_geno$index  <- as.numeric(df_geno$sample)

## Display-only relabel: "JYIS8" -> DONOR_LABEL
display_label <- function(x) ifelse(x == DONOR, DONOR_LABEL, x)

## Reshape embryo + gravid to long format (individual replicates)
to_long <- function(df, measure_name) {
  df %>%
    pivot_longer(cols = everything(), names_to = "name", values_to = "value") %>%
    filter(!is.na(value)) %>%
    mutate(measure = measure_name)
}

combined_long <- bind_rows(to_long(JU2250_embryo, "Embryo"),
                           to_long(JU2250_gravid, "Gravid")) %>%
  mutate(name = clean_name(name),
         # "N2" -> "JYIS8"
         name = ifelse(name %in% names(PHENO_ALIASES), unname(PHENO_ALIASES[name]), name),
         # bare RIL IDs in the phenotype files (e.g. "A1") -> "RIL A1"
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

stars_from_p <- function(p) {
  case_when(
    p < 0.001 ~ "***",
    p < 0.01  ~ "**",
    p < 0.05  ~ "*",
    TRUE ~ ""
  )
}

sig_donor <- bind_rows(
  binomial_result(combined_long, "Embryo", DONOR, "Fig 5C", "normalised embryo number"),
  binomial_result(combined_long, "Gravid", DONOR, "Fig 5C", "% gravid")
) %>% mutate(stars_donor = stars_from_p(p_adj)) %>% dplyr::select(measure, name, stars_donor)

summary_df <- summary_df %>%
  mutate(name = as.character(name)) %>%
  left_join(sig_donor, by = c("measure", "name")) %>%
  mutate(stars_donor = replace_na(stars_donor, ""),
         name = factor(name, levels = line_order))

## Position of the highest G' on each chromosome shown in panel C
gprime_peaks <- ju2250_data %>%
  filter(CHROM %in% GENO_CHROM) %>%
  group_by(CHROM) %>%
  slice_max(Gprime, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  transmute(CHROM = as.character(CHROM), pos = POS, Gprime)

## Extra space above the top row of panel C for the QTL bar or the peak arrow
QTL_ROW <- if (nrow(ju2250_regions %>% filter(CHROM %in% GENO_CHROM, length >= QTL_MIN_LENGTH)) > 0 ||
               MARK_GPRIME_PEAK) 0.45 else 0

## Phenotype panel (embryo or gravid); stars = significance vs N2
star_labels <- setNames(display_label(c(PARENT, DONOR)), c(PARENT, DONOR))   # genotype legend labels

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
## row C has the same top and bottom, so the x-axes stay attached and the
## "C" tag sits beside the panels.
geno_fill <- scale_fill_manual(
  values = setNames(c("#0080FF", "#FF8000"), c(PARENT, DONOR)),
  limits = c(PARENT, DONOR),
  labels = star_labels,
  name   = "Genotype"
)

## QTL regions on the chromosomes shown in panel C (none for JU2250 at 20x)
geno_regions <- ju2250_regions %>% filter(CHROM %in% GENO_CHROM, length >= QTL_MIN_LENGTH)

geno_chrom_plot <- function(ch, last = FALSE) {
  n_rows <- length(line_order)
  reg    <- geno_regions %>% filter(CHROM == ch)
  p <- ggplot(df_geno %>% filter(chrom == ch)) +
    geom_rect(aes(xmin = start, xmax = end, ymin = index, ymax = index + 1, fill = gt))
  if (MARK_GPRIME_PEAK) {                               # arrow at the highest G' on this chromosome
    pk <- gprime_peaks %>% filter(CHROM == ch)
    p <- p +
      geom_point(data = pk, aes(x = pos, y = n_rows + 1 + 0.20, shape = PEAK_LABEL),
                 size = 1.8, fill = "white", colour = "black", stroke = 0.4) +
      scale_shape_manual(values = setNames(25, PEAK_LABEL), name = NULL)
  }
  if (nrow(reg) > 0) {
    edges <- tibble(x = c(reg$start, reg$end))
    p <- p +
      geom_segment(data = edges, aes(x = x, xend = x, y = 1, yend = n_rows + 1),
                   colour = "white", linewidth = 0.7) +
      geom_segment(data = edges, aes(x = x, xend = x, y = 1, yend = n_rows + 1, linetype = QTL_LABEL),
                   colour = "black", linewidth = 0.35) +
      geom_rect(data = reg, aes(xmin = start, xmax = end, ymin = n_rows + 1 + 0.14, ymax = n_rows + 1 + 0.26),
                fill = "grey25") +
      geom_point(data = reg, aes(x = posMaxGprime, y = n_rows + 1 + 0.20, shape = "G' peak"),
                 size = 1.8, fill = "white", colour = "black", stroke = 0.4) +
      scale_linetype_manual(values = setNames("dashed", QTL_LABEL), name = NULL) +
      scale_shape_manual(values = c("G' peak" = 25), name = NULL)
  }
  p + geno_fill +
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

## Assemble panel C
# l = 14 on the embryo panel leaves room for the "C" tag on its left
embryo_p <- embryo_p + theme(plot.margin = margin(t = 5, r = 2, b = 5, l = 14))
gravid_p <- gravid_p + theme(plot.margin = margin(t = 5, r = 2, b = 5, l = 2))

panel_c_raw <- wrap_plots(c(list(embryo_p, gravid_p), geno_plots), nrow = 1) +
  plot_layout(widths = c(1, 1, geno_width), guides = "collect") +
  plot_annotation(title = TITLE_RILS,
                  theme = theme(plot.title = element_text(size = 8, face = "plain",
                                                          margin = margin(t = 12, l = 14, b = 2)))) &
  theme(legend.position = "bottom", legend.box = "horizontal")

# wrap as one element so it gets a single tag ("C"), placed beside the
# top-left of the panels
panel_c <- wrap_elements(full = panel_c_raw) +
  theme(
    plot.margin = margin(t = 2, r = 5, b = 5, l = 5),   # the title row provides the top space
    plot.tag    = element_text(size = 10, face = "plain")
  )

# --- Panels D/E: wild isolates on MYb395 (embryo, gravid) ---
# Same style as Figure 6: replicate points, mean +/- SD, binomial mixed model vs N2,
# brackets only for significant comparisons

# Read one CSV (one column per strain) into long format; N2 (the control)
# first on the x-axis, then the other strains in file order
read_isolates <- function(file) {
  wide <- readr::read_csv(file, show_col_types = FALSE)   # handles the BOM
  wide %>%
    pivot_longer(everything(), names_to = "strain", values_to = "value") %>%
    filter(!is.na(value)) %>%
    mutate(strain = factor(strain, levels = c("N2", setdiff(names(wide), "N2"))))
}

M395_embryo <- read_isolates(M395_embryo_file)
M395_gravid <- read_isolates(M395_gravid_file)

# Binomial mixed model of every strain vs N2 (fitted in binomial_model_panels.R).
# The plotted means are checked against the data the model used.
if (!exists("binomial_p")) source("binomial_model_panels.R")
binomial_vs_N2 <- function(d, figure, model_measure) {
  m <- d %>%
    filter(strain != "N2") %>%
    group_by(strain) %>%
    summarise(mean = mean(value), .groups = "drop") %>%
    mutate(strain = as.character(strain))
  tibble(strain = m$strain,
         p_adj  = binomial_p(figure, model_measure, m$strain, m$mean)) %>%
    mutate(label = stars_from_p(p_adj))
}

# Highest point or SD bar in one dataset
panel_top <- function(d) {
  summ <- d %>%
    group_by(strain) %>%
    summarise(mean = mean(value), sd = sd(value), .groups = "drop")
  max(c(d$value, summ$mean + replace_na(summ$sd, 0)))
}

isolate_panel <- function(d, y_label, figure, model_measure, title = NULL, y_breaks = waiver()) {
  sig <- binomial_vs_N2(d, figure, model_measure) %>% filter(p_adj < 0.05)   # brackets only where significant
  
  summ <- d %>%
    group_by(strain) %>%
    summarise(mean = mean(value), sd = sd(value), .groups = "drop")
  
  top  <- panel_top(d)
  step <- top * 0.10
  sig  <- sig %>%
    mutate(strain = factor(strain, levels = levels(d$strain))) %>%
    arrange(strain) %>%
    mutate(y = top + step * row_number())
  tip <- step * 0.2
  
  ggplot(d, aes(x = strain, y = value)) +
    geom_jitter(width = 0.15, height = 0, size = 0.8, alpha = 0.6, color = "gray50") +
    geom_errorbar(data = summ, inherit.aes = FALSE,
                  aes(x = strain, ymin = pmax(mean - sd, 0), ymax = mean + sd),
                  width = 0, color = "gray20", linewidth = 0.35) +
    geom_point(data = summ, inherit.aes = FALSE,
               aes(x = strain, y = mean), size = 1.5, color = "black") +
    geom_segment(data = sig, inherit.aes = FALSE,
                 aes(x = 1, xend = as.numeric(strain), y = y, yend = y), linewidth = 0.3) +
    geom_segment(data = sig, inherit.aes = FALSE,
                 aes(x = 1, xend = 1, y = y, yend = y - tip), linewidth = 0.3) +
    geom_segment(data = sig, inherit.aes = FALSE,
                 aes(x = as.numeric(strain), xend = as.numeric(strain),
                     y = y, yend = y - tip), linewidth = 0.3) +
    geom_text(data = sig, inherit.aes = FALSE,
              aes(x = (1 + as.numeric(strain)) / 2, y = y, label = label),
              vjust = 0.2, size = 2.3) +
    scale_y_continuous(limits = c(0, top + step * (nrow(sig) + 1.5)),
                       breaks = y_breaks,
                       expand = expansion(mult = c(0, 0))) +
    labs(title = title, x = NULL, y = y_label) +
    my_plot_theme +
    theme(plot.title = element_text(size = 8, face = "plain", hjust = 0),
          panel.grid.minor = element_blank(),
          panel.grid.major.x = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1))
}

p5d <- isolate_panel(M395_embryo, "Average normalised embryo number", "Fig 5D", "normalised embryo number",
                     title = TITLE_ISOLATES)
p5e <- isolate_panel(M395_gravid, "% gravid", "Fig 5E", "% gravid",
                     y_breaks = seq(0, 100, 25))   # ticks stop at 100

# ==============================================================================
# 3. Patchwork Assembly
# ==============================================================================
# A and B side by side; then the RILs (C); then D and E
layout_design <- "
  AB
  CC
  DE
"

final_figure_5 <- p5a + p5b + panel_c + p5d + p5e +
  plot_layout(design = layout_design, heights = FIG5_HEIGHTS) +
  plot_annotation(tag_levels = 'A') &
  theme(
    plot.tag = element_text(size = 10, face = "plain"),
    plot.tag.position = "topleft",
    legend.position = "bottom",
    legend.box = "horizontal"
  )

save_figure(final_figure_5, "Figure_5_Final.pdf", rows = 3)

# ==============================================================================
# 4. QTL Table Export
# ==============================================================================
# getQTLTable() fails when no window passes q < 0.01, so write an empty table in that case
if (nrow(ju2250_regions) > 0) {
  ju2250_qtl <- getQTLTable(SNPset = ju2250_data, method = "Gprime", alpha = 0.01,
                            export = TRUE, fileName = "ju2250_QTL_regions.csv")
} else {
  ju2250_qtl <- ju2250_regions
  write.csv(ju2250_qtl, "ju2250_QTL_regions.csv", row.names = FALSE)
  message("JU2250: no QTL at q < 0.01; ju2250_QTL_regions.csv written empty")
}

JU2250_fitness     <- combined_long
JU2250_breakpoints <- df_geno
JU2250_summary     <- summary_df

# ==============================================================================
# 5. Stats tables for supplementary data
# ==============================================================================

# ---- Panel C: descriptives, Dunnett vs N2, normality, Levene ----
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

panel_c_stats <- function(fitness, donor, donor_label, line_order,
                          measures = c("Embryo", "Gravid")) {
  
  relabel <- function(x) ifelse(x == donor, donor_label, x)
  
  # Binomial mixed model output for one measure, from the same fit that gives the
  # figure its asterisks (binomial_model_panels.R).
  binomial_table <- function(m, suffix) {
    binomial_full(figure  = "Fig 5C",
                  measure = if (m == "Embryo") "normalised embryo number" else "% gravid",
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

fig5c <- panel_c_stats(JU2250_fitness, donor = DONOR,
                       donor_label = DONOR_LABEL, line_order = line_order)
fig5c$stats
fig5c$normality
fig5c$levene

# ---- Panels D/E: wild isolates on MYb395 ----
isolate_stats <- function(d, panel) {
  desc <- d %>%
    group_by(strain) %>%
    summarise(n = n(), mean = mean(value), sd = sd(value),
              median = median(value), .groups = "drop") %>%
    mutate(strain = as.character(strain))
  
  # Binomial mixed model, from the same fit as the figure's asterisks.
  dun <- binomial_full(figure  = if (grepl("^D", panel)) "Fig 5D" else "Fig 5E",
                       measure = if (grepl("^D", panel)) "normalised embryo number" else "% gravid",
                       suffix  = "N2", strains = d$strain) %>%
    rename(strain = name)
  
  desc %>%
    left_join(dun, by = "strain") %>%
    mutate(panel = panel, .before = 1)
}

isolate_normality <- function(d, panel) {
  per_strain <- d %>%
    group_by(strain) %>%
    summarise(n         = n(),
              shapiro_W = unname(safe_shapiro(value)["W"]),
              shapiro_p = unname(safe_shapiro(value)["p"]),
              .groups = "drop") %>%
    mutate(strain = as.character(strain))
  res <- safe_shapiro(residuals(aov(value ~ strain, data = d)))
  bind_rows(per_strain,
            tibble(strain = "All strains (ANOVA residuals)", n = nrow(d),
                   shapiro_W = unname(res["W"]), shapiro_p = unname(res["p"]))) %>%
    mutate(panel = panel, .before = 1)
}

isolate_levene <- function(d, panel) {
  lev <- DescTools::LeveneTest(value ~ strain, data = d)
  tibble(panel = panel, F_value = lev[1, "F value"],
         df1 = lev[1, "Df"], df2 = lev[2, "Df"], levene_p = lev[1, "Pr(>F)"])
}

panels_5de <- list("D: MYb395, Average normalised embryo number" = M395_embryo,
                   "E: MYb395, % gravid" = M395_gravid)

fig5de <- list(
  raw       = bind_rows(imap(panels_5de, ~ .x %>% arrange(strain) %>%
                               mutate(strain = as.character(strain), panel = .y, .before = 1))),
  stats     = bind_rows(imap(panels_5de, isolate_stats)),
  normality = bind_rows(imap(panels_5de, isolate_normality)),
  levene    = bind_rows(imap(panels_5de, isolate_levene))
)
fig5de$raw
fig5de$stats
fig5de$normality
fig5de$levene