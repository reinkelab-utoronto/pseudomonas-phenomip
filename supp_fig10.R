# ==============================================================================
# supp_fig10.R  -  Supp. Fig. S10 (previously S18): GWA mapping
#
# One row per QTL that passes the experiment-wide permutation test:
#   left  = Manhattan plot, with the permutation threshold and the QTL interval
#   right = standardised difference by genotype at the peak marker
#
# Which traits are plotted is read from results/scan_summary.tsv (reported_as_QTL),
# so the figure follows the analysis rather than a hard-coded list.
#
# Inputs, all written by the GWA pipeline (bacteria_gwas_mapping_code) and copied
# into GWAS_DIR of this project:
#   results/scan_summary.tsv      one row per scan: peak, thresholds, permutation p
#   results/qtl_calls.tsv         QTL intervals
#   results/chrom_numbering.txt   chromosome name <-> number used in the .gwa files
#   gcta_out/<trait>_<model>.gwa  per-marker results
#   traits/<trait>.tsv            the mapped trait values (strain, strain, value)
#   M114_genotype_matrix.tsv      CaeNDR genotype matrix (same for every trait)
#
# Writes supp_fig10.pdf and the objects used by supp_data.R
# (gwas_scans_s10, gwas_qtl_s10, gwa_markers_s10, pxg_s10, pxg_summary_s10).
# ==============================================================================
library(ggplot2); library(dplyr); library(tidyr); library(patchwork)
library(ggbeeswarm); library(ggrepel)

# ---- settings ----------------------------------------------------------------
GWAS_DIR <- "gwas/gwas_perm"        # the GWA pipeline's folder (output and the code that made it)
GENOTYPE_MATRIX <- "M114_genotype_matrix.tsv"   # genotypes are the same for every trait;
                                                # looked for in GWAS_DIR, then one level up

chr_levels <- c("I", "II", "III", "IV", "V", "X")        # MtDNA is not plotted
n_label_each_end <- 5                                     # strains named in the genotype panels
metric_label <- c(auc = "Standardised AUC difference", slope = "Standardised slope difference")

# Full pathogen names, in the same order as Figure 2
trait_titles <- c(
  PA_avg_auc_zscore     = "italic('P. aeruginosa')~'PA14'",
  PV_avg_auc_zscore     = "italic('P. vranovensis')~'BIGb446'",
  M395_avg_auc_zscore   = "italic('P. canadensis')~'MYb395'",
  M114_avg_auc_zscore   = "italic('P. poae')~'MYb114'",
  M117_avg_auc_zscore   = "italic('P. poae')~'MYb117'",
  PA_avg_slope_zscore   = "italic('P. aeruginosa')~'PA14'",
  PV_avg_slope_zscore   = "italic('P. vranovensis')~'BIGb446'",
  M395_avg_slope_zscore = "italic('P. canadensis')~'MYb395'",
  M114_avg_slope_zscore = "italic('P. poae')~'MYb114'",
  M117_avg_slope_zscore = "italic('P. poae')~'MYb117'"
)
trait_order <- names(trait_titles)

QTL_SHADE   <- "grey85"
QTL_LABEL   <- "QTL interval"
THR_LABEL   <- "Experiment-wide permutation threshold (p = 0.05)"
POINT_COLS  <- c("#3B4992", "#8491B4")     # alternating chromosomes
PEAK_COL    <- "#EE0000"

s10_path <- function(...) {
  p <- file.path(GWAS_DIR, ...)
  if (file.exists(p)) return(p)
  up <- file.path(dirname(GWAS_DIR), ...)        # e.g. the genotype matrix kept beside the folder
  if (file.exists(up)) return(up)
  stop("Cannot find ", p, ". Copy the GWA pipeline output into ", GWAS_DIR, "/")
}

# ---- what the mapping found ----------------------------------------------------
scans <- read.delim(s10_path("results", "scan_summary.tsv"), stringsAsFactors = FALSE)
qtl_all <- read.delim(s10_path("results", "qtl_calls.tsv"), stringsAsFactors = FALSE) %>%
  filter(threshold == "permutation_experiment_wide")
chrom_map <- read.delim(s10_path("results", "chrom_numbering.txt"), stringsAsFactors = FALSE)

reported <- scans %>%
  filter(reported_as_QTL %in% c(TRUE, "True", "TRUE")) %>%
  mutate(order = match(trait, trait_order)) %>%
  arrange(order)
if (nrow(reported) == 0) stop("No scan is marked reported_as_QTL in scan_summary.tsv")
message(sprintf("S10: %d QTL to plot (%s)", nrow(reported), paste(reported$label, collapse = ", ")))

# ---- Manhattan -----------------------------------------------------------------
# .gwa headers differ between the two models:
#   loco:   Chr SNP bp A1 A2 Freq b  se p        inbred: CHR SNP POS A1 A2 N AF1 BETA SE P
read_gwa <- function(trait, model) {
  g <- read.delim(s10_path("gcta_out", paste0(trait, "_", model, ".gwa")), stringsAsFactors = FALSE)
  names(g)[match(c("Chr", "bp", "p"), names(g), nomatch = 0)] <- c("CHR", "POS", "P")[c("Chr", "bp", "p") %in% names(g)]
  names(g)[names(g) %in% c("CHROM")] <- "CHR"
  g %>%
    transmute(CHR, POS, P) %>%
    # the .gwa files number the chromosomes; put the names back
    mutate(CHR = if (is.numeric(CHR)) chrom_map$chromosome[match(CHR, chrom_map$chrom_number)] else as.character(CHR)) %>%
    filter(CHR %in% chr_levels, !is.na(P)) %>%
    mutate(CHR = factor(CHR, levels = chr_levels), logP = -log10(P)) %>%
    arrange(CHR, POS)
}

# SNP heritability: GCTA reports one value per trait, from the fastGWA-REML step of the
# inbred model (--mlma-loco refits the variance components once per chromosome left out,
# so it has no single estimate). Taken from the inbred row for the same trait.
trait_h2 <- function(trait) {
  h <- scans$fastGWA_h2[scans$trait == trait & scans$model == "inbred"]
  if (length(h) == 1 && !is.na(h)) h else NA_real_
}

manhattan_panel <- function(row) {
  gwa <- read_gwa(row$trait, row$model)
  thr <- row$perm_experiment_wide_5pct_threshold          # experiment-wide, from the permutations
  reg <- qtl_all %>% filter(trait == row$trait, method == row$model, CHROM %in% chr_levels)

  offsets <- gwa %>% group_by(CHR) %>% summarise(chr_len = max(POS), .groups = "drop") %>%
    mutate(offset = lag(cumsum(as.numeric(chr_len)), default = 0))
  gwa <- left_join(gwa, offsets, by = "CHR") %>% mutate(BPcum = POS + offset)
  axis_df <- gwa %>% group_by(CHR) %>% summarise(centre = (max(BPcum) + min(BPcum)) / 2, .groups = "drop")

  h2 <- trait_h2(row$trait)
  reg <- reg %>%
    mutate(CHR = factor(CHROM, levels = chr_levels)) %>%
    left_join(offsets, by = "CHR") %>%
    mutate(xmin = startPOS + offset, xmax = endPOS + offset, xpeak = peakPOS + offset,
           width_mb = (endPOS - startPOS) / 1e6,
           # plotmath: interval size and h2 on the first line, the permutation p-value below
           p_expr = ifelse(row$perm_experiment_wide_p < 1e-3, "italic(p)[perm] < 0.001",
                           sprintf("italic(p)[perm] == %.3f", row$perm_experiment_wide_p)),
           first_line = ifelse(is.na(h2), sprintf("'%.2f Mb'", width_mb),
                               sprintf("'%.2f Mb,'~italic(h)^2 == %.2f", width_mb, h2)),
           annotation = sprintf("atop(%s, %s)", first_line, p_expr),
           # a peak near either end of the axis would push the label off the panel,
           # so the text is aligned away from the nearer edge
           hjust = dplyr::case_when(xpeak > 0.75 * max(gwa$BPcum) ~ 1,
                                    xpeak < 0.25 * max(gwa$BPcum) ~ 0,
                                    TRUE ~ 0.5))

  ggplot(gwa, aes(x = BPcum, y = logP)) +
    geom_rect(data = reg, inherit.aes = FALSE,
              aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = QTL_LABEL)) +
    scale_fill_manual(values = setNames(QTL_SHADE, QTL_LABEL), name = NULL) +
    geom_point(aes(colour = CHR), size = 0.55, alpha = 0.75) +
    scale_colour_manual(values = rep(POINT_COLS, length.out = length(chr_levels)), guide = "none") +
    geom_hline(aes(yintercept = thr, linetype = THR_LABEL), colour = "red", linewidth = 0.4) +
    scale_linetype_manual(values = setNames("dashed", THR_LABEL), name = NULL) +
    geom_point(data = filter(gwa, logP >= thr), colour = PEAK_COL, size = 1.1) +
    geom_text(data = reg, inherit.aes = FALSE, parse = TRUE,
              aes(x = xpeak, y = row$peak_log10p, label = annotation, hjust = hjust),
              vjust = -0.15, size = FIG_SMALL_SIZE / .pt, lineheight = 0.95) +
    scale_x_continuous(breaks = axis_df$centre, labels = axis_df$CHR, expand = expansion(mult = 0.01)) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.38))) +   # room for the label above the peak
    labs(x = "Chromosome", y = expression(-log[10](italic(p))),
         title = parse(text = trait_titles[row$trait])) +
    theme_paper() +
    theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank()) +
    guides(fill = guide_legend(order = 1, override.aes = list(alpha = 1)),
           linetype = guide_legend(order = 2, override.aes = list(colour = "red")))
}

# ---- phenotype by genotype at the peak marker -----------------------------------
geno_matrix <- read.delim(s10_path(GENOTYPE_MATRIX), stringsAsFactors = FALSE, check.names = FALSE)

pxg_panel <- function(row) {
  chrom <- sub(":.*", "", row$peak_marker)
  pos   <- as.numeric(sub(".*:", "", row$peak_marker))

  g <- geno_matrix %>% filter(CHROM == chrom, POS == pos)
  if (nrow(g) != 1) stop("Peak marker ", row$peak_marker, " not found in ", GENOTYPE_MATRIX)
  ref_base <- g$REF[1]; alt_base <- g$ALT[1]

  geno <- g %>% dplyr::select(-CHROM, -POS, -REF, -ALT) %>%
    pivot_longer(everything(), names_to = "strain", values_to = "geno_call") %>%
    mutate(allele = case_when(geno_call == -1 ~ "REF", geno_call == 1 ~ "ALT", TRUE ~ NA_character_))

  pheno <- read.delim(s10_path("traits", paste0(row$trait, ".tsv")), header = FALSE,
                      stringsAsFactors = FALSE)[, c(1, 3)]
  names(pheno) <- c("strain", "phenotype")

  pxg <- inner_join(pheno, geno, by = "strain") %>% filter(!is.na(allele)) %>%
    mutate(allele = factor(allele, levels = c("REF", "ALT")))

  top    <- pxg %>% slice_max(phenotype, n = n_label_each_end) %>% pull(strain)
  bottom <- pxg %>% slice_min(phenotype, n = n_label_each_end) %>% pull(strain)
  pxg <- pxg %>%
    mutate(strain_category = case_when(strain %in% top ~ "Most positive",
                                       strain %in% bottom ~ "Most negative", TRUE ~ "Other"),
           label = ifelse(strain %in% c(top, bottom), strain, ""))

  bee <- position_beeswarm(cex = 1.8)
  allele_labels <- c(REF = paste0("REF (", ref_base, ")"), ALT = paste0("ALT (", alt_base, ")"))
  metric <- metric_label[[if (grepl("_auc_", row$trait)) "auc" else "slope"]]

  p <- ggplot(pxg, aes(x = allele, y = phenotype)) +
    geom_violin(aes(fill = allele), alpha = 0.5, scale = "count", linewidth = 0.3) +
    stat_summary(fun = median, geom = "crossbar", width = 0.45, linewidth = 0.25, colour = "grey20") +
    scale_fill_manual(values = c(REF = "#A79F92", ALT = "mediumpurple4"), guide = "none") +
    geom_point(aes(colour = strain_category, size = strain_category), position = bee, shape = 16, alpha = 0.8) +
    scale_colour_manual(values = c("Most positive" = "blue", "Most negative" = "red", "Other" = "grey40"),
                        name = NULL) +
    scale_size_manual(values = c("Most positive" = 1.4, "Most negative" = 1.4, "Other" = 0.8), guide = "none") +
    geom_text_repel(aes(label = label), position = bee, size = FIG_SMALL_SIZE / .pt,
                    max.overlaps = 100, segment.size = 0.25, min.segment.length = 0) +
    scale_x_discrete(labels = allele_labels, expand = expansion(add = 0.75)) +   # room for the strain labels
    labs(x = NULL, y = metric,
         title = paste0("Genotype at ", chrom, ":", format(pos, big.mark = ","))) +
    theme_paper() +
    theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          plot.title = element_text(size = FIG_BASE_SIZE, face = "plain", hjust = 0.5))

  list(plot = p, pxg = pxg %>% mutate(trait = row$trait, peak_marker = row$peak_marker,
                                      ref_base = ref_base, alt_base = alt_base,
                                      phenotype_measure = metric,
                                      labelled_in_figure = label != "") %>%
         dplyr::select(trait, peak_marker, ref_base, alt_base, strain, geno_call, allele,
                       phenotype_measure, phenotype, strain_category, labelled_in_figure))
}

# ---- build and assemble ----------------------------------------------------------
rows <- lapply(seq_len(nrow(reported)), function(i) {
  r <- reported[i, ]
  pg <- pxg_panel(r)
  list(man = manhattan_panel(r), pxg = pg$plot, pxg_data = pg$pxg)
})

supp_fig10 <- wrap_plots(unlist(lapply(rows, function(x) list(x$man, x$pxg)), recursive = FALSE),
                         ncol = 2, widths = c(1.6, 1), guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = FIG_TAG_SIZE, face = "plain"),
        plot.tag.position = "topleft", legend.position = "bottom")

save_figure(supp_fig10, "supp_fig10.pdf", rows = nrow(reported))

# ---- objects for supp_data.R -----------------------------------------------------
# every scan, with its thresholds and permutation p-values
gwas_scans_s10 <- scans %>%
  mutate(pathogen = sub("_.*", "", trait),
         metric = ifelse(grepl("_auc_", trait), "AUC", "slope")) %>%
  dplyr::select(trait, pathogen, metric, model, test_actually_run,
                h2 = fastGWA_h2, h2_pval = fastGWA_h2_pval, lambda_GC,
                peak_marker, peak_maf, peak_log10p,
                single_scan_threshold = passes_single_scan_threshold,
                perm_per_scan_p, perm_experiment_wide_p,
                perm_experiment_wide_threshold = perm_experiment_wide_5pct_threshold,
                reported_as_QTL)

# QTL intervals at the experiment-wide permutation threshold (the reported calls)
gwas_qtl_s10 <- qtl_all %>%
  dplyr::select(trait, method, CHROM, startPOS, peakPOS, endPOS, marker, log10p, threshold_value) %>%
  mutate(interval_mb = (endPOS - startPOS) / 1e6)

# per-marker results for the plotted scans
gwa_markers_s10 <- bind_rows(lapply(seq_len(nrow(reported)), function(i) {
  read_gwa(reported$trait[i], reported$model[i]) %>%
    mutate(trait = reported$trait[i], model = reported$model[i], CHR = as.character(CHR), .before = 1)
}))

# phenotype by genotype at each peak marker
pxg_s10 <- bind_rows(lapply(rows, function(x) x$pxg_data))

pxg_summary_s10 <- pxg_s10 %>%
  group_by(trait, peak_marker, allele) %>%
  summarise(genotype_base = unique(ifelse(allele == "REF", ref_base, alt_base)),
            n_strains = n(), mean = mean(phenotype), sd = sd(phenotype),
            median = median(phenotype), min = min(phenotype), max = max(phenotype),
            .groups = "drop")
