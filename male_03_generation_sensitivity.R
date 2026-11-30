# male_03_generation_sensitivity.R
# Do the fitness z-scores depend on the generation in which males became frequent?
# Males are rare at G5 and G7 and frequent at G9 (pool 3; MYb117 and MYb114 plates of
# pools 1 and 2), so the z-scores are recalculated without G9 and compared with the full
# analysis. All z-scores use the current pipeline: pool-median centring, then AUC and
# slope z-scores as in making_zscores.R (compute_scores() reproduces that script exactly
# when centring is off).
#
#   1. Full (G5, G7, G9) vs G9 excluded (G5, G7): per pool, condition and metric.
#      Pool 2 is the reference: apart from its MYb117/MYb114 plates it stays below 3% males,
#      so its change shows what removing a time point does when males are absent.
#   2. Leave-one-generation-out: is removing G9 different from removing G5 or G7?
#   3. Early (G5, G7) vs late (G9 alone): these share no sequencing data.
#   4. Per strain: do strains with a stronger outcrossing signature change more?
#   5. Strong responders, the five strains of Fig. 2B, and the two GWA peak markers.
# Note for pool 1: G5 was removed for PV, MYb395, MYb114 and MYb117 (low reads), so
# "G9 excluded" is G7 alone for those conditions.
# Run male_02_sequencing.R first (reads male_stats_marker_separation_strains.csv).
# Output (male_analysis/): male_fig6_generation_sensitivity (.pdf/.png);
#   male_zscores_by_generation_window.csv, male_stats_generation_sensitivity.csv,
#   male_stats_generation_sensitivity_summary.csv
source("male_00_common.R")

controls <- c("CB4856", "JU1400", "VC20019")
windows <- list(full = c(5, 7, 9), no_G9 = c(5, 7), no_G7 = c(5, 9), no_G5 = c(7, 9),
                G5_only = 5, G9_only = 9)
z_window <- function(d) {
  out <- lapply(names(windows), function(w)
    strain_average(compute_scores(d, windows[[w]])) %>% mutate(window = w))
  bind_rows(out) %>% pivot_wider(names_from = window, values_from = z, names_prefix = "z_")
}
z <- z_window(lfc) %>% filter(condition != "MO") %>%
  mutate(pool_lab = paste("Pool", str_extract(pool, "\\d")),
         condition = factor(condition, levels = c("PA", "PV", "M395", "M114", "M117")),
         metric_lab = c(auc = "AUC z-score", slope = "Slope z-score")[metric])
z_uncentred <- z_window(lfc_raw) %>% filter(condition != "MO")
save_table(z, "male_zscores_by_generation_window")

rho <- function(x, y) cor(x, y, method = "spearman", use = "complete.obs")
compare <- function(zz, centred) {
  zz %>% group_by(metric, condition, pool) %>%
    summarise(n_strains = n(),
              rho_full_vs_noG9 = rho(z_full, z_no_G9), r_full_vs_noG9 = cor(z_full, z_no_G9),
              rho_full_vs_noG7 = rho(z_full, z_no_G7),
              rho_full_vs_noG5 = rho(z_full, z_no_G5),
              rho_early_vs_G9only = rho(z_no_G9, z_G9_only),
              rho_full_vs_G5only = if (sum(!is.na(z_G5_only)) > 3) rho(z_full, z_G5_only) else NA_real_,
              rho_G5only_vs_G9only = if (sum(!is.na(z_G5_only)) > 3) rho(z_G5_only, z_G9_only) else NA_real_,
              .groups = "drop") %>%
    mutate(pool_median_centred = centred)
}
g9_males <- males %>% filter(generation == 9) %>% group_by(pool, condition) %>%
  summarise(mean_pct_male_G9 = mean(pct_male), .groups = "drop")
g9_males_mo <- g9_males %>% filter(condition == "MO") %>%
  dplyr::select(pool, mean_pct_male_G9_uninfected = mean_pct_male_G9)
by_cond <- bind_rows(compare(z, TRUE), compare(z_uncentred, FALSE)) %>%
  mutate(condition = as.character(condition)) %>%
  left_join(g9_males, by = c("pool", "condition")) %>% left_join(g9_males_mo, by = "pool")
save_table(by_cond, "male_stats_generation_sensitivity")

by_pool <- z %>% group_by(metric_lab, pool_lab) %>%
  summarise(G9 = rho(z_full, z_no_G9), G7 = rho(z_full, z_no_G7), G5 = rho(z_full, z_no_G5),
            early_vs_late = rho(z_no_G9, z_G9_only), .groups = "drop")
print(as.data.frame(by_pool), digits = 3)

# ------------------------------------------------------------------------------
# 4. Per strain: rank change when G9 is removed vs outcrossing signature
# ------------------------------------------------------------------------------
sep_strain <- read.csv(file.path(out_dir, "male_stats_marker_separation_strains.csv"))
rank_shift <- z %>% group_by(metric, condition, pool) %>%
  mutate(shift = abs(rank(z_full) - rank(z_no_G9)) / n()) %>%      # fraction of the pool
  group_by(pool, pool_lab, strain) %>%
  summarise(mean_rank_shift = 100 * mean(shift), .groups = "drop") %>%
  inner_join(sep_strain[, c("pool", "strain", "median_excess_G9")], by = c("pool", "strain"))
rank_cor <- rank_shift %>% group_by(pool_lab) %>%
  summarise(n = n(), rho = rho(mean_rank_shift, median_excess_G9),
            p = cor.test(mean_rank_shift, median_excess_G9, method = "spearman", exact = FALSE)$p.value)
print(as.data.frame(rank_cor))

# ------------------------------------------------------------------------------
# 5. Strong responders, Fig. 2B strains, GWA peak markers
# ------------------------------------------------------------------------------
# Strong responders as in main_figure2.R: |mean z| > 5 in >= 2 of 5 conditions, for both metrics
strong_set <- function(col) {
  z %>% filter(!strain %in% controls) %>% group_by(strain, metric) %>%
    summarise(pass = sum(abs(.data[[col]]) > 5) >= 2, .groups = "drop") %>%
    group_by(strain) %>% summarise(pass = all(pass)) %>% filter(pass) %>% pull(strain)
}
strong <- lapply(c(full = "z_full", no_G9 = "z_no_G9", no_G7 = "z_no_G7", no_G5 = "z_no_G5"), strong_set)
pool_of <- z %>% filter(!strain %in% controls) %>% distinct(strain, pool_lab)
strong_by_pool <- pool_of %>%
  mutate(in_full = strain %in% strong$full, in_no_G9 = strain %in% strong$no_G9) %>%
  group_by(pool_lab) %>%
  summarise(n_full = sum(in_full), n_no_G9 = sum(in_no_G9), n_both = sum(in_full & in_no_G9))
big <- z %>% filter(abs(z_full) > 5)

fig2b <- z %>% group_by(metric, condition) %>%
  mutate(rank_full = rank(z_full), rank_no_G9 = rank(z_no_G9), n_strains = n()) %>% ungroup() %>%
  filter((strain %in% c("JU2610", "ED3005") & condition == "M114") |
         (strain %in% c("JU2522", "WN2050") & condition == "PA") |
         (strain == "JU2250" & condition == "M395")) %>%
  transmute(item = paste(strain, condition, metric, "(pool", str_extract(pool, "\\d"), ")"),
            value = sprintf("z %.1f -> %.1f; rank %g -> %g of %d", z_full, z_no_G9,
                            rank_full, rank_no_G9, n_strains))

# GWA peak markers: simple marker regression on the NemaScan phenotype (mean z per strain,
# divergent strains and VC20019 excluded). Not the mixed model; a check that the association
# does not rest on G9.
# Off by default: these are the old (pre-centring, CaeNDR) peak markers, and the GWA is being
# rerun with permutations. Set run_gwa_check <- TRUE (with the genotype matrices in gwas/) to run it.
if (!exists("run_gwa_check")) run_gwa_check <- FALSE
gwa_rows <- data.frame(item = character(), value = character())
if (run_gwa_check && all(file.exists(c("gwas/M114_genotype_matrix.tsv", "gwas/M395_genotype_matrix.tsv")))) {
  divergent_strains <- c("CB4856", "ECA347", "ECA592", "ECA594", "ECA703", "ECA705", "ECA722",
                         "ECA733", "ECA738", "ECA742", "ECA743", "ECA744", "ECA807", "ECA923",
                         "ECA928", "ECA930", "JU3225", "XZ2019")
  caendr <- read.csv("20231213_c_elegans_strain_data.csv")
  iso_ref <- caendr %>% filter(as.logical(isotype_ref_strain)) %>%
    dplyr::select(isotype, reference_strain = strain)
  gwa_pheno <- function(gens) {
    compute_scores(lfc, gens) %>% group_by(strain, metric, condition) %>%
      summarise(z = mean(z_score), .groups = "drop") %>%
      filter(!strain %in% divergent_strains, strain != "VC20019") %>%
      left_join(iso_ref, by = c("strain" = "isotype")) %>%
      mutate(strain = if_else(!strain %in% caendr$strain & !is.na(reference_strain),
                              reference_strain, strain))
  }
  peaks <- list(list(file = "gwas/M114_genotype_matrix.tsv", chr = "X", pos = 11614899, cond = "M114", metric = "auc"),
                list(file = "gwas/M395_genotype_matrix.tsv", chr = "I", pos = 4739487, cond = "M395", metric = "slope"))
  gwa <- bind_rows(lapply(peaks, function(pk) {
    g <- fread(pk$file)[CHROM == pk$chr & POS == pk$pos]
    gt <- data.frame(strain = names(g)[-(1:4)], genotype = as.numeric(unlist(g[, -(1:4)])))
    bind_rows(lapply(list(full = c(5, 7, 9), no_G9 = c(5, 7)), function(w) {
      ph <- gwa_pheno(w) %>% filter(condition == pk$cond, metric == pk$metric) %>% inner_join(gt, by = "strain")
      f <- summary(lm(z ~ genotype, ph))
      data.frame(n = nrow(ph), p = f$coefficients[2, 4], r2 = f$r.squared)
    }), .id = "window") %>%
      mutate(marker = sprintf("%s:%d (%s %s)", pk$chr, pk$pos, pk$cond, pk$metric))
  }))
  gwa_rows <- gwa %>% group_by(marker) %>%
    summarise(value = sprintf("p %.1e -> %.1e; R2 %.2f -> %.2f; n = %d", p[window == "full"],
                              p[window == "no_G9"], r2[window == "full"], r2[window == "no_G9"], n[1])) %>%
    transmute(item = paste("GWA peak marker", marker), value)
}

summary_tab <- bind_rows(
  data.frame(item = paste("Spearman full vs G9 excluded,", by_pool$metric_lab, by_pool$pool_lab),
             value = sprintf("%.2f", by_pool$G9)),
  data.frame(item = paste("Spearman early (G5, G7) vs G9 alone,", by_pool$metric_lab, by_pool$pool_lab),
             value = sprintf("%.2f", by_pool$early_vs_late)),
  data.frame(item = "Strain x condition z-scores with |z| > 5 (full): n; same sign without G9; still |z| > 3",
             value = sprintf("%d; %.0f%%; %.0f%%", nrow(big), 100 * mean(sign(big$z_full) == sign(big$z_no_G9)),
                             100 * mean(abs(big$z_no_G9) > 3 & sign(big$z_full) == sign(big$z_no_G9)))),
  data.frame(item = "Strong responders: full / G9 excluded / in both",
             value = sprintf("%d / %d / %d", length(strong$full), length(strong$no_G9),
                             length(intersect(strong$full, strong$no_G9)))),
  data.frame(item = paste("Strong responders: full / G9 excluded / in both,", strong_by_pool$pool_lab),
             value = sprintf("%d / %d / %d", strong_by_pool$n_full, strong_by_pool$n_no_G9, strong_by_pool$n_both)),
  data.frame(item = "Strong responders: full / G7 excluded / in both",
             value = sprintf("%d / %d / %d", length(strong$full), length(strong$no_G7),
                             length(intersect(strong$full, strong$no_G7)))),
  data.frame(item = "Strong responders: full / G5 excluded / in both",
             value = sprintf("%d / %d / %d", length(strong$full), length(strong$no_G5),
                             length(intersect(strong$full, strong$no_G5)))),
  data.frame(item = paste("Rank change vs marker separation at G9, Spearman,", rank_cor$pool_lab),
             value = sprintf("%.2f (p = %.2f, n = %d)", rank_cor$rho, rank_cor$p, rank_cor$n)),
  fig2b, gwa_rows)
save_table(summary_tab, "male_stats_generation_sensitivity_summary")
print(summary_tab, right = FALSE)

# ------------------------------------------------------------------------------
# Figure 6
# ------------------------------------------------------------------------------
zt <- scales::pseudo_log_trans(sigma = 3, base = 10)
z_breaks <- c(-100, -30, -10, -3, 0, 3, 10, 30, 100)
facet_rho <- z %>% group_by(metric_lab, condition) %>%
  summarise(lab = sprintf("rho = %.2f", rho(z_full, z_no_G9)), .groups = "drop")
p6A <- ggplot(z, aes(z_full, z_no_G9)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.3, colour = "grey40") +
  geom_point(aes(colour = pool_lab), size = 0.6, alpha = 0.75) +
  geom_text(data = facet_rho, aes(x = -Inf, y = Inf, label = lab), hjust = -0.1, vjust = 1.5, size = 2.1) +
  scale_colour_manual(values = pool_cols, name = NULL) +
  scale_x_continuous(trans = zt, breaks = z_breaks) + scale_y_continuous(trans = zt, breaks = z_breaks) +
  facet_grid(metric_lab ~ condition) +
  labs(x = "z-score, all generations (G5, G7, G9)", y = "z-score, G9 excluded (G5, G7)",
       title = "A  Strain z-scores with and without generation 9") +
  theme_male() + theme(legend.position = "top", legend.justification = "right",
                       legend.margin = margin(0, 0, -6, 0), axis.text = element_text(size = 5))

dodge <- position_dodge(width = 0.5)
pB_dat <- by_cond %>% filter(pool_median_centred) %>%
  mutate(pool_lab = paste("Pool", str_extract(pool, "\\d")),
         condition = factor(condition, levels = c("PA", "PV", "M395", "M114", "M117")),
         metric_lab = c(auc = "AUC z-score", slope = "Slope z-score")[metric])
p6B <- ggplot(pB_dat, aes(condition, rho_full_vs_noG9, colour = pool_lab)) +
  geom_point(size = 1.3, position = dodge) +
  scale_colour_manual(values = pool_cols, guide = "none") +
  facet_grid(. ~ metric_lab) + coord_cartesian(ylim = c(0.5, 1)) +
  labs(x = NULL, y = "Spearman rho,\nfull vs G9 excluded", title = "B  By pool and condition") +
  theme_male()

loo <- by_pool %>% dplyr::select(-early_vs_late) %>%
  pivot_longer(c(G5, G7, G9), names_to = "dropped", values_to = "rho")
p6C <- ggplot(loo, aes(dropped, rho, colour = pool_lab, group = pool_lab)) +
  geom_line(linewidth = 0.3, position = dodge) + geom_point(size = 1.3, position = dodge) +
  scale_colour_manual(values = pool_cols, guide = "none") +
  facet_grid(. ~ metric_lab) + coord_cartesian(ylim = c(0.5, 1)) +
  labs(x = "Generation left out", y = "Spearman rho vs full", title = "C  Leave one generation out") +
  theme_male()

p6D <- ggplot(pB_dat, aes(condition, rho_early_vs_G9only, colour = pool_lab)) +
  geom_point(size = 1.3, position = dodge) +
  scale_colour_manual(values = pool_cols, guide = "none") +
  facet_grid(. ~ metric_lab) + coord_cartesian(ylim = c(0.5, 1)) +
  labs(x = NULL, y = "Spearman rho,\nG5 + G7 vs G9 alone", title = "D  Early vs late (independent data)") +
  theme_male()

p6E <- ggplot(rank_shift, aes(median_excess_G9, mean_rank_shift, colour = pool_lab)) +
  geom_point(size = 1, alpha = 0.85) +
  scale_colour_manual(values = pool_cols, guide = "none") +
  labs(x = "Marker separation of the strain at G9 (log2)",
       y = "Mean rank change without G9\n(% of pool)",
       title = "E  Outcrossed strains do not shift more") +
  theme_male()

fig6 <- p6A / (p6B + p6C + plot_layout(widths = c(1.4, 1))) / (p6D + p6E + plot_layout(widths = c(1.4, 1))) +
  plot_layout(heights = c(1.7, 1, 1))
save_fig(fig6, "male_fig6_generation_sensitivity", width = 180, height = 215)
