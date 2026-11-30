# male_02_sequencing.R
# Two sequencing-based readouts of males and outcrossing, from the MIP counts.
#
# 1. X-chromosome dosage (population level, per plate).
#    Males are XO, so a plate with a fraction m of males carries (2 - m)/2 of the X-chromosome
#    DNA of an all-hermaphrodite plate. For each sample, the read depth of every probe
#    (wt + snv unique barcodes) is divided by its depth in that pool's G4 start sample.
#    Library-to-library differences in capture efficiency are removed by regressing this
#    log2 ratio on probe GC content and gap size (fitted on autosomal probes, per sample).
#    The median residual of the X-linked probes (about 26 per pool) minus that of the
#    autosomal probes is the X shift, and m = 2 * (1 - 2^shift). The same statistic for each
#    autosome (against the other autosomes) is the negative control and gives the noise.
#
# 2. Marker separation (per strain, per plate): the outcrossing signature.
#    Each strain is tracked by 3-4 probes on different chromosomes. Under selfing they keep a
#    fixed ratio; after outcrossing and segregation they drift apart. Separation is the SD,
#    across a strain's probes, of the probe-level log2 fold change vs G4. Low counts also
#    separate probes, so the binomial sampling variance expected from the barcode counts,
#    (1/ln2)^2 * (1/k + 1/k0), is subtracted: excess = sqrt(max(SD^2 - expected, 0)).
#    A strain is testable in a sample if it has >= 3 probes, each with >= 20 strain barcodes
#    at G4 and >= 10 in the sample.
#
# 3. X-versus-autosome marker contrast (per strain): which strains pass through males.
#    A male gives his X only to daughters but his autosomes to all progeny, so the genome of
#    a strain that is transmitted through males loses X-marker share relative to its
#    autosomal markers, and the strains that are mated as hermaphrodites gain it. For each
#    strain with an X-linked probe, contrast = log2FC(X probe) - mean log2FC(autosomal probes).
#    The G4 measurement of each probe is shared by all plates of a pool, so a constant offset
#    means nothing; the test is whether the contrast changes with the male frequency of the
#    plate (Spearman, BH-adjusted). Exploratory: selection on an X-linked locus in hybrids
#    would look the same.
#
# Only the samples and strains used in the main analysis are included.
# Output (male_analysis/): male_fig2_x_dosage, male_fig3_marker_separation,
#   male_fig4_marker_separation_strains, male_fig5_x_marker_contrast (.pdf/.png);
#   male_stats_plate_level.csv, male_stats_marker_separation_strains.csv,
#   male_stats_x_marker_contrast_strains.csv, male_stats_sequencing_summary.csv
source("male_00_common.R")

thr_k0 <- 20       # minimum strain barcodes per probe at G4
thr_k  <- 10       # minimum strain barcodes per probe in the sample
thr_depth0 <- 200  # minimum total barcodes per probe at G4, for the X-dosage estimate

# ------------------------------------------------------------------------------
# Probe table restricted to analysed strains and samples
# ------------------------------------------------------------------------------
pc <- read_probe_counts()
analysed_strains <- lfc_raw %>% distinct(pool, strain)
analysed_samples <- lfc_raw %>% distinct(pool, rep_ab, file_cond, generation, replicate,
                                         condition, cond_s1, pool_rep, pool_lab, plate)
pc <- pc[paste(pool, snv.strain) %in% paste(analysed_strains$pool, analysed_strains$strain)]
pc[, `:=`(k = snv.bc.unique, depth = wt.bc.unique + snv.bc.unique)]
start <- pc[file_cond == "START", .(pool, MIP.name, k0 = k, depth0 = depth)]
d <- merge(pc[file_cond != "START"], start, by = c("pool", "MIP.name"))
d <- merge(d, as.data.table(analysed_samples), by = c("pool", "rep_ab", "file_cond", "generation"))
d <- merge(d, as.data.table(males)[, .(pool, replicate, generation, pct_male)],
           by = c("pool", "replicate", "generation"))
stopifnot(uniqueN(d$sample) == nrow(analysed_samples))

# ------------------------------------------------------------------------------
# 1. X-chromosome dosage
# ------------------------------------------------------------------------------
dx <- d[depth0 >= thr_depth0]
dx[, l := log2((depth + 0.5) / depth0)]
dx[, l := {
  fit <- lm(l ~ lig.GC + ext.GC + gap.size, subset = snv.chr != "X")   # capture-bias correction
  l - predict(fit, newdata = .SD)
}, by = sample]
chromosomes <- c("I", "II", "III", "IV", "V", "X")
chr_shift <- data.table::rbindlist(lapply(chromosomes, function(ch) {
  dx[, .(chr = ch,
         shift = median(l[snv.chr == ch]) - median(l[!snv.chr %in% c(ch, "X")]),
         n_probes = sum(snv.chr == ch), total_depth = sum(depth)),
     by = .(sample, pool, pool_lab, pool_rep, plate, cond_s1, generation, pct_male)]
}))
chr_shift[, male_est := 200 * (1 - 2^shift)]        # % males implied by the depth shift
x_dosage <- chr_shift[chr == "X"]

# noise: SD of the same statistic for the five autosomes (expected value 0)
x_noise <- chr_shift[chr != "X", sd(male_est)]
chr_cor <- chr_shift[, .(pearson_r = cor(pct_male, male_est),
                         spearman_rho = cor(pct_male, male_est, method = "spearman"),
                         n = .N), by = chr]
x_fit <- summary(lm(male_est ~ pct_male, x_dosage))

# ------------------------------------------------------------------------------
# 2. Marker separation
# ------------------------------------------------------------------------------
d[, l := log2(((k + 0.5) / (depth + 1)) / ((k0 + 0.5) / (depth0 + 1)))]
d[, tech_var := (1 / log(2))^2 * (1 / (k + 0.5) + 1 / (k0 + 0.5))]
sep <- d[, .(n_probe = .N, min_k = min(k), min_k0 = min(k0), sd_obs = sd(l),
             tech_sd = sqrt(mean(tech_var))),
         by = .(sample, pool, pool_lab, pool_rep, plate, cond_s1, generation, pct_male,
                strain = snv.strain)]
sep[, excess := sqrt(pmax(sd_obs^2 - tech_sd^2, 0))]
sep[, testable := n_probe >= 3 & min_k0 >= thr_k0 & min_k >= thr_k]
sep_t <- sep[testable == TRUE]

# Null threshold: 95th percentile of excess separation at G5 on plates with <= 2% males
# (first sequenced generation; too early for outcross progeny to have segregated)
null_thr <- sep_t[generation == 5 & pct_male <= 2, quantile(excess, 0.95)]
plate_sep <- sep_t[, .(n_testable = .N, median_excess = median(excess),
                       pct_strains_above_null = 100 * mean(excess > null_thr),
                       median_raw_sd = median(sd_obs), median_tech_sd = median(tech_sd)),
                   by = .(sample, pool, pool_lab, pool_rep, plate, cond_s1, generation, pct_male)]

plate_level <- merge(plate_sep,
                     x_dosage[, .(sample, x_shift_log2 = shift, male_est_x_dosage = male_est,
                                  n_x_probes = n_probes, total_depth)], by = "sample")
plate_level[, gen_lab := factor(paste0("G", generation), levels = c("G5", "G7", "G9"))]
save_table(plate_level[order(pool, generation, cond_s1)], "male_stats_plate_level")

# Strain level, pool 3: plates with >= 20% males vs plates with <= 5% males
paired <- sep_t[, .(high = median(excess[pct_male >= 20]), low = median(excess[pct_male <= 5]),
                    n_high = sum(pct_male >= 20), n_low = sum(pct_male <= 5)),
                by = .(pool, pool_lab, strain)][n_high >= 2 & n_low >= 2]
# Strain level, all pools: median excess separation over the G9 plates
strain_g9 <- sep_t[generation == 9, .(median_excess_G9 = median(excess), n_plates = .N),
                   by = .(pool, pool_lab, strain)][n_plates >= 4]
strain_g9[, above_null := median_excess_G9 > null_thr]
save_table(merge(strain_g9, paired[, .(pool, strain, high_male_plates = high, low_male_plates = low,
                                       n_high, n_low)], by = c("pool", "strain"), all.x = TRUE)[order(pool, -median_excess_G9)],
           "male_stats_marker_separation_strains")

rho <- function(x, y) cor(x, y, method = "spearman")
p3 <- paired[pool == "pool3"]
seq_summary <- data.frame(
  statistic = c("X dosage vs counted males: Pearson r (all plates)",
                "X dosage vs counted males: Spearman rho (all plates)",
                "X dosage vs counted males: Spearman rho, pool 1 / 2 / 3",
                "X dosage: slope of estimate on counted % males",
                "X dosage: noise SD from autosomes (% male units)",
                "Largest |r| of an autosome with counted males",
                "Marker separation (plate median) vs counted males: Spearman rho (all plates)",
                "Marker separation vs counted males: Spearman rho, pool 1 / 2 / 3",
                "Marker separation vs X-dosage estimate: Spearman rho (all plates)",
                "Null threshold for excess separation (log2)",
                "Pool 3 strains testable on >=2 high- and >=2 low-male plates",
                "... of which separation higher on high-male plates",
                "Pool 3 median excess separation, >=20% vs <=5% male plates (log2)",
                "Paired Wilcoxon p (pool 3, high vs low)",
                "Strains with median G9 separation above null: pool 1 / 2 / 3"),
  value = c(round(cor(x_dosage$pct_male, x_dosage$male_est), 2),
            round(rho(x_dosage$pct_male, x_dosage$male_est), 2),
            paste(round(x_dosage[, rho(pct_male, male_est), by = pool][order(pool)]$V1, 2), collapse = " / "),
            sprintf("%.2f (SE %.2f)", x_fit$coefficients[2, 1], x_fit$coefficients[2, 2]),
            round(x_noise, 1),
            round(max(abs(chr_cor[chr != "X"]$pearson_r)), 2),
            round(rho(plate_level$pct_male, plate_level$median_excess), 2),
            paste(round(plate_level[, rho(pct_male, median_excess), by = pool][order(pool)]$V1, 2), collapse = " / "),
            round(rho(plate_level$male_est_x_dosage, plate_level$median_excess), 2),
            round(null_thr, 2),
            nrow(p3), sum(p3$high > p3$low),
            sprintf("%.2f vs %.2f", median(p3$high), median(p3$low)),
            signif(wilcox.test(p3$high, p3$low, paired = TRUE, exact = FALSE)$p.value, 2),
            paste(strain_g9[order(pool), sprintf("%d of %d", sum(above_null), .N), by = pool]$V1, collapse = " / ")))
save_table(seq_summary, "male_stats_sequencing_summary")
print(seq_summary, right = FALSE)
print(chr_cor)

# ------------------------------------------------------------------------------
# Figure 2: X-chromosome dosage
# ------------------------------------------------------------------------------
x_dosage[, gen_lab := factor(paste0("G", generation), levels = c("G5", "G7", "G9"))]
lab_x <- sprintf("r = %.2f, rho = %.2f\nn = %d samples", cor(x_dosage$pct_male, x_dosage$male_est),
                 rho(x_dosage$pct_male, x_dosage$male_est), nrow(x_dosage))
p2A <- ggplot(x_dosage, aes(pct_male, male_est)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -x_noise, ymax = x_noise, fill = "grey90") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.3, colour = "grey40") +
  geom_point(aes(colour = pool_lab, shape = gen_lab), size = 1.3, alpha = 0.85) +
  annotate("text", x = 0, y = Inf, label = lab_x, hjust = 0, vjust = 1.3, size = 2.3) +
  scale_colour_manual(values = pool_cols, name = "Pool") +
  scale_shape_manual(values = c(G5 = 1, G7 = 17, G9 = 16), name = "Generation") +
  labs(x = "% male (counted)", y = "% male (from X-chromosome read depth)",
       title = "A  X dosage tracks the counts",
       subtitle = "Dashed: y = x; grey band: \u00b11 SD of the autosome controls") +
  theme_male()

chr_cor[, chr := factor(chr, levels = chromosomes)]
p2B <- ggplot(chr_cor, aes(chr, pearson_r, fill = chr == "X")) +
  geom_col(width = 0.7, show.legend = FALSE) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  scale_fill_manual(values = c(`FALSE` = "grey70", `TRUE` = "#EE6677")) +
  labs(x = "Chromosome", y = "Correlation with counted % male (r)",
       title = "B  Only the X responds",
       subtitle = "Same statistic for each chromosome") +
  theme_male()

p2C <- ggplot(x_dosage, aes(gen_lab, male_est, colour = cond_s1, group = cond_s1)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -x_noise, ymax = x_noise, fill = "grey90") +
  geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey40") +
  geom_line(linewidth = 0.4) + geom_point(size = 0.9) +
  scale_colour_manual(values = cond_cols[cond_levels], name = "Condition") +
  facet_grid(. ~ pool_rep) +
  labs(x = "Generation", y = "% male (from X-chromosome read depth)",
       title = "C  Sequencing-based male frequency in the layout of Fig. S1") +
  theme_male() + theme(legend.position = "bottom") +
  guides(colour = guide_legend(nrow = 1))

fig2 <- (p2A + p2B + plot_layout(widths = c(1.6, 1))) / p2C + plot_layout(heights = c(1.15, 1))
save_fig(fig2, "male_fig2_x_dosage", width = 180, height = 170)

# ------------------------------------------------------------------------------
# Figure 3: marker separation
# ------------------------------------------------------------------------------
p3A <- ggplot(plate_level, aes(gen_lab, median_excess, colour = cond_s1, group = cond_s1)) +
  geom_line(linewidth = 0.4) + geom_point(size = 0.9) +
  scale_colour_manual(values = cond_cols[cond_levels], name = "Condition") +
  facet_grid(. ~ pool_rep) +
  labs(x = "Generation", y = "Marker separation\n(median over strains, log2)",
       title = "A  Outcrossing signature per plate, in the layout of Fig. S1") +
  theme_male() + theme(legend.position = "bottom") + guides(colour = guide_legend(nrow = 1))

lab_s <- sprintf("rho = %.2f (all plates)\nrho = %.2f (pool 3)", rho(plate_level$pct_male, plate_level$median_excess),
                 plate_level[pool == "pool3", rho(pct_male, median_excess)])
p3B <- ggplot(plate_level, aes(pct_male, median_excess)) +
  geom_point(aes(colour = pool_lab, shape = gen_lab), size = 1.3, alpha = 0.85) +
  annotate("text", x = 0, y = Inf, label = lab_s, hjust = 0, vjust = 1.3, size = 2.3) +
  scale_colour_manual(values = pool_cols, name = "Pool") +
  scale_shape_manual(values = c(G5 = 1, G7 = 17, G9 = 16), name = "Generation") +
  labs(x = "% male (counted)", y = "Marker separation\n(median over strains, log2)",
       title = "B  Rises with male frequency") +
  theme_male()

p3C <- ggplot(plate_level, aes(pct_male, pct_strains_above_null)) +
  geom_point(aes(colour = pool_lab, shape = gen_lab), size = 1.3, alpha = 0.85) +
  geom_hline(yintercept = 5, linetype = "dashed", linewidth = 0.3, colour = "grey40") +
  scale_colour_manual(values = pool_cols, name = "Pool") +
  scale_shape_manual(values = c(G5 = 1, G7 = 17, G9 = 16), name = "Generation") +
  labs(x = "% male (counted)", y = "% of strains above the null",
       title = "C  Share of strains affected",
       subtitle = "Dashed: 5% expected by chance") +
  theme_male() + theme(legend.position = "none")

# data.table::melt explicitly: reshape2 / plyr (loaded by the master script) mask melt(),
# and their version returns a data.frame, which the `:=` below cannot use.
p3_long <- data.table::melt(data.table::as.data.table(p3),
                            id.vars = c("pool", "pool_lab", "strain"), measure.vars = c("low", "high"))
p3_long[, variable := factor(variable, levels = c("low", "high"),
                             labels = c("\u2264 5% males", "\u2265 20% males"))]
p3D <- ggplot(p3_long, aes(variable, value, group = strain)) +
  geom_line(linewidth = 0.25, colour = "grey55") +
  geom_point(size = 0.9, colour = pool_cols["Pool 3"]) +
  labs(x = "Plates grouped by counted males", y = "Marker separation per strain\n(median over plates, log2)",
       title = "D  Pool 3, strain by strain",
       subtitle = sprintf("%d of %d strains higher on high-male plates", sum(p3$high > p3$low), nrow(p3))) +
  theme_male()

fig3 <- p3A / (p3B + p3C + p3D + plot_layout(widths = c(1.25, 1, 0.9), guides = "collect")) +
  plot_layout(heights = c(1, 1.1))
save_fig(fig3, "male_fig3_marker_separation", width = 180, height = 160)

# ------------------------------------------------------------------------------
# Figure 4: every strain on every plate
# ------------------------------------------------------------------------------
strain_order <- sep_t[generation == 9, .(o = median(excess)), by = .(pool, strain)]
hm <- merge(sep[, .(pool, pool_lab, strain, generation, cond_s1, pool_rep, pct_male, excess, testable)],
            strain_order, by = c("pool", "strain"), all.x = TRUE)
hm <- hm[!is.na(o)]                       # strains never testable at G9 are not shown
hm[, strain_f := reorder(paste(pool, strain), o)]
hm[, col_lab := factor(paste(cond_s1, substr(pool_rep, 2, 2)),
                       levels = as.vector(t(outer(cond_levels, c("A", "B"), paste))))]
hm[, gen_lab := paste0("Generation ", generation)]
hm[testable == FALSE, excess := NA]
fig4 <- ggplot(hm, aes(col_lab, strain_f, fill = pmin(excess, 1))) +
  geom_tile() +
  scale_fill_gradientn(colours = c("#FFFFFF", "#FEE8C8", "#FDBB84", "#E34A33", "#7F0000"),
                       limits = c(0, 1), na.value = "grey85",
                       name = "Marker separation (log2; grey: strain not\ntestable, or sample not in the analysis)") +
  scale_y_discrete(labels = function(x) sub("^pool\\d ", "", x)) +
  facet_grid(pool_lab ~ gen_lab, scales = "free", space = "free") +
  labs(x = "Plate (condition and replicate)", y = "Strain (ordered by median separation at G9)") +
  theme_male() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 4.5),
        axis.text.y = element_text(size = 4.2), panel.grid = element_blank(),
        panel.background = element_rect(fill = "grey85"),
        legend.position = "bottom", legend.key.width = unit(10, "mm"),
        legend.key.height = unit(2.5, "mm"))
save_fig(fig4, "male_fig4_marker_separation_strains", width = 180, height = 200)

# ------------------------------------------------------------------------------
# 3. X-versus-autosome marker contrast per strain, and Figure 5
# ------------------------------------------------------------------------------
xa <- d[, .(n_x = sum(snv.chr == "X"), n_a = sum(snv.chr != "X"),
            l_x = mean(l[snv.chr == "X"]), l_a = mean(l[snv.chr != "X"]),
            min_k = min(k), min_k0 = min(k0)),
        by = .(pool, pool_lab, strain = snv.strain, plate, cond_s1, generation, pct_male)]
xa <- xa[n_x == 1 & n_a >= 2 & min_k0 >= thr_k0 & min_k >= thr_k]
xa[, contrast := l_x - l_a]
xa_strain <- xa[, {
  if (.N >= 10) {
    ct <- cor.test(contrast, pct_male, method = "spearman", exact = FALSE)
    list(n_samples = .N, rho = unname(ct$estimate), p = ct$p.value,
         slope_per_10pct_male = 10 * unname(coef(lm(contrast ~ pct_male))[2]),
         contrast_low_male = mean(contrast[pct_male <= 2]),
         contrast_high_male = mean(contrast[pct_male >= 20]))
  }
}, by = .(pool, pool_lab, strain)]
xa_strain[, q := p.adjust(p, "BH")]
xa_strain[, call := fifelse(q < 0.05 & rho < 0, "X deficit (through males)",
                    fifelse(q < 0.05 & rho > 0, "X excess (through hermaphrodites)", "no change"))]
xa_strain <- merge(xa_strain, as.data.table(strain_pool)[, .(strain, subpool)], by = "strain", all.x = TRUE)
save_table(xa_strain[order(pool, rho)], "male_stats_x_marker_contrast_strains")
print(xa_strain[q < 0.05][order(pool, rho), .(pool, strain, subpool, n_samples, rho = round(rho, 2),
                                             q = signif(q, 2), slope_per_10pct_male = round(slope_per_10pct_male, 2))])

call_cols <- c("X deficit (through males)" = "#0072B2", "no change" = "grey60",
               "X excess (through hermaphrodites)" = "#D55E00")
xa_strain[, strain_f := reorder(paste(pool, strain), rho)]
p5A <- ggplot(xa_strain, aes(rho, strain_f, colour = call)) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey40") +
  geom_segment(aes(x = 0, xend = rho, yend = strain_f), linewidth = 0.3) +
  geom_point(size = 1.1) +
  scale_colour_manual(values = call_cols, name = "FDR < 5%") +
  scale_y_discrete(labels = function(x) sub("^pool\\d ", "", x)) +
  facet_grid(pool_lab ~ ., scales = "free_y", space = "free_y") +
  labs(x = "Correlation of X-vs-autosome marker contrast\nwith % male of the plate (rho)", y = NULL,
       title = "A  Strains with an X-linked marker") +
  theme_male() + theme(axis.text.y = element_text(size = 4.5), legend.position = "bottom",
                       legend.direction = "vertical")

sig3 <- xa_strain[pool == "pool3" & q < 0.05]
xa_sig <- merge(xa[pool == "pool3"], sig3[, .(strain, call, rho)], by = "strain")
xa_sig[, strain_f := reorder(strain, rho)]
p5B <- ggplot(xa_sig, aes(pct_male, contrast, colour = call)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey40") +
  geom_point(size = 0.6, alpha = 0.7) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.4) +
  scale_colour_manual(values = call_cols, guide = "none") +
  facet_wrap(~ strain_f, ncol = 3) +
  labs(x = "% male (counted) on the plate", y = "X-vs-autosome marker contrast (log2)",
       title = "B  Pool 3 strains with a significant change") +
  theme_male() + theme(strip.text = element_text(size = 6.5))
fig5 <- p5A + p5B + plot_layout(widths = c(1, 1.5))
save_fig(fig5, "male_fig5_x_marker_contrast", width = 180, height = 170)
