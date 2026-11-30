# male_05_statistics.R
# Significance tests for the male-frequency data: do generation and condition matter?
# The same tests are run on three readouts measured on the same plates:
#   pct_male            counted % males                         (pheno8_percent_males.csv)
#   male_est_x_dosage   % males estimated from X read depth     (male_02_sequencing.R)
#   median_excess       marker separation, median over strains  (male_02_sequencing.R)
#
# Design used by the tests. A plate is one population followed from G4 (pool x replicate x
# condition; 42 plates). The seven plates of one pool replicate (1A ... 3B) share their
# source population, so each pool replicate is a block.
#   1. Generation: paired Wilcoxon signed-rank test on the within-plate difference
#      (all plates, and each pool separately).
#   2. Condition, omnibus: is there any difference among conditions at a generation?
#      Permutation test; condition labels are shuffled among the plates of each block.
#   3. Condition, pairwise: each pathogen vs the uninfected plates of the same block.
#      Exact permutation test: within each block the pathogen label is given in turn to
#      each of the plates being compared (3 x 3 x ... = up to 729 arrangements), so the
#      smallest possible P value is 1/729 = 0.0014. With two plates per pool this is the
#      resolution the design allows.
# P values are adjusted within each family of tests with Holm (family-wise) and
# Benjamini-Hochberg (FDR).
# Output (male_analysis/): male_stats_tests_generation.csv,
#   male_stats_tests_condition_omnibus.csv, male_stats_tests_condition_pairwise.csv
source("male_00_common.R")
set.seed(20261124)
n_perm <- 50000
readouts <- c("pct_male", "male_est_x_dosage", "median_excess")
pathogens <- c("PA", "PV", "M395", "M114", "M117")

plate_file <- file.path(out_dir, "male_stats_plate_level.csv")
if (!file.exists(plate_file)) stop("Run male_02_sequencing.R first.")
dat <- males %>%
  dplyr::select(pool, pool_lab, pool_rep, condition, cond_s1, generation, pct_male) %>%
  left_join(read.csv(plate_file) %>%
              dplyr::select(pool_rep, cond_s1, generation, median_excess, male_est_x_dosage),
            by = c("pool_rep", "cond_s1", "generation")) %>%
  mutate(plate = paste(pool_rep, cond_s1)) %>% as.data.frame()

# ------------------------------------------------------------------------------
# 1. Generation
# ------------------------------------------------------------------------------
paired_test <- function(d, readout, g_from, g_to, group) {
  w <- d[d$generation %in% c(g_from, g_to), c("plate", "generation", readout)]
  w <- reshape(w, idvar = "plate", timevar = "generation", direction = "wide")
  x <- na.omit(w[[paste0(readout, ".", g_to)]] - w[[paste0(readout, ".", g_from)]])
  data.frame(readout = readout, plates = group, comparison = sprintf("G%d vs G%d", g_to, g_from),
             n_plates = length(x), median_difference = median(x), mean_difference = mean(x),
             n_increase = sum(x > 0), n_decrease = sum(x < 0),
             p = if (length(x) >= 6 && any(x != 0)) wilcox.test(x, exact = FALSE)$p.value else NA_real_)
}
comparisons <- list(c(5, 7), c(7, 9), c(5, 9))
gen_tests <- bind_rows(lapply(readouts, function(r) {
  groups <- c(list(All = dat), split(dat, dat$pool_lab))
  out <- bind_rows(lapply(names(groups), function(g)
    bind_rows(lapply(comparisons, function(cc) paired_test(groups[[g]], r, cc[1], cc[2], g)))))
  out %>% group_by(all_plates = plates == "All") %>%          # adjust all-plate and per-pool families separately
    mutate(p_holm = p.adjust(p, "holm"), p_bh = p.adjust(p, "BH")) %>% ungroup() %>%
    dplyr::select(-all_plates)
}))
save_table(gen_tests, "male_stats_tests_generation")

# ------------------------------------------------------------------------------
# 2. Condition, omnibus (uninfected plates MO1 and MO2 are one condition)
# ------------------------------------------------------------------------------
omnibus_test <- function(d, readout) {
  d <- d[!is.na(d[[readout]]), ]
  y <- d[[readout]] - ave(d[[readout]], d$pool_rep)            # remove block means
  lab <- d$condition
  n_lab <- as.vector(table(lab)[sort(unique(lab))])
  stat <- function(l) sum(rowsum(y, l)[, 1]^2 / n_lab)       # between-condition sum of squares
  idx <- split(seq_along(lab), d$pool_rep)
  perm <- replicate(n_perm, {
    l <- lab
    for (i in idx) l[i] <- lab[i[sample.int(length(i))]]
    stat(l)
  })
  (sum(perm >= stat(lab) - 1e-12) + 1) / (n_perm + 1)
}
omni_tests <- bind_rows(lapply(readouts, function(r)
  data.frame(readout = r, generation = c(5, 7, 9),
             n_plates = sapply(c(5, 7, 9), function(g) sum(!is.na(dat[dat$generation == g, r]))),
             p = sapply(c(5, 7, 9), function(g) omnibus_test(dat[dat$generation == g, ], r))) %>%
    mutate(p_holm = p.adjust(p, "holm"), p_bh = p.adjust(p, "BH"))))
save_table(omni_tests, "male_stats_tests_condition_omnibus")

# ------------------------------------------------------------------------------
# 3. Condition, pairwise vs uninfected: exact within-block permutation test
# ------------------------------------------------------------------------------
exact_block_test <- function(d, k, readout) {
  d <- d[d$condition %in% c("MO", k) & !is.na(d[[readout]]), ]
  blocks <- Filter(function(b) any(b$condition == k) && any(b$condition == "MO"),
                   split(d, d$pool_rep))
  # for each block: the statistic obtained when each plate in turn carries the pathogen label
  options_per_block <- lapply(blocks, function(b) {
    v <- b[[readout]]
    sapply(seq_along(v), function(i) v[i] - mean(v[-i]))
  })
  observed <- mean(mapply(function(b, o) o[which(b$condition == k)], blocks, options_per_block))
  perm <- rowMeans(expand.grid(options_per_block))
  data.frame(condition = k, n_blocks = length(blocks), difference_vs_uninfected = observed,
             mean_pathogen = mean(d[[readout]][d$condition == k]),
             mean_uninfected = mean(d[[readout]][d$condition == "MO"]),
             n_arrangements = length(perm), p = mean(abs(perm) >= abs(observed) - 1e-9))
}
pair_tests <- bind_rows(lapply(readouts, function(r)
  bind_rows(lapply(c(5, 7, 9), function(g)
    bind_rows(lapply(pathogens, function(k) exact_block_test(dat[dat$generation == g, ], k, r))) %>%
      mutate(generation = g))) %>%
    mutate(readout = r, p_holm = p.adjust(p, "holm"), p_bh = p.adjust(p, "BH")))) %>%
  dplyr::select(readout, generation, condition, everything())
save_table(pair_tests, "male_stats_tests_condition_pairwise")

# ------------------------------------------------------------------------------
# Print
# ------------------------------------------------------------------------------
options(width = 200)
cat("\n--- Generation (all plates) ---\n")
print(as.data.frame(gen_tests %>% filter(plates == "All") %>% mutate(across(where(is.double), ~ signif(., 2)))), row.names = FALSE)
cat("\n--- Generation (per pool, counted males) ---\n")
print(as.data.frame(gen_tests %>% filter(plates != "All", readout == "pct_male") %>% mutate(across(where(is.double), ~ signif(., 2)))), row.names = FALSE)
cat("\n--- Condition, omnibus ---\n")
print(as.data.frame(omni_tests %>% mutate(across(where(is.double), ~ signif(., 2)))), row.names = FALSE)
cat("\n--- Condition, pairwise vs uninfected (raw P < 0.05) ---\n")
print(as.data.frame(pair_tests %>% filter(p < 0.05) %>%
                      dplyr::select(readout, generation, condition, difference_vs_uninfected, p, p_holm, p_bh) %>%
                      mutate(across(where(is.double), ~ signif(., 2)))), row.names = FALSE)
