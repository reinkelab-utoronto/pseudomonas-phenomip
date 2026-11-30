# male_00_common.R
# Shared data loading and scoring functions for the male-frequency analyses
# (male_01_*.R, male_02_*.R, male_03_*.R). Run from the repository root, after
# stage 1 (upstream/) has been run, because it reads the same
# GC.abundance.all.data.txt tables that pheno6_bac_v2.R reads.
#
# Objects created
#   males        % males per plate and generation (pheno8_percent_males.csv), long
#   plates       one row per plate (pool, replicate A/B, condition, repo replicate id)
#   lfc_raw      strain log2 fold change vs G4, exactly as used by making_zscores.R
#   lfc          the same after pool-median centring (the current analysis)
#   probe        probe-level counts for the strains analysed, from mip_results/
# Functions
#   center_pool_median()   subtract the per-sample median log2FC across strains
#   compute_scores()       AUC and slope z-scores for any subset of generations
#   strain_average()       mean z-score per pool, strain and condition

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(ggplot2)
  library(pracma)
  library(patchwork)
})

# ------------------------------------------------------------------------------
# Labels, colours, theme
# ------------------------------------------------------------------------------
cond_levels  <- c("MO1", "MO2", "PA", "PV", "M395", "M114", "M117")   # as in Fig. S1
cond_labels  <- c(MO = "Uninfected", MO1 = "Uninfected 1", MO2 = "Uninfected 2",
                  PA = "P. aeruginosa PA14", PV = "P. vranovensis BIGb446",
                  M395 = "P. canadensis MYb395", M114 = "P. poae MYb114",
                  M117 = "P. poae MYb117")
# Okabe-Ito, colour-blind safe; the two uninfected controls share a hue
cond_cols <- c(MO1 = "#000000", MO2 = "#7F7F7F", MO = "#000000", PA = "#009E73",
               PV = "#0072B2", M395 = "#56B4E9", M114 = "#E69F00", M117 = "#D55E00")
pool_cols <- c(`Pool 1` = "purple", `Pool 2` = "green", `Pool 3` = "orange")   # same pool colours as the rest of the paper
male_threshold <- 10   # % males used to accept sub-pools (Methods)

theme_male <- function(base_size = 8) {
  theme_bw(base_size = base_size) +
    theme(axis.title = element_text(size = 8), axis.text = element_text(size = 6),
          strip.text = element_text(size = 8, face = "bold"),
          strip.background = element_rect(fill = "grey90"),
          plot.title = element_text(size = 8, face = "bold"),
          plot.subtitle = element_text(size = 7),
          legend.title = element_text(size = 8), legend.text = element_text(size = 6),
          legend.key.size = unit(3.5, "mm"), panel.grid.minor = element_blank())
}
out_dir <- "male_analysis"          # all figures and tables are written here
dir.create(out_dir, showWarnings = FALSE)
# Exploratory figures (male_fig2-6) are only saved if save_exploratory_figs is TRUE; the tables
# that Supp. Fig. S1 needs are always written.
if (!exists("save_exploratory_figs")) save_exploratory_figs <- FALSE
save_fig <- function(plot, name, width = 180, height = 100) {
  if (!isTRUE(save_exploratory_figs)) return(invisible(NULL))
  ggsave(file.path(out_dir, paste0(name, ".pdf")), plot, width = width, height = height,
         units = "mm", device = cairo_pdf)
  ggsave(file.path(out_dir, paste0(name, ".png")), plot, width = width, height = height,
         units = "mm", dpi = 300)
}
save_table <- function(x, name) write.csv(x, file.path(out_dir, paste0(name, ".csv")), row.names = FALSE)

# ------------------------------------------------------------------------------
# Plates: how the repo replicate ids (R01-R14) map to plate and Fig. S1 labels
#   UN1BAC = MO1, UN2BAC = MO2; R-ids as assigned in
#   upstream/remake_strain.average_removebadmips.R
# ------------------------------------------------------------------------------
plates <- tibble::tribble(
  ~replicate, ~condition, ~cond_s1, ~rep_ab, ~file_cond,
  "R01", "MO",   "MO1",  "A", "UN1BAC",
  "R02", "MO",   "MO1",  "B", "UN1BAC",
  "R03", "MO",   "MO2",  "A", "UN2BAC",
  "R04", "MO",   "MO2",  "B", "UN2BAC",
  "R05", "PA",   "PA",   "A", "PA14",
  "R06", "PA",   "PA",   "B", "PA14",
  "R07", "PV",   "PV",   "A", "PV",
  "R08", "PV",   "PV",   "B", "PV",
  "R09", "M114", "M114", "A", "M114",
  "R10", "M114", "M114", "B", "M114",
  "R11", "M117", "M117", "A", "M117",
  "R12", "M117", "M117", "B", "M117",
  "R13", "M395", "M395", "A", "M395",
  "R14", "M395", "M395", "B", "M395") %>%
  tidyr::crossing(pool = c("pool1", "pool2", "pool3")) %>%
  mutate(pool_n = as.integer(str_extract(pool, "\\d")),
         pool_lab = paste("Pool", pool_n),
         pool_rep = paste0(pool_n, rep_ab),                       # "1A" ... "3B", as in Fig. S1
         plate = paste(pool_rep, cond_s1),
         cond_s1 = factor(cond_s1, levels = cond_levels))

# ------------------------------------------------------------------------------
# % males (manual counts)
# ------------------------------------------------------------------------------
males <- read.csv("pheno8_percent_males.csv", fileEncoding = "UTF-8-BOM") %>%
  pivot_longer(c(G5, G7, G9), names_to = "gen_lab", values_to = "pct_male") %>%
  mutate(generation = as.integer(sub("G", "", gen_lab))) %>%
  dplyr::rename(pool_rep = Pool, cond_s1 = Condition) %>%
  mutate(cond_s1 = factor(cond_s1, levels = cond_levels)) %>%
  left_join(plates, by = c("pool_rep", "cond_s1"))
stopifnot(!anyNA(males$replicate), nrow(males) == 126)

# ------------------------------------------------------------------------------
# Strain-level log2 fold change, identical to the input of making_zscores.R
# ------------------------------------------------------------------------------
# Pool-1 samples removed for low read depth (same list as pheno6_bac_v2.R)
cols_to_remove <- c("PV.R08.E05", "M395.R14.E05", "MO.R03.E09", "MO.R02.E09",
                    "MO.R03.E05", "MO.R02.E05", "MO.R03.E07", "MO.R02.E07",
                    "M395.R13.E05", "M114.R09.E05", "M117.R12.E05", "M117.R11.E05",
                    "M114.R10.E05", "PV.R07.E05")

final_freezing_plan <- read.csv("final_freezing_plan.csv", fileEncoding = "UTF-8-BOM")
subpool_to_pool <- c(setNames(rep("pool1", 5), c(1, 4, 9, 11, 16)),
                     setNames(rep("pool2", 5), c(2, 3, 6, 8, 15)),
                     setNames(rep("pool3", 3), c(10, 12, 14)),
                     Control = "control")
strain_pool <- final_freezing_plan %>%
  transmute(strain = Strain, subpool = as.character(Subpool),
            pool = unname(subpool_to_pool[as.character(Subpool)])) %>%
  filter(!is.na(pool))

read_pool <- function(p) {
  gc <- read.delim(sprintf("upstream/PhenoMIP6.0_bac_P%d/by.rep/growth.curve.data/GC.abundance.all.data.txt", p),
                   check.names = TRUE)
  pool_name <- paste0("pool", p)
  keep <- strain_pool$strain[strain_pool$pool %in% c(pool_name, "control")]
  gc <- gc %>% filter(strain.name %in% keep, start.percent > 0.0005)
  gc %>%
    dplyr::select(strain = strain.name, start.percent, matches("\\.R\\d\\d\\.E0[579]$")) %>%
    pivot_longer(-c(strain, start.percent), names_to = "name", values_to = "lfc") %>%
    filter(!(p == 1 & name %in% cols_to_remove)) %>%
    mutate(pool = pool_name,
           replicate = str_extract(name, "R\\d\\d"),
           generation = as.integer(str_extract(name, "(?<=E0)\\d")))
}
lfc_raw <- bind_rows(lapply(1:3, read_pool)) %>%
  left_join(plates, by = c("pool", "replicate")) %>%
  mutate(is_control = strain %in% c("CB4856", "JU1400", "VC20019"))

# Pool-median centring: in each sequenced sample, subtract the median log2 fold change
# across all strains analysed in that pool (before AUC and slope are calculated).
center_pool_median <- function(d) {
  d %>% group_by(pool, replicate, generation) %>%
    mutate(lfc = lfc - median(lfc)) %>% ungroup()
}
lfc <- center_pool_median(lfc_raw)

# ------------------------------------------------------------------------------
# AUC and slope z-scores (same definitions as making_zscores.R)
#   generations: which of 5, 7, 9 to use; generation 4 (log2FC = 0) is always the origin
# ------------------------------------------------------------------------------
compute_scores <- function(d, generations = c(5, 7, 9)) {
  per_rep <- d %>%
    filter(generation %in% generations) %>%
    arrange(pool, strain, replicate, generation) %>%
    group_by(pool, strain, condition, replicate, rep_ab) %>%
    summarise(n_gen = n(),
              auc   = trapz(c(4, generation), c(0, lfc)),
              slope = unname(coef(lm(c(0, lfc) ~ c(4, generation)))[2]),
              .groups = "drop") %>%
    pivot_longer(c(auc, slope), names_to = "metric", values_to = "value")
  per_strain <- per_rep %>%
    group_by(pool, strain, metric, condition) %>%
    summarise(sd_cond = sd(value), .groups = "drop_last") %>%
    summarise(median_sd = median(sd_cond), .groups = "drop")
  ctrl <- per_rep %>% filter(condition == "MO") %>%
    group_by(pool, strain, metric) %>%
    summarise(control_median = median(value), .groups = "drop")
  per_rep %>%
    left_join(per_strain, by = c("pool", "strain", "metric")) %>%
    left_join(ctrl, by = c("pool", "strain", "metric")) %>%
    mutate(z_score = (value - control_median) / median_sd) %>%
    filter(is.finite(z_score))
}
strain_average <- function(scores) {
  scores %>% group_by(pool, strain, metric, condition) %>%
    summarise(z = mean(z_score), .groups = "drop")
}

# ------------------------------------------------------------------------------
# Probe-level counts (for the marker-separation analysis)
# ------------------------------------------------------------------------------
probes_to_remove <- c("III_10989744", "X_11299050", "III_4337091", "II_7590562",
                      "III_7632363", "V_14343972", "V_9929788", "V_3365505", "X_5271327")
read_probe_counts <- function() {
  fs <- list.files("mip_results", pattern = "results\\.txt$", full.names = TRUE)
  x <- data.table::rbindlist(lapply(fs, function(f) {
    d <- fread(f, select = c("MIP.name", "snv.strain", "snv.chr", "snv.loc",
                             "lig.GC", "ext.GC", "gap.size",
                             "wt.bc.unique", "snv.bc.unique"))
    d[, sample := sub("\\.results\\.txt$", "", basename(f))]
    d
  }))
  x[, c("gen_lab", "pr", "file_cond") := tstrsplit(sample, "_")]
  x[, generation := as.integer(sub("G", "", gen_lab))]
  x[, pool := paste0("pool", str_extract(pr, "(?<=P)\\d"))]
  x[, rep_ab := str_extract(pr, "(?<=P\\d)[AB]$")]
  x[, probe_id := paste(snv.chr, snv.loc, sep = "_")]
  x[!probe_id %in% probes_to_remove]
}
