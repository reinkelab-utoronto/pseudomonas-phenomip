# ==============================================================================
# binomial_model_panels.R
#
# Fits the binomial mixed model (binomial_model.R) to every normalised embryo number
# and % gravid panel of the paper, and keeps the results in `binomial_results` for
# the figure scripts, which look up their significance stars with binomial_p().
#
# Run from the repository root (the master script sources this before the figures).
# Writes binomial_model_all_panels.csv
# ==============================================================================

if (!exists("binomial_vs_control")) source("binomial_model.R")

# Settings
BINOMIAL_BOOTSTRAP  <- 0     # parametric bootstrap samples for p_bootstrap (0 = skip; 2000 takes ~15 min)
BINOMIAL_CORES      <- 1

# figure, per-worm embryo file, pathogen, control strain
embryo_panels <- list(
  list("Fig 3E",   "fig3E_JU2610_RILs_embryo_raw_data_reordered.csv",          "P. poae MYb114",       "N2"),
  list("Fig 4E",   "fig4EF_JU2522_RILs_embryo_raw_data_reordered.csv",         "P. aeruginosa PA14",   "N2"),
  list("Fig 4F",   "fig4EF_JU2522_RILs_embryo_raw_data_reordered.csv",         "P. poae MYb114",       "N2"),
  list("Fig 5C",   "JU2250_RILs_embryo_raw_data_reordered.csv",                "P. canadensis MYb395", "jyIs8"),
  list("Fig 5D",   "fig5DE_M395_wild_isolates_raw_data_reordered.csv",         "P. canadensis MYb395", "N2"),
  list("Fig S14A", "figS14_M114_wild_isolates_embryos_raw_data_reordered.csv", "P. poae MYb114",       "N2"),
  list("Fig S18C", "EG4946_RILs_embryo_raw_data_reordered.csv",                "P. canadensis MYb395", "jyIs8")
)
# figure, experiment (sheet of percent_gravid_raw.xlsx), pathogen, control strain,
# strains kept (NULL = all). The counts come from gravid_counts_long.csv, written by
# make_gravid_files.R, so the number of worms scored in each replicate is the real one.
gravid_panels <- list(
  list("Fig 3E",   "JU2610 RILs",          "P. poae MYb114",       "N2",    NULL),
  list("Fig 4E",   "JU2522 RILs",          "P. aeruginosa PA14",   "N2",    NULL),
  list("Fig 4F",   "JU2522 RILs",          "P. poae MYb114",       "N2",    NULL),
  list("Fig 5C",   "JU2250 RILs",          "P. canadensis MYb395", "JYIS8", NULL),
  list("Fig 5E",   "wild isolates MYb395", "P. canadensis MYb395", "N2",    NULL),
  list("Fig S14B", "wild isolates MYb114", "P. poae MYb114",       "N2",    NULL),
  list("Fig S18C", "EG4946 RILs",          "P. canadensis MYb395", "JYIS8", NULL)
)

# One spelling for a strain however a file or script writes it:
# "JU2250 RIL A1", "JU RIL A1", "RIL A1", "A1" -> "A1";  "jyIs8", "JYIS8" -> "JYIS8"
strain_key <- function(x) toupper(trimws(sub("^(.* )?RIL ", "", as.character(x))))

.run_binomial_panel <- function(figure, measure, d, control) {
  control <- unique(d$strain)[toupper(unique(d$strain)) == toupper(control)]
  if (length(control) != 1) stop(figure, ": control strain not found")
  mm <- binomial_vs_control(d, control, bootstrap = BINOMIAL_BOOTSTRAP, cores = BINOMIAL_CORES)
  cur <- dunnett_vs_control(d$value, d$strain, control)
  means <- tapply(d$value, d$strain, mean)
  cbind(figure = figure, measure = measure, key = strain_key(mm$strain),
        mm[, c("strain", "control", "n", "n_control")],
        mean = as.numeric(means[mm$strain]), control_mean = as.numeric(means[control]),
        p_dunnett_raw_scale = cur$p[match(mm$strain, cur$strain)],
        mm[, setdiff(names(mm), c("strain", "control", "n", "n_control"))])
}

binomial_results <- do.call(rbind, c(
  lapply(embryo_panels, function(p) .run_binomial_panel(p[[1]], "normalised embryo number", embryo_counts(p[[2]], p[[3]]), p[[4]])),
  lapply(gravid_panels, function(p) .run_binomial_panel(p[[1]], "% gravid",
                                                        gravid_counts(p[[2]], p[[3]], p[[5]]), p[[4]]))))
rownames(binomial_results) <- NULL
write.csv(binomial_results, "binomial_model_all_panels.csv", row.names = FALSE)

# Significance stars, with "ns" spelled out as the supplementary tables want it.
.binomial_stars <- function(p) ifelse(is.na(p), NA_character_,
                              ifelse(p < 0.001, "***",
                              ifelse(p < 0.01,  "**",
                              ifelse(p < 0.05,  "*", "ns"))))

# Full model output for one panel, in the shape the supplementary stats tables used
# to get from DunnettTest(): one row per tested strain, no row for the control.
# Columns are suffixed with the control's display name, e.g. odds_ratio_vs_N2.
# The figure scripts call this where they used to call their dunnett_full() helper,
# so the table and the asterisks on the plot come from the same fit.
#   figure   panel key, e.g. "Fig 3E"
#   measure  "normalised embryo number" or "% gravid"
#   suffix   control's display name used in the column suffixes, e.g. "N2", "ERT54"
#   strains  the strain names the calling script uses, so the table can be joined
#            straight onto its descriptive statistics. Matched with strain_key(), as
#            binomial_p() does, because a script may write "RIL J21" where the model
#            data says "J21". The control is not in the model output, so its row comes
#            back empty, exactly as it did from DunnettTest().
binomial_full <- function(figure, measure, suffix, strains) {
  r <- binomial_results[binomial_results$figure == figure &
                        binomial_results$measure == measure, ]
  if (nrow(r) == 0) stop("no binomial model results for ", figure, ", ", measure)
  strains <- unique(as.character(strains))
  i       <- match(strain_key(strains), r$key)
  out <- data.frame(name       = strains,
                    odds_ratio = r$ratio[i],
                    lwr_ci     = r$lwr[i],
                    upr_ci     = r$upr[i],
                    p_adj      = r$p[i],
                    signif     = .binomial_stars(r$p[i]),
                    stringsAsFactors = FALSE, row.names = NULL)
  names(out)[-1] <- paste0(names(out)[-1], "_vs_", suffix)
  out
}

# Adjusted p-values for the strains of one panel, in the order asked for.
# means: the plotted mean of each strain; if given, it is checked against the data the
# model used, so a figure can never pick up the result of a different strain or panel.
binomial_p <- function(figure, measure, strains, means = NULL) {
  r <- binomial_results[binomial_results$figure == figure & binomial_results$measure == measure, ]
  if (nrow(r) == 0) stop("no binomial model results for ", figure, ", ", measure)
  i <- match(strain_key(strains), r$key)
  if (anyNA(i)) stop(figure, ", ", measure, ": no binomial model result for ", paste(strains[is.na(i)], collapse = ", "))
  if (!is.null(means) && any(abs(means - r$mean[i]) > 1e-6 * pmax(1, abs(means))))
    stop(figure, ", ", measure, ": the plotted values differ from the data the binomial model was fitted to")
  r$p[i]
}
