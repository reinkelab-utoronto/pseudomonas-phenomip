# make_avg_embryos.R -----------------------------------------------------------
# Rebuilds the normalised embryo-count files the figures read, straight from the
# raw per-worm counts. Replaces the values that were worked out by hand.
#
# For each strain and replicate:
#   control mean = mean embryo count of that strain's E. coli OP50 worms
#   each infected worm  -> embryo.count / control mean
#   the plotted value   -> mean of those normalised worms
# (Dividing every worm by the same control mean, then averaging, is identical to
# dividing the infected mean by the control mean. Both are computed and compared
# below as a check that nothing has gone astray.)
#
# Output keeps the layout the figure scripts expect: one column per strain, in
# the same column order as the existing file, one row per replicate, blanks where
# a strain has fewer replicates than the longest column.
#
# Run it from the folder holding the raw CSVs, then diff before overwriting:
#   Rscript make_avg_embryos.R
# ------------------------------------------------------------------------------

suppressMessages({ library(dplyr); library(tidyr); library(tibble) })

RAW_DIR      <- "."
CONTROL_FOOD <- "E. coli OP50"

# FALSE writes <name>_regenerated.csv next to the original so the two can be
# compared first. Set TRUE once the differences have been checked.
OVERWRITE <- T

# Misspelt labels seen in the raw files; corrected on read and reported.
BACTERIA_FIX <- c(
  "P. canadensis MYA195" = "P. canadensis MYb395",
  "P. canadensis MYA495" = "P. canadensis MYb395",
  "P. canadensis MYB195" = "P. canadensis MYb395",
  "P. canadensis MYB295" = "P. canadensis MYb395",
  "P. canadensis MYB495" = "P. canadensis MYb395",
  "P. canadensis MYB595" = "P. canadensis MYb395"
)

# raw file -> pathogen -> the plotted file it feeds
jobs <- tribble(
  ~raw,                                                      ~pathogen,               ~out,
  "JU2250_RILs_embryo_raw_data_reordered.csv",               "P. canadensis MYb395",  "JU2250_RILs_avg_embryos.csv",
  "EG4946_RILs_embryo_raw_data_reordered.csv",               "P. canadensis MYb395",  "EG4946_RILs_avg_embryos.csv",
  "fig3E_JU2610_RILs_embryo_raw_data_reordered.csv",         "P. poae MYb114",        "JU2610_RILs_M114_avg_embryos.csv",
  "fig4EF_JU2522_RILs_embryo_raw_data_reordered.csv",        "P. aeruginosa PA14",    "JU2522_RILs_PA14_avg_embryos.csv",
  "fig4EF_JU2522_RILs_embryo_raw_data_reordered.csv",        "P. poae MYb114",        "JU2522_RILs_specificity_embryos.csv",
  "fig5DE_M395_wild_isolates_raw_data_reordered.csv",        "P. canadensis MYb395",  "m395_wild_isolates_embryos.csv",
  "figS14_M114_wild_isolates_embryos_raw_data_reordered.csv","P. poae MYb114",        "JU2610_wild_isolates_canddiategenetest_avg_embryo.csv"
)

# ------------------------------------------------------------------------------
# Reading
# ------------------------------------------------------------------------------
read_raw <- function(file) {
  path <- file.path(RAW_DIR, file)
  if (!file.exists(path)) stop("Raw file not found: ", path)
  d <- read.csv(path, stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")

  hit <- d$bacteria %in% names(BACTERIA_FIX)
  if (any(hit)) {
    for (bad in unique(d$bacteria[hit]))
      message("  relabelled ", sum(d$bacteria == bad), " rows: '", bad, "' -> '",
              BACTERIA_FIX[[bad]], "'")
    d$bacteria[hit] <- unname(BACTERIA_FIX[d$bacteria[hit]])
  }

  # A replicate is one date, plus an -R1/-R2 suffix on exp.name where a date
  # holds more than one plate.
  d %>% mutate(replicate = paste0(date, ifelse(grepl("-R[0-9]+$", exp.name),
                                               sub(".*(-R[0-9]+)$", "\\1", exp.name), "")))
}

# Two plates scored under one replicate label are silently averaged together,
# which is how a replicate goes missing. Report them rather than guess.
check_plates <- function(d, label) {
  dup <- d %>%
    count(strain, replicate, bacteria, name = "worms") %>%
    group_by(strain, replicate, bacteria) %>%
    ungroup() %>%
    filter(worms > 40)
  if (nrow(dup) > 0) {
    message("  NOTE: ", label, " - group(s) with more worms than one plate holds.",
            " If these are separate replicates, add -R1 / -R2 to exp.name:")
    print(as.data.frame(dup), row.names = FALSE)
  }
  invisible(d)
}

# ------------------------------------------------------------------------------
# Normalisation
# ------------------------------------------------------------------------------
replicate_means <- function(d, pathogen) {
  control <- d %>%
    filter(bacteria == CONTROL_FOOD) %>%
    group_by(strain, replicate) %>%
    summarise(control_worms = n(),
              control_mean = mean(embryo.count, na.rm = TRUE), .groups = "drop")

  infected <- d %>% filter(bacteria == pathogen)
  if (nrow(infected) == 0) stop("No rows for ", pathogen)

  missing <- anti_join(distinct(infected, strain, replicate), control,
                       by = c("strain", "replicate"))
  if (nrow(missing) > 0) {
    message("  NOTE: infected worms with no OP50 control in the same replicate ",
            "(dropped):")
    print(as.data.frame(missing), row.names = FALSE)
  }

  infected %>%
    inner_join(control, by = c("strain", "replicate")) %>%
    group_by(strain, replicate) %>%
    summarise(worms          = n(),
              control_worms  = first(control_worms),
              mean_of_ratios = mean(embryo.count / control_mean, na.rm = TRUE),
              ratio_of_means = mean(embryo.count, na.rm = TRUE) / first(control_mean),
              .groups = "drop") %>%
    arrange(strain, replicate)
}

# ------------------------------------------------------------------------------
# Matching raw strain names to the columns of the existing file
# ------------------------------------------------------------------------------
# A RIL is identified by whatever follows "RIL", so the parent prefix is dropped:
#   "JU2610 RIL JU13" -> "ju13"  matches the column "JU13"
#   "JU2250 RIL A1"   -> "a1"    matches the column "JU RIL A1"
#   "EG4946 RIL B2"   -> "b2"    matches the column "EG RIL B2"
# Names without "RIL" (parents, N2, jyIs8) are compared as they stand.
norm_name <- function(x) {
  x <- tolower(trimws(x))
  x <- ifelse(grepl("ril", x), sub(".*ril[^a-z0-9]*", "", x), x)
  gsub("[^a-z0-9]", "", x)
}

to_wide <- function(means, template_file) {
  if (!file.exists(template_file))
    stop("Existing file not found, so the column order cannot be kept: ", template_file)
  cols <- names(read.csv(template_file, check.names = FALSE, nrows = 1,
                         fileEncoding = "UTF-8-BOM"))

  keys <- norm_name(cols)
  if (anyDuplicated(keys))
    stop("Two columns of ", template_file, " cannot be told apart: ",
         paste(cols[duplicated(keys) | duplicated(keys, fromLast = TRUE)],
               collapse = ", "))
  lookup <- setNames(cols, keys)
  means <- means %>% mutate(column = unname(lookup[norm_name(strain)]))

  unmatched <- means %>% filter(is.na(column)) %>% distinct(strain)
  if (nrow(unmatched) > 0)
    stop("These strains have no column in ", template_file, ":\n  ",
         paste(sprintf("%s (looked for '%s')", unmatched$strain,
                       norm_name(unmatched$strain)), collapse = "\n  "),
         "\nColumns available: ",
         paste(sprintf("%s ('%s')", cols, keys), collapse = ", "),
         "\nAdd them to the file, or correct the name in the raw data.")

  empty <- setdiff(cols, means$column)
  if (length(empty) > 0)
    message("  NOTE: column(s) with no raw data, written empty: ",
            paste(empty, collapse = ", "))

  by_col <- lapply(cols, function(cl) means$mean_of_ratios[means$column == cl])
  n <- max(lengths(by_col))
  out <- as.data.frame(lapply(by_col, function(v) c(v, rep(NA_real_, n - length(v)))),
                       check.names = FALSE)
  names(out) <- cols
  out
}

# ------------------------------------------------------------------------------
# Run
# ------------------------------------------------------------------------------
for (i in seq_len(nrow(jobs))) {
  job <- jobs[i, ]
  message("\n", job$out, "  <-  ", job$raw, "  [", job$pathogen, "]")

  d <- read_raw(job$raw) %>% check_plates(job$raw)
  m <- replicate_means(d, job$pathogen)

  gap <- max(abs(m$mean_of_ratios - m$ratio_of_means))
  if (gap > 1e-9) warning("mean of ratios and ratio of means disagree by ", gap)

  wide <- to_wide(m, file.path(RAW_DIR, job$out))

  # What changes relative to the file now on disk
  old <- read.csv(file.path(RAW_DIR, job$out), check.names = FALSE,
                  fileEncoding = "UTF-8-BOM")
  # Relative agreement, with an absolute floor so a plotted value of exactly 0
  # (a replicate where no infected worm carried an embryo) does not divide by 0.
  changed <- 0; same <- 0
  for (cl in intersect(names(old), names(wide))) {
    a <- sort(as.numeric(na.omit(old[[cl]])))
    b <- sort(as.numeric(na.omit(wide[[cl]])))
    n <- min(length(a), length(b))
    if (n > 0) {
      close <- abs(a[seq_len(n)] - b[seq_len(n)]) <= pmax(1e-6, 1e-3 * abs(b[seq_len(n)]))
      same    <- same + sum(close)
      changed <- changed + sum(!close)
    }
    changed <- changed + abs(length(a) - length(b))
  }
  message("  ", nrow(m), " replicate means; ", same, " unchanged, ", changed,
          " differ from the file on disk")

  target <- if (OVERWRITE) job$out else sub("\\.csv$", "_regenerated.csv", job$out)
  write.csv(wide, file.path(RAW_DIR, target), row.names = FALSE, na = "")
  message("  wrote ", target)
}

message("\nOVERWRITE is ", OVERWRITE, ". ",
        if (OVERWRITE) "The plotted files were replaced."
        else "Compare the *_regenerated.csv files, then set OVERWRITE <- TRUE.")
