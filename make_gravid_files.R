# make_gravid_files.R -----------------------------------------------------------
# Rebuilds the % gravid files the figures read, straight from the raw counts in
# percent_gravid_raw.xlsx. Replaces the percentages that were typed in by hand.
#
# The workbook holds one sheet per experiment, with columns
#   date | strains | bacteria | <one column per strain>
# and each cell written as "gravid/scored" (e.g. "92/121"). Both the infected and
# the E. coli OP50 rows are recorded; the figures plot the infected rows only.
#
# Two kinds of output:
#   1. the wide <name>_gravid.csv files the figure scripts read, one column per
#      strain and one row per replicate, in the same column order as before
#   2. gravid_counts_long.csv, one row per strain per replicate with the counts
#      themselves, for the binomial model and for S1 Data
#
# Run it from the folder holding the workbook, then diff before overwriting:
#   Rscript make_gravid_files.R
# ------------------------------------------------------------------------------

suppressMessages({ library(openxlsx); library(dplyr); library(tidyr) })

GRAVID_XLSX <- "percent_gravid_raw.xlsx"
LONG_FILE   <- "gravid_counts_long.csv"
CONTROL_FOOD <- "E. coli OP50"

# FALSE writes <name>_regenerated.csv next to the original so the two can be
# compared first. Set TRUE once the differences have been checked.
OVERWRITE <- TRUE

# sheet -> pathogen -> the plotted file it feeds
jobs <- tribble(
  ~sheet,                  ~pathogen,                ~out,
  "JU2610 RILs",           "P. poae MYb114",         "JU2610_RILs_M114_gravid.csv",
  "JU2522 RILs",           "P. aeruginosa PA14",     "JU2522_RILs_PA14_gravid.csv",
  "JU2522 RILs",           "P. poae MYb114",         "JU2522_RILs_specificity_gravid.csv",
  "JU2250 RILs",           "P. canadensis MYb395",   "JU2250_RILs_gravid.csv",
  "EG4946 RILs",           "P. canadensis MYb395",   "EG4946_RILs_gravid.csv",
  "wild isolates MYb114",  "P. poae MYb114",         "JU2610_wild_isolates_canddiategenetest_gravid.csv",
  "wild isolates MYb395",  "P. canadensis MYb395",   "m395_wild_isolates_gravid.csv"
)

# The donor is "ERT54" in the workbook and "JYIS8"/"jyIs8" in the data files.
# Keep the data-file spelling here; the figure scripts relabel it for display.
NAME_ALIASES <- c(ert54 = "jyis8")

# Same matching rule as make_avg_embryos.R: a RIL is identified by whatever
# follows "RIL", so the parent prefix is dropped.
#   "RIL A1" -> "a1"  matches the column "JU RIL A1" or "EG RIL A1"
#   "RIL JU13" -> "ju13"  matches the column "JU13"
norm_name <- function(x) {
  x <- tolower(trimws(x))
  x <- ifelse(grepl("ril", x), sub(".*ril[^a-z0-9]*", "", x), x)
  x <- gsub("[^a-z0-9]", "", x)
  ifelse(x %in% names(NAME_ALIASES), unname(NAME_ALIASES[x]), x)
}

# ------------------------------------------------------------------------------
# Reading: every cell is "gravid/scored"
# ------------------------------------------------------------------------------
if (!file.exists(GRAVID_XLSX)) stop("Workbook not found: ", GRAVID_XLSX)

read_sheet <- function(sheet) {
  w <- read.xlsx(GRAVID_XLSX, sheet = sheet, colNames = TRUE)
  need <- c("date", "bacteria")
  if (!all(need %in% names(w)))
    stop("Sheet '", sheet, "' must have columns: ", paste(need, collapse = ", "))
  strain_cols <- setdiff(names(w), c("date", "strains", "bacteria"))

  w %>%
    mutate(across(all_of(strain_cols), as.character)) %>%
    pivot_longer(all_of(strain_cols), names_to = "strain", values_to = "cell") %>%
    filter(!is.na(cell), trimws(cell) != "") %>%
    mutate(sheet = sheet, date = as.character(date), cell = trimws(cell))
}

parse_counts <- function(d) {
  m <- regmatches(d$cell, regexec("^([0-9]+)\\s*/\\s*([0-9]+)$", d$cell))
  okc <- lengths(m) == 3
  if (any(!okc)) {
    bad <- d[!okc, c("sheet", "date", "bacteria", "strain", "cell")]
    print(as.data.frame(bad), row.names = FALSE)
    stop(sum(!okc), " cell(s) are not written as 'gravid/scored' (listed above). ",
         "A missing '/' makes Excel store the value as a number, e.g. 58100.")
  }
  d$gravid <- as.integer(vapply(m, `[`, character(1), 2))
  d$scored <- as.integer(vapply(m, `[`, character(1), 3))
  impossible <- d$gravid > d$scored
  if (any(impossible)) {
    print(as.data.frame(d[impossible, c("sheet", "date", "bacteria", "strain", "cell")]),
          row.names = FALSE)
    stop(sum(impossible), " cell(s) have more gravid worms than worms scored.")
  }
  d$percent <- 100 * d$gravid / d$scored
  d
}

raw <- bind_rows(lapply(unique(jobs$sheet), read_sheet)) %>% parse_counts()

message("Read ", nrow(raw), " values from ", GRAVID_XLSX, " (",
        sum(raw$bacteria != CONTROL_FOOD), " infected, ",
        sum(raw$bacteria == CONTROL_FOOD), " ", CONTROL_FOOD, ")")

# Worth seeing: a replicate scored on far fewer worms than the rest carries much
# less weight in a binomial model, where a percentage alone would not have.
small <- raw %>% filter(bacteria != CONTROL_FOOD, scored < 50)
if (nrow(small) > 0) {
  message("  NOTE: replicate(s) with fewer than 50 worms scored:")
  print(as.data.frame(small[, c("sheet", "date", "bacteria", "strain", "cell")]),
        row.names = FALSE)
}

# ------------------------------------------------------------------------------
# Canonical strain names
# ------------------------------------------------------------------------------
# The workbook writes "RIL A1" and "ERT54"; the data files and the figure scripts
# use "JU RIL A1"/"EG RIL A1" and "JYIS8". The long file carries the data-file
# spelling so binomial_model_panels.R lines the two up without a second mapping.
template_cols <- function(f) {
  if (!file.exists(f)) stop("Existing file not found: ", f)
  names(read.csv(f, check.names = FALSE, nrows = 1, fileEncoding = "UTF-8-BOM"))
}
sheet_lookup <- function(sheet) {
  cols <- unique(unlist(lapply(jobs$out[jobs$sheet == sheet], template_cols)))
  keys <- norm_name(cols)
  setNames(cols, keys)[!duplicated(keys)]
}
canonical <- function(sheet, strain) {
  lk <- sheet_lookup(sheet)
  out <- unname(lk[norm_name(strain)])
  ifelse(is.na(out), strain, out)   # a strain in no template keeps its workbook name
}

# ------------------------------------------------------------------------------
# 1. Long counts file: one row per strain per replicate
# ------------------------------------------------------------------------------
long <- raw %>%
  group_by(sheet) %>%
  mutate(strain = canonical(first(sheet), strain)) %>%
  ungroup() %>%
  dplyr::select(experiment = sheet, date, bacteria, strain, gravid, scored, percent) %>%
  distinct() %>%
  arrange(experiment, bacteria, strain, date)
write.csv(long, LONG_FILE, row.names = FALSE)
message("Wrote ", LONG_FILE, " (", nrow(long), " rows)")

# ------------------------------------------------------------------------------
# 2. Wide files, in the column order the figure scripts expect
# ------------------------------------------------------------------------------
to_wide <- function(d, template_file) {
  if (!file.exists(template_file))
    stop("Existing file not found, so the column order cannot be kept: ", template_file)
  cols <- names(read.csv(template_file, check.names = FALSE, nrows = 1,
                         fileEncoding = "UTF-8-BOM"))
  keys <- norm_name(cols)
  if (anyDuplicated(keys))
    stop("Two columns of ", template_file, " cannot be told apart: ",
         paste(cols[duplicated(keys) | duplicated(keys, fromLast = TRUE)], collapse = ", "))
  lookup <- setNames(cols, keys)
  d <- d %>% mutate(column = unname(lookup[norm_name(strain)]))

  unmatched <- d %>% filter(is.na(column)) %>% distinct(strain)
  if (nrow(unmatched) > 0)
    stop("These workbook strains have no column in ", template_file, ":\n  ",
         paste(sprintf("%s (looked for '%s')", unmatched$strain,
                       norm_name(unmatched$strain)), collapse = "\n  "),
         "\nColumns available: ", paste(sprintf("%s ('%s')", cols, keys), collapse = ", "),
         "\nAdd the strain to the workbook, or add an entry to NAME_ALIASES.")

  # A template column with no data in the workbook is dropped, not written empty:
  # these are strains that are no longer plotted (e.g. J5, J11, J12, J14).
  empty <- setdiff(cols, d$column)
  if (length(empty) > 0)
    message("  NOTE: column(s) dropped, no data in the workbook: ",
            paste(empty, collapse = ", "))
  cols <- setdiff(cols, empty)

  d <- d %>% arrange(column, date)
  # Full precision, not 2 dp: binomial_p() checks the plotted mean against the mean
  # of the counts the model was fitted to, and stops if they differ by more than
  # about 1e-6. Rounding here would break that check on every panel.
  by_col <- lapply(cols, function(cl) round(d$percent[d$column == cl], 9))
  n <- max(lengths(by_col))
  out <- as.data.frame(lapply(by_col, function(v) c(v, rep(NA_real_, n - length(v)))),
                       check.names = FALSE)
  names(out) <- cols
  out
}

for (i in seq_len(nrow(jobs))) {
  job <- jobs[i, ]
  message("\n", job$out, "  <-  ", job$sheet, "  [", job$pathogen, "]")

  d <- raw %>% filter(sheet == job$sheet, bacteria == job$pathogen)
  if (nrow(d) == 0) stop("No rows for ", job$pathogen, " in sheet ", job$sheet)

  wide <- to_wide(d, job$out)

  # What changes relative to the file now on disk
  old <- read.csv(job$out, check.names = FALSE, fileEncoding = "UTF-8-BOM")
  changed <- 0; same <- 0
  for (cl in intersect(names(old), names(wide))) {
    a <- sort(as.numeric(na.omit(old[[cl]])))
    b <- sort(as.numeric(na.omit(wide[[cl]])))
    k <- min(length(a), length(b))
    if (k > 0) {
      # the typed-in values were rounded to 1 dp, so allow that much
      close <- abs(a[seq_len(k)] - b[seq_len(k)]) <= 0.051
      same <- same + sum(close); changed <- changed + sum(!close)
    }
    changed <- changed + abs(length(a) - length(b))
  }
  gone <- setdiff(names(old), names(wide))
  message("  ", nrow(d), " replicate values; ", same, " unchanged, ", changed,
          " differ from the file on disk",
          if (length(gone)) paste0("; column(s) removed: ", paste(gone, collapse = ", ")) else "")

  target <- if (OVERWRITE) job$out else sub("\\.csv$", "_regenerated.csv", job$out)
  write.csv(wide, target, row.names = FALSE, na = "")
  message("  wrote ", target)
}

message("\nOVERWRITE is ", OVERWRITE, ". ",
        if (OVERWRITE) "The plotted files were replaced."
        else "Compare the *_regenerated.csv files, then set OVERWRITE <- TRUE.")
