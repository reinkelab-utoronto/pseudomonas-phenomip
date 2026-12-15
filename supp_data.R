# ==============================================================================
# supp_data.R  -  writes the supplementary data files
#
#   S1_Data.xlsx   all experimental data, ONE SHEET PER FIGURE PANEL,
#                  with the individual worm measurements as well as the averages
#   S2_Data.xlsx   statistical results, one sheet per figure panel
#   S1_Table.xlsx ... S9_Table.xlsx   reference tables
#
# Run AFTER sourcing every figure script, so the objects below exist.
#
# Each file is described by a "manifest": one row per sheet, with
#   panel       - the figure panel the sheet belongs to; this becomes the tab name
#   description - one line for the Contents sheet
#   object      - the R object (or expression) written to that sheet
#
# Nothing is written until every object in every manifest has been found, and a
# missing one is reported by name, so a rerun after a change fails loudly
# rather than writing a half-finished file.
# ==============================================================================
library(openxlsx); library(dplyr); library(tidyr); library(tibble); library(readr)
library(jsonlite)   # key_numbers.json from the GWA pipeline

# ==============================================================================
# 0. Individual worm measurements
# ==============================================================================
# The figures plot one value per biological replicate, from counting individual
# worms. The PI asked for the individual measurements as well, so every sheet
# below holds one row per worm, with that worm's normalised value and the
# replicate average beside it.
#
# Raw files: one row per worm, columns
#   embryo counts : exp.name, strain, bacteria, date, worm.number, embryo.count
#   FISH          : exp.name, strain, bacteria, date, worm.number, body.area, percent.area
#
# A biological replicate is one infection (embryos) or one fixing (FISH) of one
# strain. That is normally one date, but the MYb395 FISH has three replicates on
# the same date, marked -R1/-R2/-R3 in exp.name, so the replicate label is the
# date plus that suffix where it is present.
#
# Embryo counts are normalised worm by worm: each count on the pathogen is
# divided by the mean count of the same strain on E. coli OP50 in the same
# replicate. The dot on the figure is the mean of those normalised values.

RAW_DIR      <- "."                      # folder holding the raw per-worm CSVs
CONTROL_FOOD <- "E. coli OP50"           # the value in `bacteria` used for normalisation

# Supp. Fig. S1 runs in its own R session (run_supp_fig1.R), so its objects are
# never in this session. Its panels are read back from the CSVs that
# male_02/03/05 write into `out_dir`. EDIT if your out_dir is named differently.
MALE_DIR <- "male_analysis"

# Where the files too large for a worksheet live. The S7 Table lists them by name
# and repeats this line, so this is the one place to edit. If the repository is
# later archived for a DOI, replace this with e.g.
#   "Zenodo, doi:10.5281/zenodo.XXXXXXX (archived snapshot of the repository)"
DATA_LOCATION <- "Code repository: https://github.com/reinkelab-utoronto/pseudomonas-phenomip"

# Embryo-count files: one per experiment. EDIT the names here if yours differ.
embryo_files <- c(
  "Fig 3E"   = "fig3E_JU2610_RILs_embryo_raw_data_reordered.csv",
  "Fig 4E-F" = "fig4EF_JU2522_RILs_embryo_raw_data_reordered.csv",
  "Fig 5C"   = "JU2250_RILs_embryo_raw_data_reordered.csv",
  "Fig 5D"   = "fig5DE_M395_wild_isolates_raw_data_reordered.csv",
  "Fig S14"  = "figS14_M114_wild_isolates_embryos_raw_data_reordered.csv",
  "Fig S18C" = "EG4946_RILs_embryo_raw_data_reordered.csv"
)

# One FISH file holds all three pathogens; it is split by `bacteria` below.
FISH_FILE   <- "fig6S22_FISH_raw_data_reordered.csv"
fish_panels <- c("Fig 6A" = "P. aeruginosa PA14",
                 "Fig 6B" = "P. poae MYb114",
                 "Fig 6C" = "P. canadensis MYb395")

# Misspelt bacteria names found in the raw files. They matter because every
# grouping below is by `bacteria`: a typo silently becomes its own condition and
# splits a replicate in two. Corrected on read, and every correction is reported.
# Best fixed in the CSVs themselves; this mapping is the safety net.
BACTERIA_FIX <- c(
  "P. canadensis MYA195" = "P. canadensis MYb395",
  "P. canadensis MYA495" = "P. canadensis MYb395",
  "P. canadensis MYB195" = "P. canadensis MYb395",
  "P. canadensis MYB295" = "P. canadensis MYb395",
  "P. canadensis MYB495" = "P. canadensis MYb395",
  "P. canadensis MYB595" = "P. canadensis MYb395"
)
KNOWN_BACTERIA <- c(CONTROL_FOOD, "P. aeruginosa PA14", "P. poae MYb114",
                    "P. poae MYb117", "P. canadensis MYb395", "P. vranovensis BIGb446")

# Mistyped experiment labels in the raw files. The `strain` column is correct in
# every case, so these only affect the exp.name shown in the published data.
EXP_NAME_FIX <- c("JU2530-PA" = "JU1530-PA")

read_worms <- function(file) {
  path <- file.path(RAW_DIR, file)
  if (!file.exists(path)) stop("Raw worm data not found: ", path,
                               "\nFix the file name above, or set RAW_DIR.")
  d <- read.csv(path, stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")

  hit <- d$bacteria %in% names(BACTERIA_FIX)
  if (any(hit)) {
    for (bad in unique(d$bacteria[hit]))
      message("  ", file, ": relabelled ", sum(d$bacteria == bad), " rows, '",
              bad, "' -> '", BACTERIA_FIX[[bad]], "'")
    d$bacteria[hit] <- unname(BACTERIA_FIX[d$bacteria[hit]])
  }
  hit <- d$exp.name %in% names(EXP_NAME_FIX)
  if (any(hit)) {
    for (bad in unique(d$exp.name[hit]))
      message("  ", file, ": relabelled ", sum(d$exp.name == bad), " rows, exp.name '",
              bad, "' -> '", EXP_NAME_FIX[[bad]], "'")
    d$exp.name[hit] <- unname(EXP_NAME_FIX[d$exp.name[hit]])
  }

  unknown <- setdiff(unique(d$bacteria), KNOWN_BACTERIA)
  if (length(unknown) > 0)
    warning(file, ": unrecognised bacteria name(s), check for typos: ",
            paste(sQuote(unknown), collapse = ", "), call. = FALSE)

  d %>% mutate(replicate = paste0(date, ifelse(grepl("-R[0-9]+$", exp.name),
                                               sub(".*(-R[0-9]+)$", "\\1", exp.name), "")))
}

# Embryo counts: normalise each worm to its replicate's OP50 control
worm_sheet_embryo <- function(d) {
  control <- d %>%
    filter(bacteria == CONTROL_FOOD) %>%
    group_by(strain, replicate) %>%
    summarise(control_worms = n(),
              control_mean_embryo_count = mean(embryo.count, na.rm = TRUE), .groups = "drop")
  missing <- setdiff(unique(paste(d$strain, d$replicate)),
                     paste(control$strain, control$replicate))
  if (length(missing) > 0)
    warning("No ", CONTROL_FOOD, " control for: ", paste(missing, collapse = "; "))

  d %>%
    left_join(control, by = c("strain", "replicate")) %>%
    mutate(normalised_embryo_count = embryo.count / control_mean_embryo_count) %>%
    group_by(strain, replicate, bacteria) %>%
    mutate(worms_in_replicate = n(),
           mean_embryo_count = mean(embryo.count, na.rm = TRUE),
           replicate_mean_normalised = mean(normalised_embryo_count, na.rm = TRUE)) %>%
    ungroup() %>%
    dplyr::select(exp.name, strain, bacteria, date, replicate, worm.number, embryo.count,
                  normalised_embryo_count, worms_in_replicate, mean_embryo_count,
                  control_worms, control_mean_embryo_count, replicate_mean_normalised) %>%
    arrange(strain, bacteria, replicate, worm.number)
}

worm_sheet_fish <- function(d) {
  d %>%
    group_by(strain, replicate, bacteria) %>%
    mutate(worms_in_replicate = n(),
           mean_percent_area = mean(percent.area, na.rm = TRUE),
           mean_body_area    = mean(body.area, na.rm = TRUE)) %>%
    ungroup() %>%
    dplyr::select(exp.name, strain, bacteria, date, replicate, worm.number,
                  body.area, percent.area, worms_in_replicate,
                  mean_percent_area, mean_body_area) %>%
    arrange(strain, bacteria, replicate, worm.number)
}

embryo_data <- lapply(embryo_files, function(f) worm_sheet_embryo(read_worms(f)))
names(embryo_data) <- names(embryo_files)

fish_all  <- worm_sheet_fish(read_worms(FISH_FILE))
fish_data <- lapply(fish_panels, function(b) filter(fish_all, bacteria == b))
names(fish_data) <- names(fish_panels)
empty <- names(fish_data)[vapply(fish_data, nrow, integer(1)) == 0]
if (length(empty) > 0) stop("No FISH rows for: ", paste(empty, collapse = ", "),
                            ". Check the names in fish_panels against the `bacteria` column.")
# body size (Supp. Fig. S22) comes from the same images
body_size_all <- fish_all %>%
  dplyr::select(exp.name, strain, bacteria, date, replicate, worm.number,
                body.area, worms_in_replicate, mean_body_area)

message("Worm measurements read: ",
        paste(sprintf("%s %d", names(embryo_data), vapply(embryo_data, nrow, integer(1))), collapse = ", "),
        ", FISH ", nrow(fish_all))

# Check: do the replicate means recomputed here match the values the figures plot?
# `pathogen` restricts the comparison to one bacterium. The JU2522 RIL file holds
# both PA14 and MYb114, but each is plotted from its own wide file, so without this
# the MYb114 rows are looked for in the PA14 file and counted as missing.
check_against_figure <- function(worms, plotted_wide, label, pathogen = NULL) {
  if (!file.exists(plotted_wide)) { message("  ", label, ": skipped (", plotted_wide, " not found)"); return(invisible()) }
  plotted <- read.csv(plotted_wide, check.names = FALSE, fileEncoding = "UTF-8-BOM") %>%
    pivot_longer(everything(), names_to = "strain", values_to = "plotted") %>%
    filter(!is.na(plotted))
  recomputed <- worms %>% filter(bacteria != CONTROL_FOOD)
  if (!is.null(pathogen)) recomputed <- recomputed %>% filter(bacteria == pathogen)
  recomputed <- recomputed %>%
    distinct(strain, replicate, replicate_mean_normalised)
  n_match <- sum(vapply(recomputed$replicate_mean_normalised, function(v)
    any(abs(plotted$plotted - v) < 1e-6), logical(1)))
  message(sprintf("  %s: %d of %d recomputed replicate means found in %s",
                  label, n_match, nrow(recomputed), basename(plotted_wide)))
}

# ==============================================================================
# 0b. Candidate gene variants (S9 Table)
# ==============================================================================
# CaeNDR variant tables for the two candidate genes, filtered to the wild
# isolates in this study: one row per variant per tested strain that carries it.
VARIANT_FILES <- c("C39B10.3" = "c_elegans_annovar_X_10444136-10444674_sva_C39B10.3.csv",
                   "F11D5.5"  = "c_elegans_annovar_X_3302070-3304031_sva_F11D5.5.csv")

# Wild isolates tested in this study: the 128 pooled isolates plus the three
# control strains (S1_Table_strain_list.csv), the isolates tested individually in
# the candidate-gene follow-ups, and N2. The raw freezing plan is NOT used here:
# it also covers sub-pools frozen for a separate experiment and strains that were
# removed before pooling, whose variants would otherwise appear in this table.
FOLLOWUP_STRAINS <- c("ECA2199", "ECA746", "NIC1787", "JU3127")
tested_strains <- function() {
  s <- read.csv("S1_Table_strain_list.csv", fileEncoding = "UTF-8-BOM",
                check.names = FALSE)$Strain
  unique(c(s, FOLLOWUP_STRAINS, "N2"))
}

candidate_variants <- bind_rows(lapply(names(VARIANT_FILES), function(this_gene) {
  f <- VARIANT_FILES[[this_gene]]
  if (!file.exists(f)) stop("Variant table not found: ", f)
  # `this_gene`, not `gene`: the CaeNDR table has its own `gene` column
  read.csv(f, stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM") %>%
    mutate(gene_name = this_gene, strain = strsplit(strains, "[ ,]+")) %>%
    tidyr::unnest(strain) %>%
    filter(strain %in% tested_strains()) %>%
    dplyr::select(gene_name, chrom, pos, ref_seq, alt_seq, consequence, variant_impact,
                  transcript, amino_acid_change, percent_protein, blosum, grantham,
                  strain, release) %>%
    # The CaeNDR export writes placeholders rather than blanks for variants with
    # no protein consequence: "N/A" for transcript and variant_impact, and a bare
    # "A" for amino_acid_change. Left in, the table reads as though every intronic
    # and UTR variant changed an amino acid to alanine.
    mutate(across(c(transcript, variant_impact, amino_acid_change),
                  ~ dplyr::na_if(dplyr::na_if(.x, "N/A"), "A"))) %>%
    arrange(pos, strain)
}))
message("Candidate variants carried by tested strains: ", nrow(candidate_variants), " variant-strain pairs")

# ==============================================================================
# 0c. Infection doses (S3 Table)
# ==============================================================================
# Percentages are by volume: 10% PA14 means 1 mL of PA14 culture plus 9 mL of
# OP50 culture, both overnight cultures used at 1x.
# ------------------------------------------------------------------------------
# Probes removed before the analysis (S4 Table). Taken verbatim from
# `probes_to_remove` in remake_strain.average_removebadmips.R (the same nine ids
# appear in male_00_common.R), so the table cannot drift from what the pipeline
# actually dropped. Each was removed because its strain's probes had a mean
# pairwise Spearman rho below 0.70.
# The strain carrying each probe is looked up in `all_samples` (supp_fig2.R),
# which is built before this filter is applied, so it still holds them.
# ------------------------------------------------------------------------------
PROBES_REMOVED <- c("III_10989744", "X_11299050", "III_4337091", "II_7590562",
                    "III_7632363", "V_14343972", "V_9929788", "V_3365505", "X_5271327")

# Removed one step earlier: dropped from the MIP result files themselves after
# proving unreliable in mini-PhenoMIP, so it never reaches `probes_to_remove`
# and cannot be looked up in `all_samples`. Its strain is given here.
PROBES_REMOVED_UPSTREAM <- tribble(
  ~strain,   ~probe_id,      ~reason,
  "WN2050",  "V_12439258",   "unreliable in mini-PhenoMIP; excluded from the result files"
)

excluded_probes <- local({
  d <- tibble(probe_id = PROBES_REMOVED,
              reason = "mean pairwise Spearman rho of the strain's probes < 0.70")
  d$strain <- NA_character_
  if (exists("all_samples", envir = globalenv())) {
    key <- get("all_samples", envir = globalenv()) %>%
      distinct(probe_id, from_samples = snv.strain)
    d <- left_join(d, key, by = "probe_id") %>%
      mutate(strain = dplyr::coalesce(strain, from_samples)) %>%
      dplyr::select(-from_samples)
  }
  # all_samples is built after the bad probes have already been dropped, so these
  # probe ids are not in it and the strain column came out empty. The probe design
  # file still has every probe, and probe_id is its chromosome and position.
  if (any(is.na(d$strain)) && file.exists("MIPs.info.june52023.txt")) {
    design <- read.delim("MIPs.info.june52023.txt", stringsAsFactors = FALSE) %>%
      transmute(probe_id = paste(snv.chr, snv.loc, sep = "_"),
                from_design = snv.strain) %>%
      distinct(probe_id, .keep_all = TRUE)
    d <- left_join(d, design, by = "probe_id") %>%
      mutate(strain = dplyr::coalesce(strain, from_design)) %>%
      dplyr::select(-from_design)
  }
  if (any(is.na(d$strain)))
    message("Removed probes with no strain found: ",
            paste(d$probe_id[is.na(d$strain)], collapse = ", "))
  bind_rows(d, PROBES_REMOVED_UPSTREAM) %>%
    tidyr::separate(probe_id, into = c("chromosome", "position"), sep = "_",
                    remove = FALSE, convert = TRUE) %>%
    dplyr::select(strain, probe_id, chromosome, position, reason) %>%
    arrange(chromosome, position)
})

PHENOMIP_NOTE <- "1x overnight cultures, mixed by volume"
infection_doses <- tribble(
  ~assay,          ~pathogen,                ~dose,    ~mixed_with,    ~uninfected_control,                        ~generation_time, ~notes,
  "PhenoMIP",      "P. aeruginosa PA14",     "10%",    "E. coli OP50", "100% E. coli OP50",                        NA,               PHENOMIP_NOTE,
  "PhenoMIP",      "P. vranovensis BIGb446", "0.025%", "E. coli OP50", "100% E. coli OP50",                        NA,               PHENOMIP_NOTE,
  "PhenoMIP",      "P. canadensis MYb395",   "0.025%", "E. coli OP50", "100% E. coli OP50",                        NA,               PHENOMIP_NOTE,
  "PhenoMIP",      "P. poae MYb114",         "33%",    "E. coli OP50", "100% E. coli OP50",                        NA,               PHENOMIP_NOTE,
  "PhenoMIP",      "P. poae MYb117",         "33%",    "E. coli OP50", "100% E. coli OP50",                        NA,               PHENOMIP_NOTE,
  "mini-PhenoMIP", "P. aeruginosa PA14",     "10%",    "E. coli OP50", "100% E. coli OP50",                        NA,               "as PhenoMIP",
  "mini-PhenoMIP", "P. vranovensis BIGb446", "0.025%", "E. coli OP50", "100% E. coli OP50",                        NA,               "as PhenoMIP",
  "mini-PhenoMIP", "P. canadensis MYb395",   "0.025%", "E. coli OP50", "100% E. coli OP50",                        NA,               "as PhenoMIP",
  "mini-PhenoMIP", "P. poae MYb114",         "33%",    "E. coli OP50", "100% E. coli OP50",                        NA,               "as PhenoMIP",
  "BSA JU2610",    "P. poae MYb114",         "100%",   NA,             "shared 100% E. coli OP50-1 populations",   "72 h",           "high dose",
  "BSA JU2610",    "P. poae MYb114",         "33%",    "E. coli OP50", "shared 100% E. coli OP50-1 populations",   "72 h",           "low dose; the PhenoMIP dose",
  "BSA ED3005",    "P. poae MYb114",         "100%",   NA,             "shared 100% E. coli OP50-1 populations",   "72 h",           "high dose",
  "BSA ED3005",    "P. poae MYb114",         "33%",    "E. coli OP50", "shared 100% E. coli OP50-1 populations",   "72 h",           "low dose; the PhenoMIP dose",
  "BSA JU2522",    "P. aeruginosa PA14",     "50%",    "E. coli OP50", "own 100% E. coli OP50-1 population",       "72 h",           "high dose",
  "BSA JU2522",    "P. aeruginosa PA14",     "10%",    "E. coli OP50", "own 100% E. coli OP50-1 population",       "72 h",           "low dose; the PhenoMIP dose",
  "BSA WN2050",    "P. aeruginosa PA14",     "50%",    "E. coli OP50", "own 100% E. coli OP50-1 population",       "72 h",           "high dose",
  "BSA WN2050",    "P. aeruginosa PA14",     "10%",    "E. coli OP50", "own 100% E. coli OP50-1 population",       "72 h",           "low dose; the PhenoMIP dose",
  "BSA JU2250",    "P. canadensis MYb395",   "100%",   NA,             "shared 100% E. coli OP50-1 populations",   "96 h",           "single dose",
  "BSA EG4946",    "P. canadensis MYb395",   "100%",   NA,             "shared 100% E. coli OP50-1 populations",   "96 h",           "single dose",
  "Single-strain assays", "all pathogens",   "100%",   NA,             "100% E. coli OP50",                        NA,               "embryo, gravid and FISH assays; undiluted pathogen or undiluted OP50"
)

# ==============================================================================
# 0d. % gravid sheets
# ==============================================================================
# The plotting objects (fig3e_raw and friends) hold BOTH measures of a panel in a
# long "panel/strain/value" shape, with the panel letter glued to the measure name
# and no replicate column. Writing them to a sheet called "... gravid" put the
# embryo values there too and lost the replicate. The counts recorded in
# gravid_counts_long.csv (written by make_gravid_files.R) have one row per strain
# per replicate, with the numerator and denominator, so the sheets come from there.
GRAVID_LONG <- "gravid_counts_long.csv"

gravid_sheet <- function(experiment, pathogen = NULL) {
  if (!file.exists(GRAVID_LONG))
    stop("Gravid counts not found: ", GRAVID_LONG, "\n  Run make_gravid_files.R first.")
  d <- read.csv(GRAVID_LONG, fileEncoding = "UTF-8-BOM", check.names = FALSE)
  d <- d[d$experiment == experiment & d$bacteria != CONTROL_FOOD, ]
  if (!is.null(pathogen)) d <- d[d$bacteria == pathogen, ]
  if (nrow(d) == 0) stop("No gravid counts for ", experiment,
                         if (is.null(pathogen)) "" else paste0(" / ", pathogen))
  d %>%
    dplyr::select(strain, bacteria, replicate = date,
                  gravid_worms = gravid, worms_scored = scored,
                  percent_gravid = percent) %>%
    arrange(bacteria, strain, replicate)
}

# ==============================================================================
# 1. S1 Data - experimental data, one sheet per panel
# ==============================================================================
s1_data <- tribble(
  ~panel,        ~description,                                                                       ~object,
  # ---- main figures ----
  "Fig 1D",      "Standardised AUC and slope differences in each replicate plate, per strain and pathogen", "fig1d_df",
  "Fig 1E",      "Mean standardised differences from PhenoMIP and mini-PhenoMIP, per strain and condition", "combined_df",
  "Fig 2A",      "Standardised AUC and slope differences shown in the heatmap",                      'dplyr::select(fig2_significance, -dplyr::any_of("FDR"))',
  "Fig 2A tree", "Hierarchical clustering of strains shown above the heatmap (Newick)",              "tree_2a_df",
  "Fig 2B",      "Median-centred strain abundance per generation and condition, five wild isolates", "four_strain_averaged",
  "Fig 3E",      "Embryo counts per worm, normalised to the OP50 control, JU2610 RILs on MYb114",    "embryo_data[['Fig 3E']]",
  "Fig 3E gravid", "Gravid worms out of worms scored, per strain and replicate, JU2610 RILs",         'gravid_sheet("JU2610 RILs")',
  "Fig 4E",      "Embryo counts per worm, normalised to the OP50 control, JU2522 RILs (PA14 and MYb114)", "embryo_data[['Fig 4E-F']]",
  "Fig 4E-F gravid", "Gravid worms out of worms scored, per strain and replicate, JU2522 RILs (both pathogens)", 'gravid_sheet("JU2522 RILs")',
  "Fig 5C",      "Embryo counts per worm, normalised to the OP50 control, JU2250 RILs on MYb395",    "embryo_data[['Fig 5C']]",
  "Fig 5C gravid", "Gravid worms out of worms scored, per strain and replicate, JU2250 RILs",         'gravid_sheet("JU2250 RILs")',
  "Fig 5D",      "Embryo counts per worm, normalised to the OP50 control, wild isolates on MYb395",  "embryo_data[['Fig 5D']]",
  "Fig 5D-E gravid", "Gravid worms out of worms scored, per strain and replicate, wild isolates on MYb395", 'gravid_sheet("wild isolates MYb395")',
  "Fig 6A",      "FISH signal and body area per worm, P. aeruginosa PA14",                           "fish_data[['Fig 6A']]",
  "Fig 6B",      "FISH signal and body area per worm, P. poae MYb114",                               "fish_data[['Fig 6B']]",
  "Fig 6C",      "FISH signal and body area per worm, P. canadensis MYb395",                         "fish_data[['Fig 6C']]",
  # ---- supplementary figures ----
  "Fig S1A",     "Percentage of males counted on each plate, per pool, condition and generation",    'read.csv("pheno8_percent_males.csv", fileEncoding = "UTF-8-BOM")',
  "Fig S1B",     "Marker separation and X-chromosome dosage per plate (sequencing signatures of outcrossing)", 'read.csv(file.path(MALE_DIR, "male_stats_plate_level.csv"))',
  "Fig S1C",     "Standardised differences calculated with and without generation 9",                'read.csv(file.path(MALE_DIR, "male_zscores_by_generation_window.csv"))',
  "Fig S2",      "MIP sequencing results per probe and sample",                                      "all_samples",
  "Fig S3A",     "Standardised differences in each replicate plate, per pathogen",                   "total_correlation_df_forplotting",
  "Fig S3B",     "Standardised differences of the control strains, per pool and pathogen",           "filtered_df_noMO",
  "Fig S4",      "Mini-PhenoMIP standardised differences in each replicate, per condition",          "supp4_data",
  "Fig S5",      "PhenoMIP and mini-PhenoMIP mean standardised differences, per condition",          "supp5_data",
  "Fig S6",      "Standardised differences of all wild isolates shown in the heatmap",               'dplyr::select(s6_significance, -FDR)',
  "Fig S6 tree", "Isotype phylogeny of the strains shown (Newick)",                                  "worm_species_newick",
  "Fig S7A",     "PCA loadings with strain metadata",                                                "pca_loadings_metadata",
  "Fig S8",      "Standardised differences with the sampling location of each strain",               "total_location_df_clean",
  "Fig S9",      "Standardised differences and genome divergence metrics per strain",                "data_supp9_divergence",
  "Fig S10A, S10C", "Per-marker GWA results for the scans with a significant QTL",                   "gwa_markers_s10",
  "Fig S10B, S10D", "Standardised difference and genotype of each strain at the peak markers",       "pxg_s10",
  "Fig S14",     "Embryo counts per worm, normalised to the OP50 control, wild isolates with F11D5.5 variants", "embryo_data[['Fig S14']]",
  "Fig S14 gravid", "Gravid worms out of worms scored, per strain and replicate, F11D5.5 isolates",   'gravid_sheet("wild isolates MYb114")',
  "Fig S18C",    "Embryo counts per worm, normalised to the OP50 control, EG4946 RILs on MYb395",    "embryo_data[['Fig S18C']]",
  "Fig S18C gravid", "Gravid worms out of worms scored, per strain and replicate, EG4946 RILs",       'gravid_sheet("EG4946 RILs")',
  "Fig S22A-C",  "Body area per worm, from the same FISH images as Figure 6",                         "body_size_all",
  "BSA panels",  "Where to find the per-site data behind every G' and allele-frequency panel",        "bsa_panel_note"
)

# ==============================================================================
# 2. S2 Data - statistical results, one sheet per panel
# ==============================================================================
s2_data <- tribble(
  ~panel,       ~description,                                                                         ~object,
  "Fig 1D",     "Replicate agreement per metric (R2) and Shapiro-Wilk normality",                     "r2_data_overall",
  "Fig 1D norm","Shapiro-Wilk normality (replicate values and regression residuals)",                 "normality_df_1d",
  "Fig 1E",     "PhenoMIP vs mini-PhenoMIP correlation (R, R2, rho, p)",                              "r2_data_1e",
  "Fig 1E norm","Shapiro-Wilk normality (mean values and regression residuals)",                      "normality_df_1e",
  "Fig 2A",     "Moderated t-tests of each strain and pathogen vs the uninfected control (limma, BH-adjusted)", "phenomip_significance",
  "Fig 2A summary", "Percentage of wild isolates with a significant effect, per pathogen and metric", "phenomip_sig_summary",
  "Fig 2A norm","Shapiro-Wilk normality of the standardised differences",                             "normality_2a",
  "Fig 3E",     "Descriptive statistics and binomial mixed model vs N2 (embryo, % gravid)",                 "stats_3e",
  "Fig 3E norm","Shapiro-Wilk normality per line and on ANOVA residuals",                             "normality_3e",
  "Fig 4E-F",   "Descriptive statistics and binomial mixed model vs N2 (embryo, % gravid, both pathogens)", "fig4e$stats",
  "Fig 4E-F norm", "Shapiro-Wilk normality per line and on ANOVA residuals",                          "fig4e$normality",
  "Fig 5C",     "Descriptive statistics and binomial mixed model vs ERT54 (embryo, % gravid)",              "fig5c$stats",
  "Fig 5C norm","Shapiro-Wilk normality per line and on ANOVA residuals",                             "fig5c$normality",
  "Fig 5D-E",   "Descriptive statistics and binomial mixed model vs N2 (embryo, % gravid)",                 "fig5de$stats",
  "Fig 5D-E norm", "Shapiro-Wilk normality per strain and on ANOVA residuals",                        "fig5de$normality",
  "Fig 6A-C",   "Descriptive statistics and Dunnett's test vs N2 (% body area with FISH signal)",     "stats_fig6",
  "Fig 6A-C norm", "Shapiro-Wilk normality per strain and on ANOVA residuals",                        "normality_fig6",
  "Fig S1A",    "Tests of male frequency between generations and between conditions",                 'read.csv(file.path(MALE_DIR, "male_stats_tests_generation.csv"))',
  "Fig S2",     "Shapiro-Wilk normality of the SNV/WT read ratio per strain",                         "normality_ratio_strain",
  "Fig S3A",    "Replicate agreement per pathogen (R2, Pearson r, Spearman rho, p)",                  "stats_supp3a",
  "Fig S3A norm", "Shapiro-Wilk normality (replicate values and regression residuals)",               "normality_supp3a",
  "Fig S4",     "Mini-PhenoMIP replicate agreement per condition",                                    "stats_supp4",
  "Fig S4 norm","Shapiro-Wilk normality (replicate values and regression residuals)",                 "normality_supp4",
  "Fig S5",     "PhenoMIP vs mini-PhenoMIP correlation per condition",                                "stats_supp5",
  "Fig S5 norm","Shapiro-Wilk normality (mean values and regression residuals)",                      "normality_supp5",
  "Fig S6",     "Moderated t-tests for every strain and pathogen (limma, BH-adjusted)",               "s6_significance",
  "Fig S6 norm","Shapiro-Wilk normality of the standardised differences",                             "normality_S6",
  "Fig S7B-C",  "Spearman correlations between pathogens (BH-adjusted)",                              "stats_s7_cor",
  "Fig S7D",    "Broad-sense heritability per pathogen and metric, with bootstrap confidence intervals", "h2_df_supp",
  "Fig S8",     "Kruskal-Wallis across locations, per pathogen and metric",                           "kw_s9",
  "Fig S8 Dunn","Dunn's test between locations (BH-adjusted with p.adjust)",                          "dunn_s9",
  "Fig S8 norm","Shapiro-Wilk normality per location (context only; the tests are rank-based)",       "normality_s9",
  "Fig S9",     "Correlations of standardised differences with divergence metrics (BH-adjusted)",     "stats_supp9_divergence",
  "Fig S10A, S10C", "All 20 GWA scans: peak, thresholds, permutation p-values and heritability",      "gwas_scans_s10",
  "Fig S14",    "Descriptive statistics and binomial mixed model vs N2 (embryo, % gravid)",                 "stats_s14",
  "Fig S14 norm", "Shapiro-Wilk normality per strain and on ANOVA residuals",                         "normality_s14",
  "Fig S18C",   "Descriptive statistics and binomial mixed model vs ERT54 (embryo, % gravid)",              "supp27c$stats",
  "Fig S18C norm", "Shapiro-Wilk normality per line and on ANOVA residuals",                          "supp27c$normality",
  "Fig S22A-C", "Descriptive statistics and Dunnett's test vs N2 (body area)",                        "stats_s22",
  "Fig S22A-C norm", "Shapiro-Wilk normality per strain and on ANOVA residuals",                      "normality_s22"
)

# ==============================================================================
# 3. S1-S9 Tables - reference tables
# ==============================================================================
# Each table is its own file; a table with more than one part gets more than one
# sheet, named in the `panel` column.
tables <- list(
  "S1_Table.xlsx" = list(
    title = "S1 Table. Caenorhabditis elegans wild isolates and control strains used in this study",
    manifest = tribble(
      ~panel,        ~description,                                                                    ~object,
      # Curated strain list, not the raw bench freezing plan: one row per strain
      # actually used here, with isotype, pool, sub-pool and analysis status.
      "Strains",     "Strains used, with CaeNDR isotype, pool and sub-pool assignment, and whether each was analysed", 'read.csv("S1_Table_strain_list.csv", fileEncoding = "UTF-8-BOM", check.names = FALSE)',
      "Geography",   "Sampling coordinates and location of each isolate (Figure 1A)",                  "coords")),

  "S2_Table.xlsx" = list(
    title = "S2 Table. Pseudomonas strains used in this study",
    manifest = tribble(
      ~panel,        ~description,                                                                    ~object,
      "Strains",     "Source, species assignment and genome accession of each bacterial strain",       'read.csv("pathogen_strains.csv")',
      "Species tree","Bacterial species tree shown in Figure 1B (Newick)",                             "tree_df")),

  "S3_Table.xlsx" = list(
    title = "S3 Table. Infection doses and bacterial mixing ratios",
    manifest = tribble(
      ~panel,        ~description,                                                                    ~object,
      "Doses",       "Doses and mixing ratios for the PhenoMIP, mini-PhenoMIP and BSA assays",         "infection_doses")),

  "S4_Table.xlsx" = list(
    title = "S4 Table. MIP probes",
    manifest = tribble(
      ~panel,        ~description,                                                                    ~object,
      "Probes",      "MIP probes designed for each strain, with position and arm sequences",           'read.delim("MIPs.info.june52023.txt")',
      "Correlations","Pairwise Spearman correlations between the probes of each strain",               "all_cor_long",
      "Removed",     "MIP probes excluded from the analysis, with the reason for each",                  "excluded_probes",
      "Low correlation", "Strains still below a mean rho of 0.70 after the probes above were removed",  "low_cor_strains")),

  "S5_Table.xlsx" = list(
    title = "S5 Table. Heritability and correlations between pathogen conditions",
    manifest = tribble(
      ~panel,        ~description,                                                                    ~object,
      "Heritability","Broad-sense heritability per pathogen and metric, with confidence intervals (Figure S7D)", "h2_df_supp",
      "Correlations","Pairwise Spearman correlations of standardised differences between pathogen conditions, BH-adjusted (Figure S7B-C: AUC in B, slope in C)", "stats_s7_cor")),

  "S6_Table.xlsx" = list(
    title = "S6 Table. GWA mapping results for all pathogen-trait combinations",
    manifest = tribble(
      ~panel,        ~description,                                                                    ~object,
      "Scans",       "All 20 scans: peak marker, -log10(p), thresholds, permutation p and heritability", "gwas_scans_s10",
      "QTL",         "QTL intervals at the experiment-wide permutation threshold",                     "gwas_qtl_s10",
      "Thresholds",  "Significance thresholds and the parameters of the permutation test",              "gwas_thresholds",
      "Trait values","The standardised differences mapped, one row per strain and trait",               "gwas_trait_values")),

  "S7_Table.xlsx" = list(
    title = "S7 Table. Bulk segregant analysis statistics for every population and dose",
    manifest = tribble(
      ~panel,          ~description,                                                                  ~object,
      "QTL regions",   "Significant regions (G', q < 0.01) for every population and dose",             "bsa_all_regions",
      "Large files",   "The two per-site tables are too large for Excel and are supplied as .csv.gz",  "bsa_large_files",
      "File index",    "Sites contributed by each population and dose, and the source file for each",   "bsa_file_index")),

  "S8_Table.xlsx" = list(
    title = "S8 Table. Genotype intervals of the recombinant inbred lines (VCF-kit HMM)",
    manifest = tribble(
      ~panel,        ~description,                                                                    ~object,
      "Intervals",   "Genotype blocks per line and chromosome, all four RIL sets",                     "ril_all_breakpoints")),

  "S9_Table.xlsx" = list(
    title = "S9 Table. Candidate genes and variants within the mapped intervals. Variant calls and annotations were downloaded from CaeNDR, which annotates variants with ANNOVAR.",
    manifest = tribble(
      ~panel,        ~description,                                                                    ~object,
      "Variants",    "Variants in C39B10.3 and F11D5.5 carried by the wild isolates tested here, downloaded from CaeNDR as ANNOVAR annotations. Reference table; not the source data for a figure panel", "candidate_variants"))
)

# ---- tables built by stacking objects the figure scripts already made ---------
# S7 Table: every BSA population and dose in one place
bsa_sources <- tribble(
  ~population, ~pathogen,  ~dose,   ~sites,            ~regions,
  "JU2610",    "MYb114",   "100%",  "ju2610_data",     "ju2610_qtl",
  "JU2610",    "MYb114",   "33%",   "ju2610_low_data", "ju2610_low_qtl",
  "ED3005",    "MYb114",   "100%",  "ed3005_data",     "ed3005_qtl",
  "ED3005",    "MYb114",   "33%",   "ed3005_low_data", "ed3005_low_qtl",
  "JU2522",    "PA14",     "50%",   "ju2522_data",     "ju2522_qtl",
  "JU2522",    "PA14",     "10%",   "ju2522_low_data", "ju2522_low_qtl",
  "WN2050",    "PA14",     "50%",   "wn2050_data",     "wn2050_qtl",
  "WN2050",    "PA14",     "10%",   "wn2050_low_data", "wn2050_low_qtl",
  "JU2250",    "MYb395",   "100%",  "ju2250_data",     "ju2250_qtl",
  "EG4946",    "MYb395",   "100%",  "EG4946_data",     "EG4946_qtl"
)

# Fetch an object by name, returning NULL (with a note) if it is absent or empty.
# An empty object is expected in places: at the 20x depth filter JU2250 has no
# significant G' region, so `ju2250_qtl` has no rows. Stacking a zero-row object
# used to fail with "arguments imply differing number of rows: 1, 0".
get_df <- function(nm, env = globalenv()) {
  if (length(nm) != 1 || is.na(nm)) return(NULL)
  if (!exists(nm, envir = env, inherits = TRUE)) {
    message("  stacking: object not found, skipped - ", nm); return(NULL)
  }
  d <- tibble::as_tibble(as.data.frame(get(nm, envir = env)))
  if (nrow(d) == 0) { message("  stacking: no rows, skipped - ", nm); return(NULL) }
  d
}

stack_objects <- function(src, column, labels) {
  rows <- which(!is.na(src[[column]]))
  bind_rows(lapply(rows, function(i) {
    d <- get_df(src[[column]][i])
    if (is.null(d)) return(NULL)
    bind_cols(src[rep(i, nrow(d)), labels, drop = FALSE], d)
  }))
}
bsa_all_sites   <- stack_objects(bsa_sources, "sites",   c("population", "pathogen", "dose"))
bsa_all_regions <- stack_objects(bsa_sources, "regions", c("population", "pathogen", "dose"))

# stack a set of named objects, adding one label column
stack_named <- function(objects, label) {
  bind_rows(lapply(names(objects), function(p) {
    d <- get_df(objects[[p]])
    if (is.null(d)) return(NULL)
    mutate(d, "{label}" := p, .before = 1)
  }))
}

# allele depths (the inputs behind Supp. Figs. S13, S16 and S19)
depth_objects <- c(JU2610 = "raw_s21_ju2610", ED3005 = "raw_s21_ed3005",
                   JU2522 = "raw_s24_ju2522", WN2050 = "raw_s24_wn2050",
                   JU2250 = "raw_s28_ju2250", EG4946 = "raw_s28_eg4946")
bsa_all_depths <- stack_named(depth_objects, "population")

# ---- the two per-site tables are past Excel's 1,048,576-row limit ------------
# They are machine-readable data rather than something anyone reads in a
# spreadsheet, so they go out as gzip-compressed CSV beside the workbooks and
# the S7 Table gets a sheet pointing at them. read.csv() and readr::read_csv()
# both open a .csv.gz directly, no unzipping needed.
EXCEL_ROW_LIMIT <- 1048576L
# The G' table is ~1.26 million rows and gzips to over 100 MB, which GitHub
# refuses, so it is written one file per population. Each file keeps the same
# columns, so rbind()ing them reproduces the whole table.
big_tables <- c(
  setNames(
    lapply(sort(unique(bsa_all_sites$population)), function(p)
      list(d = dplyr::filter(bsa_all_sites, population == p),
           what = paste0("G' and delta(SNP-index) at every site, ", p,
                         " (all doses of this population)"))),
    paste0("S7_Data_Gprime_", sort(unique(bsa_all_sites$population)), ".csv.gz")),
  list("S7_Data_allele_depths.csv.gz" =
         list(d = bsa_all_depths,
              what = "REF and ALT read depths per sample at every site"))
)
bsa_large_files <- tibble(
  file        = names(big_tables),
  description = vapply(big_tables, `[[`, character(1), "what"),
  rows        = vapply(big_tables, function(x) nrow(x$d), integer(1)),
  columns     = vapply(big_tables, function(x) ncol(x$d), integer(1)),
  size_MB     = NA_real_,
  location    = DATA_LOCATION
)

# Fills in size_MB once the files are on disk, so the S7 sheet reports real sizes.
write_big_tables <- function() {
  sizes <- vapply(names(big_tables), function(f) {
    readr::write_csv(big_tables[[f]]$d, f)
    message("Wrote ", f, " (", format(nrow(big_tables[[f]]$d), big.mark = ","),
            " rows, ", round(file.size(f) / 1e6, 1), " MB)")
    file.size(f) / 1e6
  }, numeric(1))
  bsa_large_files$size_MB <<- round(sizes, 1)
  invisible(bsa_large_files)
}

# ---- where each population's numbers came from -------------------------------
# One row per population and dose: how many sites it contributed, and the file in
# the repository that BSA_all_populations.R read to produce them.
bsa_file_index <- bsa_sources %>%
  dplyr::select(population, pathogen, dose) %>%
  distinct() %>%
  left_join(bsa_all_sites %>% count(population, pathogen, dose, name = "sites"),
            by = c("population", "pathogen", "dose")) %>%
  mutate(
    allele_depth_file = file.path("BSA_results", population,
                                  paste0(population, "_allele_depths.tsv")),
    gprime_file       = paste0("S7_Data_Gprime_", population, ".csv.gz"),
    depth_file        = "S7_Data_allele_depths.csv.gz"
  )

# ---- GWA: thresholds and the trait values that were mapped -------------------
# Straight from the mapping pipeline, so the table cannot drift from the run.
GWAS_DIR <- "gwas/gwas_perm"

gwas_thresholds <- local({
  th  <- read.delim(file.path(GWAS_DIR, "results", "thresholds.tsv"))
  key <- jsonlite::fromJSON(file.path(GWAS_DIR, "results", "key_numbers.json"))
  bind_rows(
    th %>% transmute(quantity = threshold, value = as.character(signif(neg_log10_p, 6)),
                     units = "-log10(p)", note = definition),
    tibble(
      quantity = c("strains", "markers", "scans", "permutations",
                   "experiment-wide permutation threshold",
                   "any scan crossing the single-scan threshold under the null"),
      value = as.character(c(key$n_strains, key$n_markers, key$n_scans, key$n_permutations,
                             "per scan; see the Scans sheet",
                             signif(key$prob_any_scan_crosses_single_scan_threshold_under_null, 3))),
      units = c("", "", "", "", "-log10(p)", "probability"),
      note = c("wild isolates with a phenotype", "after filtering",
               "5 pathogens x 2 metrics x 2 models", "min-P across all 20 scans",
               "the 5% point of the permuted min-P distribution",
               "why a single-scan threshold is not used here")))
})

# One row per strain and trait: the phenotypes handed to GCTA.
gwas_trait_values <- local({
  files <- list.files(file.path(GWAS_DIR, "traits"), pattern = "\\.tsv$", full.names = TRUE)
  if (length(files) == 0) stop("No trait files in ", file.path(GWAS_DIR, "traits"))
  bind_rows(lapply(files, function(f) {
    d <- read.delim(f, header = FALSE, stringsAsFactors = FALSE)
    tibble(trait = sub("\\.tsv$", "", basename(f)), strain = d[[2]], value = d[[3]])
  })) %>% arrange(trait, strain)
})

# Every G' / delta(SNP-index) panel draws on the same per-site tables, which are
# supplied once in S7 Table rather than repeated per panel. This note goes in
# S1 Data so a reader looking for those panels is sent to the right place.
bsa_panel_note <- tibble(
  data     = c("G' and delta(SNP-index) at every site",
               "REF and ALT read depths per sample at every site",
               "Significant G' regions (q < 0.01)"),
  panels   = "All bulk segregant panels, every population and dose",
  location = c("S7_Data_Gprime_<population>.csv.gz (one file per population)",
               "S7_Data_allele_depths.csv.gz",
               "S7 Table, sheet 'QTL regions'"),
  listed_in = "S7 Table, sheets 'Large files' and 'File index'"
)


# S8 Table: every RIL set's genotype blocks.
# The four objects come from different scripts and do not share a schema: two
# carry `sample`/`gt`/`index`, one carries `strain`/`genotype`, and the sample
# names are raw alignment file names in two of them. Stacked as they stand, the
# table has columns that are blank for three crosses out of four and cells such
# as "JYIS8_S31_L001.sorted.bam". This puts them on one schema first.
ril_objects <- c(JU2610 = "JU2610_breakpoints", JU2522 = "df_geno_JU2522",
                 JU2250 = "JU2250_breakpoints", EG4946 = "data_s18c_breakpoints")

clean_sample <- function(x) sub("_S[0-9]+_L[0-9]+\\.sorted\\.bam$", "", as.character(x))

ril_all_breakpoints <- stack_named(ril_objects, "cross") %>%
  mutate(
    line     = clean_sample(dplyr::coalesce(as.character(.data$sample),
                                            as.character(.data$strain))),
    genotype = clean_sample(dplyr::coalesce(as.character(.data$genotype),
                                            as.character(.data$gt_name)))
  ) %>%
  dplyr::select(cross, line, chrom, start, end, genotype,
                supporting_sites, sites, DP, switches) %>%
  arrange(cross, line, chrom, start)

# ==============================================================================
# 4. Writing
# ==============================================================================
# ------------------------------------------------------------------------------
# "z-score" -> "standardised difference", in the workbooks only
# ------------------------------------------------------------------------------
# The analysis scripts keep their own variable names; this renames only what a
# reader sees, in every column heading and every character column of every sheet.
# Columns listed in SCORE_KEEP are left alone because their values are
# identifiers (file names), not labels.
SCORE_KEEP <- c("file", "filename", "path", "gprime_file", "depth_file",
                "allele_depth_file")

# Checked first, on the whole string (case-insensitive). Add to this list rather
# than relying on the general rule when you want particular wording.
SCORE_EXACT <- c(
  "zscore"                    = "standardised difference",
  "z_score"                   = "standardised difference",
  "z-score"                   = "standardised difference",
  "z score"                   = "standardised difference",
  "modified z-score"          = "standardised difference",
  "modified_zscore"           = "standardised difference",
  "zscore_difference"         = "standardised difference",
  "z_score_difference"        = "standardised difference",
  "z_score_value"             = "standardised difference",
  "auc_zscore"                = "standardised AUC difference",
  "avg_auc_zscore"            = "standardised AUC difference",
  "auc_z_score"               = "standardised AUC difference",
  "slope_zscore"              = "standardised slope difference",
  "avg_slope_zscore"          = "standardised slope difference",
  "regression_zscore"         = "standardised slope difference",
  "regression_avg_zscore"     = "standardised slope difference"
)

Z_PATTERN   <- "z[-_. ]?scores?"
score_log   <- new.env(parent = emptyenv()); score_log$seen <- character(0)

relabel_one <- function(x) {
  if (is.na(x)) return(x)
  key <- tolower(trimws(x))
  if (!grepl(Z_PATTERN, key)) return(x)
  if (grepl("\\.(gwa|tsv|csv|txt|rds|gz)$", key)) return(x)   # a file name

  out <- if (key %in% names(SCORE_EXACT)) {
    unname(SCORE_EXACT[key])
  } else if (grepl("auc", key)) {
    gsub(Z_PATTERN, "standardised AUC difference",
         gsub("auc[-_. ]*", "", x, ignore.case = TRUE), ignore.case = TRUE)
  } else if (grepl("slope|regression", key)) {
    gsub(Z_PATTERN, "standardised slope difference",
         gsub("(slope|regression)[-_. ]*", "", x, ignore.case = TRUE), ignore.case = TRUE)
  } else {
    gsub(Z_PATTERN, "standardised difference", x, ignore.case = TRUE)
  }
  # tidy up what the substitution leaves behind
  out <- gsub("[_.]+", " ", out)
  out <- gsub("\\(\\s*\\)", "", out)                       # "(AUC)" emptied out
  out <- gsub("difference(s?) difference", "difference\\1", out, ignore.case = TRUE)
  out <- trimws(gsub("  +", " ", out))
  score_log$seen <- union(score_log$seen, paste0(x, "  ->  ", out))
  out
}
relabel_vec <- function(v) vapply(as.character(v), relabel_one, character(1), USE.NAMES = FALSE)

relabel_scores <- function(d) {
  names(d) <- relabel_vec(names(d))
  for (cl in names(d)) {
    if (tolower(cl) %in% SCORE_KEEP) next
    if (is.factor(d[[cl]])) d[[cl]] <- as.character(d[[cl]])
    if (is.character(d[[cl]])) d[[cl]] <- relabel_vec(d[[cl]])
  }
  d
}

# A p-value column that underflows prints as exactly 0, which is not a p-value.
# Those cells become "< 2.2e-16" (the smallest difference R can represent near 1);
# every other value is left untouched.
P_COLUMN <- "^p$|p[-_. ]?val|p[-_. ]?adj|^p_|_p$|pval"
fix_zero_p <- function(d) {
  for (cl in names(d)) {
    if (!grepl(P_COLUMN, cl, ignore.case = TRUE)) next
    if (!is.numeric(d[[cl]])) next
    z <- !is.na(d[[cl]]) & d[[cl]] == 0
    if (any(z)) {
      d[[cl]] <- as.character(signif(d[[cl]], 6))
      d[[cl]][z] <- "< 2.2e-16"
      message("  ", sum(z), " p-value(s) of exactly 0 in column '", cl,
              "' written as '< 2.2e-16'")
    }
  }
  d
}

# A CSV saved as Latin-1 (an accented name such as "Felix" typed in Excel) carries
# bytes that are not valid UTF-8. The regular expressions below then fail with
# "input string 1 is invalid UTF-8", part-way through writing the workbooks.
# Converting here fixes every sheet rather than one input file at a time.
to_utf8 <- function(d) {
  names(d) <- iconv(names(d), from = "latin1", to = "UTF-8", sub = "?")
  for (cl in names(d)) {
    if (is.factor(d[[cl]])) d[[cl]] <- as.character(d[[cl]])
    if (!is.character(d[[cl]])) next
    v <- d[[cl]]
    bad <- !is.na(v) & !validUTF8(v)
    if (any(bad)) {
      v[bad] <- iconv(v[bad], from = "latin1", to = "UTF-8", sub = "?")
      message("  ", sum(bad), " value(s) in column '", cl,
              "' were not valid UTF-8 and were converted from Latin-1")
    }
    d[[cl]] <- v
  }
  d
}

as_sheet <- function(x) {
  if (is.matrix(x)) x <- tibble::rownames_to_column(as.data.frame(x), "condition")
  fix_zero_p(relabel_scores(to_utf8(as.data.frame(x))))
}

evaluate_manifest <- function(manifest, env = globalenv()) {
  lapply(manifest$object, function(expr)
    tryCatch(eval(parse(text = expr), envir = env), error = function(e) NULL))
}

# Check every manifest before writing anything, and report all problems at once
check_all <- function(all_manifests) {
  missing <- bind_rows(lapply(names(all_manifests), function(f) {
    m   <- all_manifests[[f]]
    bad <- vapply(evaluate_manifest(m), is.null, logical(1))
    if (!any(bad)) return(NULL)
    tibble(file = f, panel = m$panel[bad], object = m$object[bad])
  }))
  if (nrow(missing) > 0) {
    print(as.data.frame(missing), row.names = FALSE)
    stop(nrow(missing), " object(s) could not be found (listed above). Source the script that ",
         "creates each one, or correct the name in the manifest.")
  }
  message("All objects found.")
}

write_workbook <- function(manifest, file, title, env = globalenv()) {
  values <- lapply(evaluate_manifest(manifest, env), as_sheet)
  sheets <- manifest$panel
  if (any(nchar(sheets) > 31)) stop("Sheet names over Excel's 31-character limit: ",
                                    paste(sheets[nchar(sheets) > 31], collapse = ", "))
  if (anyDuplicated(sheets)) stop("Duplicate sheet names: ",
                                  paste(unique(sheets[duplicated(sheets)]), collapse = ", "))
  too_big <- sheets[vapply(values, nrow, integer(1)) >= EXCEL_ROW_LIMIT]
  if (length(too_big) > 0)
    stop("Over Excel's row limit (", format(EXCEL_ROW_LIMIT, big.mark = ","), " rows): ",
         paste(too_big, collapse = ", "),
         ". Move the sheet to `big_tables` so it is written as .csv.gz instead.")

  wb <- createWorkbook()
  addWorksheet(wb, "Contents")
  toc <- tibble(Panel = sheets, Description = manifest$description,
                Rows = vapply(values, nrow, integer(1)),
                Columns = vapply(values, ncol, integer(1)))
  writeData(wb, "Contents", title, startRow = 1, startCol = 1)
  # S1/S2 Data are organised by figure panel; the S1-S9 Tables are not, so the
  # Contents line is chosen from the title rather than hard-coded.
  intro <- if (grepl("^S[12] Data", title))
    "Each sheet holds the data for one figure panel. Click a panel to go to its sheet."
  else
    "Click a sheet name to go to it."
  writeData(wb, "Contents", intro, startRow = 2, startCol = 1)
  addStyle(wb, "Contents", createStyle(textDecoration = "bold", fontSize = 13), rows = 1, cols = 1)
  writeData(wb, "Contents", toc, startRow = 4,
            headerStyle = createStyle(textDecoration = "bold", border = "bottom", fgFill = "#DDEBF7"))
  for (i in seq_along(sheets)) {
    writeFormula(wb, "Contents", startCol = 1, startRow = 4 + i,
                 x = makeHyperlinkString(sheet = sheets[i], row = 1, col = 1, text = sheets[i]))
  }
  setColWidths(wb, "Contents", cols = 1:4, widths = c(20, 78, 10, 10))
  addStyle(wb, "Contents", createStyle(wrapText = TRUE, valign = "top"),
           rows = 4 + seq_along(sheets), cols = 2, gridExpand = TRUE)
  freezePane(wb, "Contents", firstActiveRow = 5)

  for (i in seq_along(sheets)) {
    addWorksheet(wb, sheets[i])
    writeData(wb, sheets[i], values[[i]], headerStyle = createStyle(textDecoration = "bold"))
    freezePane(wb, sheets[i], firstRow = TRUE)
  }
  saveWorkbook(wb, file, overwrite = TRUE)
  message("Wrote ", file, " (", length(sheets), " sheets + Contents)")
  invisible(toc)
}

all_manifests <- c(list("S1_Data.xlsx" = s1_data, "S2_Data.xlsx" = s2_data),
                   setNames(lapply(tables, `[[`, "manifest"), names(tables)))
check_all(all_manifests)

write_big_tables()   # before the workbooks: the S7 sheet reports the file sizes
write_workbook(s1_data, "S1_Data.xlsx", "S1 Data. Experimental data for every figure panel")
write_workbook(s2_data, "S2_Data.xlsx", "S2 Data. Statistical results for every figure panel")
for (f in names(tables)) write_workbook(tables[[f]]$manifest, f, tables[[f]]$title)

# Every relabelling made in the workbooks, so the wording can be checked at a
# glance. Anything listed here that reads awkwardly should get its own entry in
# SCORE_EXACT above.
if (length(score_log$seen) > 0) {
  message("\nRelabelled in the workbooks (", length(score_log$seen), " distinct):")
  for (x in sort(score_log$seen)) message("  ", x)
} else {
  message("\nNo 'z-score' wording found in any sheet.")
}

# Consistency check between the raw worm counts and the values the figures plot
message("Checking recomputed replicate means against the figure inputs:")
check_against_figure(embryo_data[["Fig 5C"]],   "JU2250_RILs_avg_embryos.csv",      "Fig 5C")
check_against_figure(embryo_data[["Fig 3E"]],   "JU2610_RILs_M114_avg_embryos.csv", "Fig 3E")
check_against_figure(embryo_data[["Fig 4E-F"]], "JU2522_RILs_PA14_avg_embryos.csv",     "Fig 4E", "P. aeruginosa PA14")
check_against_figure(embryo_data[["Fig 4E-F"]], "JU2522_RILs_specificity_embryos.csv", "Fig 4F", "P. poae MYb114")
check_against_figure(embryo_data[["Fig 5D"]],   "m395_wild_isolates_embryos.csv",   "Fig 5D")
check_against_figure(embryo_data[["Fig S18C"]], "EG4946_RILs_avg_embryos.csv",      "Fig S18C")
