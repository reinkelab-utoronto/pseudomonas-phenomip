# run_supp_fig1.R  -  builds Supp. Fig. S1 (male frequency) and its tables.
# Called from pheno6_bac_v3.R in a separate R session (system2), because these scripts load
# data.table, which would mask dplyr functions for the scripts that run after them.
# Needs, in the project folder: pheno8_percent_males.csv, final_freezing_plan.csv, mip_results/
# and the upstream/ GC abundance tables. Tables go to male_analysis/; the figure is supp_fig1.pdf.
source("figure_style.R")         # figure size, fonts and save_figure(); this runs in its own R session
save_exploratory_figs <- FALSE   # TRUE also writes Aaron's exploratory male_fig2-6 to male_analysis/

# Warn if this is being run inside a session that has already loaded packages which mask
# data.table or dplyr functions; run it with system2("Rscript", "run_supp_fig1.R") instead.
masking <- intersect(c("package:plyr", "package:reshape2"), search())
if (length(masking)) warning("Run this in a fresh R session: ", paste(masking, collapse = ", "),
                             " mask functions these scripts use.")
source("male_02_sequencing.R")
source("male_03_generation_sensitivity.R")
source("male_05_statistics.R")
source("supp_fig1.R")
