# Installs the R packages used by this repository.
# Run once before running the pipeline:  source("00_install_packages.R")

cran_pkgs <- c("ape", "broom", "cluster", "cowplot", "data.table",
               "DescTools", "dplyr", "dunn.test", "e1071", "fitdistrplus", "FSA", "ggbeeswarm",
               "ggdendro", "ggplot2", "ggpubr", "ggrepel", "gplots", "jsonlite", "lme4",
               "mvtnorm", "nortest", "openxlsx", "patchwork", "pdftools", "pheatmap", "plyr", "png", "pracma", "purrr",
               "readr", "reshape2", "rnaturalearth", "rnaturalearthdata", "rstatix", "scales",
               "sf", "slider", "stringr", "systemfonts", "tibble", "tidyr", "tidyverse", "writexl",
               "BiocManager", "remotes")

missing <- setdiff(cran_pkgs, rownames(installed.packages()))
if (length(missing) > 0) install.packages(missing, repos = "https://cloud.r-project.org")

# Bioconductor
#   ggtree  - phylogenies in Figures 1 and 2 and Supp. Fig. S6
#   limma   - moderated t-tests in significance_limma.R
for (p in c("ggtree", "limma"))
  if (!requireNamespace(p, quietly = TRUE)) BiocManager::install(p, update = FALSE)

# GitHub
if (!requireNamespace("QTLseqr", quietly = TRUE)) remotes::install_github("bmansfeld/QTLseqr")

# High-resolution map data used by worldmapv2.R (rnaturalearth scale = "large")
if (!requireNamespace("rnaturalearthhires", quietly = TRUE))
  install.packages("rnaturalearthhires", repos = "https://ropensci.r-universe.dev")

# Report anything that still failed to install
all_pkgs <- c(setdiff(cran_pkgs, c("BiocManager", "remotes")),
              "ggtree", "limma", "QTLseqr", "rnaturalearthhires")
failed <- all_pkgs[!vapply(all_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(failed) > 0) {
  stop("These packages could not be installed: ", paste(failed, collapse = ", "))
}
message("All packages installed.")
