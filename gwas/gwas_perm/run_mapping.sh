#!/usr/bin/env bash
# GWA mapping + correction for the 20 scans (10 traits x 2 models). Phenotypes come from your own scripts.
#
#   PHENO_DIR=/path/to/non_divergent_nemascan_input ./run_mapping.sh
#
# Optional environment variables (defaults in brackets):
#   GENOTYPE_MATRIX     CaeNDR genotype matrix for the mapped strains [../pseudomonas-phenomip/gwas/M114_genotype_matrix.tsv]
#   NEMASCAN_AGGREGATE  NemaScan's QTL caller [../nemascan-nf/modules/local/aggregate_mappings/resources/usr/bin/aggregate_mappings.py]
#                       (git clone https://github.com/AndersenLab/nemascan-nf && git checkout 2593ae0)
#   INDEPENDENT_TESTS   CaeNDR's "independent tests" from the NemaScan report [11332]
#   N_PERM              number of permutations [2350]
#   GCTA, PLINK, PYTHON executables [gcta64, plink, python3]   (GCTA 1.94.1, PLINK 1.9; Python needs numpy scipy pandas matplotlib)
set -euo pipefail
: "${PHENO_DIR:?set PHENO_DIR to the folder with the NemaScan trait input files}"
export GENOTYPE_MATRIX=${GENOTYPE_MATRIX:-../pseudomonas-phenomip/gwas/M114_genotype_matrix.tsv}
export GCTA=${GCTA:-gcta64}
PLINK=${PLINK:-plink}; PY=${PYTHON:-python3}; N_PERM=${N_PERM:-2350}

mkdir -p geno                                              # 1. PLINK files from the genotype matrix
$PY 01_make_plink.py "$GENOTYPE_MATRIX" geno/tmp
# PLINK 2 renamed --file to --pedmap (same .ped/.map input, same .bed output); PLINK_V2=1 uses it.
if [ "${PLINK_V2:-0}" = "1" ]; then
  $PLINK --pedmap geno/tmp --make-bed --allow-extra-chr --out geno/gwa > geno/plink.stdout
else
  $PLINK --file geno/tmp --make-bed --allow-extra-chr --out geno/gwa > geno/plink.stdout
fi
rm -f geno/tmp.ped geno/tmp.map

./02_run_gcta.sh "$PHENO_DIR"                              # 2. mapping, as CaeNDR does it
$PY 03_permutations.py 0 "$N_PERM"                         # 3. permutations
$PY 04_analyze.py                                          # 4. thresholds, p-values, QTL intervals -> results/
$PY 05_figures.py                                          # 5. figures -> figures/
