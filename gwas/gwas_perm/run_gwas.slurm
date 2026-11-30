#!/bin/bash
#SBATCH --job-name=gwas_perm
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=gwas_perm_%j.out
# GWA mapping (CaeNDR's GCTA commands) for the 10 traits x 2 models, with 10,000 permutations
# shuffling phenotypes across strains (all traits together). QTL = experiment-wide permutation p < 0.05.
# Submit from the code folder:  sbatch run_gwas.slurm
set -euo pipefail

W=/home/yinchen/scratch/gwas_perm                                  # working folder (this code)
export PHENO_DIR=$W/non_divergent_nemascan_input                   # trait files from the master script
export GENOTYPE_MATRIX=$W/M114_genotype_matrix.tsv                 # CaeNDR genotype matrix (102 strains)
export NEMASCAN_AGGREGATE=$W/nemascan-nf/modules/local/aggregate_mappings/resources/usr/bin/aggregate_mappings.py
export INDEPENDENT_TESTS=11332                                     # from the CaeNDR report (reference lines only)
export N_PERM=10000
export GCTA_THREADS=2          # GCTA 1.94.1 can segfault building a GRM with --thread-num 1
export GCTA=gcta64                                                 # from the gcta/1.94.1 module
export PLINK=plink2            # PLINK 2 module on nibi
export PLINK_V2=1             # use --pedmap instead of --file
export PYTHON=python

module load StdEnv/2023 gcc/12.3 gcta/1.94.1 plink/2.00a5.8 python/3.11 scipy-stack

cd "$W"
echo "Trait files: $(ls $PHENO_DIR/*/*_zscore_nemascan_input.tsv | wc -l) (expect 10)"
$GCTA --version 2>&1 | head -3 || true
./run_mapping.sh
echo "Done. Results in $W/results, figures in $W/figures"
