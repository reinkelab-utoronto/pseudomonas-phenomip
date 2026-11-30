# Bacteria GWA: mapping and correction for multiple scans

Mapping only. Phenotypes come from your own scripts; this code starts from the NemaScan trait input files.

## What it does
1. `01_make_plink.py`   PLINK files from the CaeNDR genotype matrix.
2. `02_run_gcta.sh`     Mapping exactly as CaeNDR runs it (GCTA 1.94.1, commands from nemascan-nf 2593ae0):
                        every trait under the LOCO and the inbred model. 10 traits x 2 models = 20 scans.
3. `03_permutations.py` Permutation null: phenotypes shuffled across strains, all traits together, both
                        models re-run on every shuffled data set.
4. `04_analyze.py`      Single-scan threshold, Bonferroni for the 20 scans, per-scan and experiment-wide
                        permutation p-values, QTL intervals from NemaScan's own caller.
5. `05_figures.py`      Concise main figure and Manhattan plots of all 20 scans.

`lmm_fast.py` is the numpy re-implementation of the two GCTA analyses that makes the permutations fast;
`validate_against_gcta.py` checks it against GCTA. `common.py` holds paths, trait names and settings.

## Decision rule
A peak is reported as a QTL when it passes both the experiment-wide permutation test (p < 0.05) and
Bonferroni for all 20 scans on CaeNDR's single-scan threshold (`reported_as_QTL` in `results/scan_summary.tsv`).

## Run
```
PHENO_DIR=/path/to/non_divergent_nemascan_input ./run_mapping.sh
```
`run_mapping.sh` lists the optional settings (genotype matrix, NemaScan caller, number of permutations,
executables). Expected input: `<PHENO_DIR>/<COND>/Pheno6_<COND>_all_pools_avg_{auc,regression}_zscore_nemascan_input.tsv`
for COND in PA PV M395 M114 M117. The permutations take about 0.2 s each on one core and can be run in
chunks: `python3 03_permutations.py 0 1000`, `python3 03_permutations.py 1000 1350`, ...

## Output
`gcta_out/*.gwa` GCTA results per scan (same format as CaeNDR's) · `results/scan_summary.tsv` one row per scan ·
`results/qtl_calls.tsv` QTL intervals · `results/thresholds.tsv` · `figures/`
