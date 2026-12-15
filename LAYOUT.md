# Repository layout

This file lists every script and input file in the repository and where it lives. Everything else in
the folder after a run is output, written by the scripts. `.gitignore` keeps outputs out of the
repository: it ignores everything except the files listed here, plus the published figures in
`figures/` and the supplementary data files.

## Root (working directory for `pheno6_bac_v3.R`)

### Scripts (61)

| Group | Scripts |
|---|---|
| Setup | `00_install_packages.R` (run once) |
| Master | `pheno6_bac_v3.R` |
| BSA analysis | `BSA_all_populations.R` (run before the master; see below) |
| Abundance tables | `MIP.gc.abundance.R` (used by the setup scripts in `upstream/` and `minipheno/`) |
| Shared helpers | `figure_style.R` (figure size, fonts, `save_figure()`), `significance_limma.R` (moderated *t*-tests per strain and pathogen), `making_zscores.R` (median-centring and standardised differences) |
| PCA, clustering and maps | `bac_PCA_all.R`, `pheno6_controls_correlation.R`, `pheno6_bac_auc_heatmap_dendro.R`, `pheno6_bac_regression_heatmap_dendro.R`, `auc_hclust.R`, `regression_hclust.R`, `worldmapv2.R` |
| Exploratory, not in the paper | `bac_PCA_bycondition.R`, `bac_PCA_bycluster.R`, `bac_PCA_bycluster_mean.R`, `pheno6_bac_PC1_heatmap_dendro.R`, `auc_heritability_input.R`, `slope_heritability_input.R`, `genetic_distance_zscorediff_auc.R`, `genetic_distance_zscorediff_regression.R`, `genetic_distance_PC1diff.R` |
| Males (Supp. Fig. S1) | `run_supp_fig1.R`, `male_00_common.R`, `male_02_sequencing.R`, `male_03_generation_sensitivity.R`, `male_05_statistics.R` |
| Embryo and gravid normalisation | `make_avg_embryos.R`, `make_gravid_files.R` |
| Statistics for embryo number and % gravid | `binomial_model.R`, `binomial_model_panels.R` (binomial mixed models; sourced by Figs. 3, 4, 5 and Supp. Figs. S14, S18) |
| BSA odds ratios | `bsa_window_or.R` (1-Mb sliding-window log₁₀ odds ratios; sourced by Supp. Figs. S13, S16, S19) |
| Figure collection | `make_figure_pngs.R` (writes `figures/pdf/` and `figures/png/`) |
| Main figures | `main_figure1.R` … `main_figure6.R` |
| Supplementary figures | `supp_fig1.R`, `supp_fig2.R`, `supp_fig3.R`, `supp_fig4_reordered.R`, `supp_fig5_reordered.R`, `supp_fig6_reodered.R`, `supp_fig7_reordered.R`, `supp_fig8_reordered.R`, `supp_fig9_reordered.R`, `supp_fig10.R`, `supp_fig12_reordered.R`, `supp_fig13_reordered.R`, `supp_fig14.R`, `supp_fig15.R`, `supp_fig16_reordered.R`, `supp_fig17.R`, `supp_fig18_reordered.R`, `supp_fig19_reordered.R`, `supp_fig20.R`, `supp_fig22.R` |
| Supplementary data | `supp_data.R` |

Script names must stay exactly as they are (including `supp_fig6_reodered.R`), because the master
script calls them by name. Supplementary figure scripts are named for the figure they make: there is
no `supp_fig11.R`, `supp_fig21.R` or `supp_fig23.R`–`supp_fig25.R`, because those figures are a
BioRender schematic and microscopy images.

The scripts in the "exploratory" row are commented out in `pheno6_bac_v3.R` with a `#v3#` prefix.
They are kept so the full set of analyses can be restored, but nothing in the paper depends on them.

### Input files (45)

| Data | Files |
|---|---|
| Pooling plan and strain lists | `final_freezing_plan.csv`, `good_strains.csv`, `strains_analysed.csv` |
| Strain metadata and trees | `20231213_c_elegans_strain_data.csv`, `wild_isolate_variants.csv`, `swept_fraction_by_strain.csv`, `WI.20231213.hard-filter.isotype.min4.tree`, `SpeciesTree_rooted copy.tree` |
| Bacterial strains | `pathogen_strains.csv` |
| MIP probe design | `MIPs.info.june52023.txt` |
| % males | `pheno8_percent_males.csv` |
| RIL phenotypes and genotypes | `JU2610_RILs_M114_avg_embryos.csv`, `JU2610_RILs_M114_gravid.csv`, `JU2610_RILs_joint.filtered.tsv`, `JU2522_RILs_PA14_avg_embryos.csv`, `JU2522_RILs_PA14_gravid.csv`, `JU2522_RILs_specificity_embryos.csv`, `JU2522_RILs_specificity_gravid.csv`, `JU2522_RILs_joint.filtered.tsv`, `JU2250_RILs_avg_embryos.csv`, `JU2250_RILs_gravid.csv`, `JU2250_RILs_joint.filtered.tsv`, `EG4946_RILs_avg_embryos.csv`, `EG4946_RILs_gravid.csv`, `EG4946_RILs_joint.filtered.tsv` |
| Wild-isolate phenotypes | `JU2610_wild_isolates_canddiategenetest_avg_embryo.csv`, `JU2610_wild_isolates_canddiategenetest_gravid.csv`, `m395_wild_isolates_embryos.csv`, `m395_wild_isolates_gravid.csv` |
| Candidate-gene variants | `c_elegans_annovar_X_10444136-10444674_sva_C39B10.3.csv`, `c_elegans_annovar_X_3302070-3304031_sva_F11D5.5.csv` |
| FISH measurements | `M114_FISH_area.csv`, `M114_FISH_body.csv`, `M395_FISH_area.csv`, `M395_FISH_body.csv`, `PA14_FISH_area.csv`, `PA14_FISH_body.csv` |
| Raw per-replicate gravid counts | `percent_gravid_raw.xlsx` (worms scored and worms gravid per replicate; read by `make_gravid_files.R` and `supp_data.R`) |
| Raw per-worm counts | `JU2250_RILs_embryo_raw_data_reordered.csv`, `EG4946_RILs_embryo_raw_data_reordered.csv`, `fig3E_JU2610_RILs_embryo_raw_data_reordered.csv`, `fig4EF_JU2522_RILs_embryo_raw_data_reordered.csv`, `fig5DE_M395_wild_isolates_raw_data_reordered.csv`, `figS14_M114_wild_isolates_embryos_raw_data_reordered.csv`, `fig6S22_FISH_raw_data_reordered.csv` |

The `*_avg_embryos.csv` files are regenerated from the raw per-worm counts by `make_avg_embryos.R`,
and the `*_gravid.csv` files from `percent_gravid_raw.xlsx` by `make_gravid_files.R`; both write only
when `OVERWRITE` is TRUE and otherwise leave a `*_regenerated.csv` copy for checking. The raw files
are also read directly by `supp_data.R`, which writes the individual worm measurements into
`S1_Data.xlsx`.

## `BSA_results/`

| File | Role |
|---|---|
| `BSA_all.slurm` | cluster script (SLURM array, one task per population): reads → fastp → BWA-MEM → Picard MarkDuplicates → bcftools mpileup/call/filter → allele depths |
| `<POP>/<POP>_allele_depths.tsv` | CHROM, POS and per-sample allele depths (no header); read by `supp_fig13_reordered.R`, `supp_fig16_reordered.R` and `supp_fig19_reordered.R` |
| `<POP>/<POP>_allele_depths_columns.tsv` | the same with REF, ALT and a header of sample names; read by `BSA_all_populations.R` |
| `<POP>/<POP>_samples.txt`, `<POP>/<POP>_versions.txt` | sample order of the allele-depth columns, and the tool versions used |

`<POP>` is JU2610, ED3005, JU2522, WN2050, JU2250 or EG4946. The `*_BSA_results.tar.gz` archives from the cluster are not included.

`BSA_all_populations.R` (run from the project folder) reads these files and writes, to the project folder, the
QTLseqr tables used by the figure scripts (`<POP>_<comparison>.tsv` and `<POP>_<comparison>_results.csv`),
and to `BSA_exploratory/` the exploratory allele-frequency, odds-ratio, G′ and ΔSNP plots and `site_counts.tsv`.

## RIL folders (`JU2610_RILs/`, `JU2522_RILs/`, `JU2250_RILs/`, `EG4946_RILs/`)

| File | Role |
|---|---|
| `*.slurm` | cluster scripts: alignment and joint variant calling (bcftools mpileup/call, LOWQUAL flag) |
| `*.out`, `*.err` | the cluster logs of those runs |
| `*joint.filtered.vcf.gz` (+ `.csi`) | the filtered joint VCF of all RILs and both parents |
| `<POP>_vk_hmm_commands.sh` | the VCF-kit hmm command used to infer parental haplotypes |
| `*joint.filtered.tsv` | VCF-kit hmm output; a copy in the project folder, `<POP>_RILs_joint.filtered.tsv`, is read by the figure scripts |

Batch 1 (JU2250, EG4946) files use "NIL" in their names (e.g. `JU_NIL_A1`); these are the RILs described in the paper.

## `mip_results/`

The 129 PhenoMIP 6.0 bacteria `*.results.txt` files: the G4 start populations and generations 5, 7 and
9 for every condition. Read by `upstream/remake_strain.average_removebadmips.R`, by `supp_fig2.R` and
by `male_00_common.R`.

## `upstream/` (working directory for stage 1)

| File | Role |
|---|---|
| `remake_strain.average_removebadmips.R` | `../mip_results/*.results.txt` → `pool1/2/3_strain.avg.badmipsremoved.txt` |
| `MIPs_graph_P1bac_261020.R`, `MIPs_graph_P2bac_261020.R`, `MIPs_graph_P3bac_261020.R` | strain averages → `PhenoMIP6.0_bac_P1/2/3/by.rep/growth.curve.data/GC.abundance.all.data.txt` (read by the master and by `male_00_common.R`) |

## `minipheno/` (working directory for stage 2)

| File | Role |
|---|---|
| `mip_results/` | the 38 mini-PhenoMIP `*.results.txt` files |
| `mini_pheno_remake_strain.average_removebadmips.R` | `mip_results/*.results.txt` → `strain.avg.renamed.txt` |
| `MIPs_graph_miniPheno_260613.R` | `strain.avg.renamed.txt` → `minipheno_graphing/by.rep/growth.curve.data/GC.abundance.all.data.txt` |
| `mini_pheno_analysis.R` | mini-PhenoMIP standardised differences; writes `minipheno_auc.csv` and `minipheno_regression.csv` to the root. Run by the master (with the root as working directory) before Figure 1, and again by `supp_fig4_reordered.R` |
| `correlation_allstatsAUC.R`, `correlation_allstatsregression.R` | PhenoMIP vs mini-PhenoMIP correlations; run by `main_figure1.R` and `supp_fig5_reordered.R` |

## `gwas/`

| File | Role |
|---|---|
| `M114_genotype_matrix.tsv` | the CaeNDR genotype matrix; the same for every trait, read by `supp_fig10.R` |
| `gwas_perm/` | the GWA mapping pipeline and its outputs (below) |

### `gwas/gwas_perm/`

Mapping was run locally rather than through the CaeNDR portal, so that the same genotypes, kinship
matrices and models could be reused across the 10,000 permutations needed for the experiment-wide
threshold. The pipeline's own `README.md` documents how to rerun it.

| File or folder | Role |
|---|---|
| `README.md`, `run_log.txt` | how the pipeline works, and the log of the run reported in the paper |
| `01_make_plink.py`, `02_run_gcta.sh`, `03_permutations.py`, `04_analyze.py`, `05_figures.py` | the pipeline, in order |
| `common.py`, `lmm_fast.py`, `fallback_scan.py`, `validate_against_gcta.py` | shared code, the fast permutation scanner, and its check against GCTA |
| `run_mapping.sh`, `run_gwas.slurm` | the wrappers used to run it locally and on the cluster |
| `non_divergent_nemascan_input/<COND>/` | the trait files written by `pheno6_bac_v3.R`, for `<COND>` = PA, PV, M395, M114, M117 (AUC and regression slope only) |
| `traits/<trait>.tsv` | the trait values as handed to GCTA; read by `supp_data.R` |
| `gcta_out/<trait>_<model>.gwa` | per-marker association results for each of the 20 scans; read by `supp_fig10.R` |
| `results/scan_summary.tsv` | one row per scan: peak marker, −log₁₀(p), thresholds and permutation p |
| `results/qtl_calls.tsv` | QTL intervals at the experiment-wide permutation threshold |
| `results/thresholds.tsv`, `results/key_numbers.json` | the significance thresholds and the parameters of the permutation test |
| `results/chrom_numbering.txt` | chromosome name ↔ number as used in the `.gwa` files |

The per-permutation scans in `gwas_perm/perm/` are not included: they are large and everything
reported in the paper is summarised in `results/`.

## `figures/`

`figures/` holds the source assets the scripts read: `Figure_1C.png` (BioRender) and the PDFs of
Supp. Figs. S11, S21 and S23–S25, which are a BioRender schematic and microscopy images and are not
produced by the code.

`make_figure_pngs.R` collects every figure into two folders, both tracked:

| Folder | Contents |
|---|---|
| `figures/pdf/` | the figures of record, `Figure_1_Final.pdf` … `Figure_6_Final.pdf` and `supp_fig1.pdf` … `supp_fig25.pdf` |
| `figures/png/` | 600 dpi PNG renders of the same files, for the Word document (46 MB in total) |

It takes each figure from whichever is newer, the copy in the repository root just written by the
figure scripts or the source asset in `figures/`, so the two folders always hold the current set.
The copies the figure scripts write to the root are not tracked.

## Supplementary data files

Written to the root by `supp_data.R` and tracked here: `S1_Data.xlsx`, `S2_Data.xlsx`,
`S1_Table.xlsx` … `S9_Table.xlsx`, and the per-site bulk segregant tables that are too large for a
spreadsheet. The G′ table is split by population across six files,
`S7_Data_Gprime_<POP>.csv.gz` for `<POP>` = JU2610, ED3005, JU2522, WN2050, JU2250 or EG4946,
because the combined table is ~99 MB; concatenating them recovers the whole table.
`S7_Data_allele_depths.csv.gz` holds the REF and ALT read depths per sample across all six.

## Folders created by the scripts

`BSA_exploratory/`, `male_analysis/` (the tables behind Supp. Fig. S1, read back by `supp_data.R`),
`phenomip6.0_nemascan_input/`, `phenomip6.0_ranked_plots/`, `non_divergent_nemascan_input/`,
`minipheno_growth_curves/`, `mini_pheno_regression_growth_curves/`, and the `PhenoMIP6.0_bac_P*` and
`minipheno_graphing` output folders. All are created automatically.

## How to run

| Stage | Working directory | Run |
|---|---|---|
| 1 | `upstream/` | `remake_strain.average_removebadmips.R`, then the three `MIPs_graph_P*bac_261020.R` |
| 2 | `minipheno/` | `mini_pheno_remake_strain.average_removebadmips.R`, then `MIPs_graph_miniPheno_260613.R` |
| 3 | root | `BSA_all_populations.R`, then `pheno6_bac_v3.R` |

Start each stage in a fresh R session. GWA mapping is not part of these stages: it was run separately
with `gwas/gwas_perm/`, and `pheno6_bac_v3.R` only writes its input files and reads its outputs.
