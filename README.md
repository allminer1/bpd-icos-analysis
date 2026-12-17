# T-cell costimulation genes and immune composition in bronchopulmonary dysplasia

Analysis code and intermediate results for:

> Tarabayeva A, Abilbayeva A, Seitkhan B, Isgandarov I, Abeuova G, Zhubanturliyeva A,
> Akhenbekova A, Kerimbayeva G, Khairullina Z, Kurmangaliyeva S, Izmailova S.
> *Prematurity and Lower T-Cell Proportion Account for Much of the T-Cell-Associated
> Blood Transcriptomic Signal in Bronchopulmonary Dysplasia: A Cross-Cohort Reanalysis.*
> International Journal of Molecular Sciences (manuscript ijms-4745208, in revision;
> title as submitted).

Version 1.0.0 of this archive accompanied an earlier version of the manuscript
(ijms-4587310, *Putative let-7b-5p/miR-27a-3p–ICOS regulatory axis associated with
T-cell dysregulation and a proinflammatory transcriptomic profile in bronchopulmonary
dysplasia*).

Archive DOI (all versions): [10.5281/zenodo.22944102](https://doi.org/10.5281/zenodo.22944102)

## What is new in version 2.0.0

- `round2/`: analyses of the second revision round. Adjustment of the differential
  expression for prematurity and for cell composition, null-model tests of the
  miRNA–target link, exact nested validation with a full-pipeline permutation test,
  external-validation statistics, the myeloid-associated expression score, surrogate
  variables and array scan dates, and the T-cell proportion models in GSE220135.
- `round3_ijms-4745208/`: analyses of the third revision round. Cell-composition
  models in 93 and 61 infants with infection as a covariate, RNA-based T-cell subset
  estimates (xCell, MCP-counter, MuSiC with a neonatal single-cell reference),
  miRNA site-strength gradient, enrichment analysis of the adjusted results, sample-set
  denominators, and the scripts for Figures 4, 7, 8 and 10.
- The round-1 scripts (`R/`) and results (`results/`) are unchanged.

## Data sources

All expression data are public. Nothing in this archive identifies a person.

| Dataset | Role | Samples used | Platform or source |
|---|---|---|---|
| GSE32472 | Discovery | Days 12–17: 97 arrays in the differential-expression screen; 95 analysed with covariates (57 BPD+, 38 BPD−) | Affymetrix HuGene 1.0 ST (GPL6244), Ficoll-enriched fraction |
| GSE220135 | External cohort | Day 14: 68 libraries (14 severe BPD, 54 without); 61 infants with methylation-derived cell proportions | Illumina RNA-seq, whole blood |
| Cho et al., *Sci. Rep.* 2023, 13, 12262, Table S1 | Cell proportions and infection status | 93 infants at day 14 | DNA-methylation-derived proportions |
| GSE271413 | Neonatal single-cell reference for MuSiC | 12 libraries from 8 infants | 10x 5′ gene expression |
| GSE336376 | miRNA panel of the authors' cohort | 41 infants (20 BPD, 21 controls), days 10–14 | GeneChip miRNA 4.1 Array |

## Repository contents

```
R/                          round 1: analysis scripts 01–17, run in numerical order
results/                    round 1: result tables
  00_analysis_datasets/       analysis-ready per-sample tables
  01_immune_deconvolution/    CIBERSORT (LM22) fractions and immune comparisons
  02_lasso_model/             nine-gene LASSO model (20 x 10-fold CV)
  03_revision_analyses/       analyses added in the first revision (Tables S5–S13)
sessionInfo.txt             round 1: R and package versions

round2/
  R/                          scripts 20–29
  py/                         scripts 27, 28b, 30, 31 (Python)
  R3_Tcell/                   T-cell proportion models: R version, analysis set, results
  tables/                     result tables (R2_*.csv) and placeholders_R2.json
  logs/sessionInfo_R2.txt     R and package versions
  data/                       empty; inputs and intermediate objects go here (see data/README.md)

round3_ijms-4745208/
  R/                          scripts 40–47
  py/                         scripts 40–49 and firth.py (Python)
  tables/                     result tables (R3_*.csv) and placeholders_R3.json
  data/                       small derived inputs, with checksums in SHA256SUMS.txt
  logs/                       R and Python versions
```

`placeholders_R2.json` and `placeholders_R3.json` hold every number quoted in the
manuscript text, written by the scripts from the result tables.

### Round 1 scripts (`R/`)

| Script | Purpose |
|---|---|
| `01_cibersort_core.R` | CIBERSORT algorithm (Newman et al., 2015): ν-SVR with ν ∈ {0.25, 0.5, 0.75}; permutation p-values |
| `02_prepare_GSE32472.R` | Download GSE32472, select days 12–17, annotate probes to genes |
| `03_run_cibersort.R` | LM22 deconvolution; log2 RMA back-transformed to linear scale, quantile normalisation off, 1,000 permutations |
| `04_ml_core.R` | Repeated stratified cross-validation; scaling, penalty choice and feature selection inside training folds only |
| `05_build_9gene_matrix.R` | Nine candidate genes for the 95 analysed samples |
| `06_lasso_models.R` | LASSO logistic regression, bootstrap optimism, permutation test, random-forest importance |
| `07_nomograms.R` | Nomograms from penalised coefficients |
| `10_revision_setup.R` | Shared data object for the revision analyses |
| `11_multivariable_stability_auc.R` | Gestational age + birth weight + sex models; LASSO stability; individual-gene AUCs |
| `12_reproduce_GEO2R.R` | Reproduces the GEO2R differential expression (127 transcripts, 65 down-regulated genes) |
| `13_selection_inclusive_cv.R` | Nested CV with differential expression repeated inside training folds |
| `14_immune_subsets.R` | All 22 LM22 subsets: raw p, BH q, adjusted models; Figure 5 |
| `15_external_validation_GSE220135.R` | Models locked in GSE32472 applied to GSE220135 without refitting |
| `16_bootstrap_mc_error.R` | LIS index; Monte Carlo error of BCa intervals by number of replicates |
| `17_revision_figures.R` | Revision figures |

### Round 2 scripts (`round2/`)

| Script | Purpose |
|---|---|
| `R/20_setup_R2.R` | Set-up and checks: round-1 data object, GEO2R reproduction on 97 arrays, BPD grade, GSE220135 day-14 object |
| `R/21_M1_adjusted_DE.R`, `R/21b_M1_figure.R` | limma adjusted for gestational age, birth weight, sex and day; gene-set tests; nine genes and module score in both cohorts; GA-stratified and GA-matched analyses |
| `R/22_M2_composition.R` | Composition covariates (LM22 lineages, LM22 without the tested genes, marker scores, methylation-derived proportions) and models adjusted for them |
| `R/23_M3_mirna_null.R`, `R/23a_calibration.R`, `R/23b_calibration_TS.R`, `R/23c_M3_sensitivity.R` | miRNA–target link: calibration of prediction tables, Fisher tests with an up-gene control, matched random gene sets, genome-wide shift, sensitivity analyses |
| `R/24_M4_rnahybrid_shuffle.py` | RNAhybrid minimum free energy against 1,000 dinucleotide-shuffled 3′UTRs |
| `R/25_M5_nested_exact.R` | Exact nested validation and full-pipeline permutation test |
| `R/26_M6_external.R` | Paired DeLong tests and transformation sensitivity in GSE220135 |
| `R/27_M7_LIS.R`, `py/27_M7_M8_python.py` | Expression percentiles and partial correlations of the LIS genes; UMAP clusters and their drivers; severity gradient |
| `R/28_M8_sva_scandate.R`, `py/28b_M8_scandate.py` | Surrogate variable analysis; scan dates from the CEL headers |
| `R/29_supp_exports_FigS6.R` | Exports for supplementary tables and Figure S6 |
| `py/30_Tcell_proportion_firth.py`, `R3_Tcell/30_Tcell_proportion_firth.R` | Firth logistic regression of BPD on the T-cell proportion in GSE220135 (61 infants); module score with and without it |
| `py/31_fig8_Tcell.py` | Earlier version of Figure 8 |

### Round 3 scripts (`round3_ijms-4745208/`), in run order

| Step | Script | Makes |
|---|---|---|
| 0 | `py/40_fetch_inputs.py check` | Verifies `data/` against `data/SHA256SUMS.txt` |
| 1 | `R/40_rna_scores_xcell_mcp.R` | Per-sample tables in `data/`; xCell and MCP-counter scores |
| 2 | `py/41_composition_models.py` | `tables/R3_C_*.csv`: Firth models in 93 and 61 infants, infection, module score with and without the T-cell proportion, bootstrap |
| 3 | `R/42_scores_GSE32472.R` | `tables/R3_S1–S3_*.csv` |
| 4 | `R/43_mirna_site_gradient.R` | `tables/R3_M1_*.csv` |
| 5 | `R/44_adjusted_enrichment.R` | `tables/R3_E1_*.csv` (fgsea and camera on the adjusted results) |
| 6 | `R/45_figure4_ORA_tables.R` | `tables/R3_F4_ORA_*.csv` |
| 7 | `py/45_music_reference.py` | Pseudobulk reference from GSE271413 (optional; its outputs are in `data/`) |
| 8 | `R/46_music_deconvolution.R` | `tables/R3_MU1_*` |
| 9 | `py/46_cd4_cd8_across_methods.py` | `tables/R3_MU2–MU4_*.csv` |
| 10 | `R/47_denominators.R` | `tables/R3_D1–D4_*.csv` |
| 11 | `py/47_figures.py` | Figures 4, 7, 8 and 10 |
| 12 | `py/49_values.py` | `tables/placeholders_R3.json` |
| 13 | `py/48_supplement_tables.py` | Supplementary Tables S23–S29 as one workbook |

`py/firth.py` is the Firth penalised-likelihood logistic regression used by the Python
scripts (profile-likelihood intervals, as in the R package `logistf`).

## Reproducing the analysis

Round 1:

```r
Sys.setenv(BPD_PROJECT_ROOT = "/path/to/a/working/folder")
# then source the scripts in R/ in numerical order
```

Rounds 2 and 3 read two environment variables. Both default to the current folder.

| Variable | Meaning |
|---|---|
| `BPD_PROJECT_ROOT` | Working folder of round 1 (contains `GSE32472_cibersort/`) |
| `BPD_REV` | Folder that contains `round2/`, `round3_ijms-4745208/` and `R/`, together with the round-1 objects `revision_data.rds`, `results_validation.rds` and `validation/gse220135/` |

The simplest set-up is to run from the repository root after copying the three round-1
objects into it. Scripts write to `tables/`, `logs/`, `figures/` and `data/` inside
their round folder; create a folder if it is missing. The paths of the public version
were changed to these variables. Nothing else in the scripts was changed.

Inputs that are not in this archive and where to get them:

| Input | Used by | Source |
|---|---|---|
| Intermediate `.rds` objects in `round2/data/` | round 2 and 3 | Written by scripts 20–28 |
| TargetScan 8.0, miRDB 6.0 and miRWalk 3.0 prediction tables | `round2/R/23*`, `R/24` | See `round2/data/README.md` |
| CEL files of GSE32472 | `round2/R/28`, `py/28b` | GEO |
| `Cho2023_SciRep_MOESM1_TableS1-S13.xlsx` | `round3/py/41` | Supplementary file 1 of Cho et al. 2023 |
| `GSE220135_norm_counts_TPM_GRCh38.p13_NCBI.tsv.gz` | `round3/R/40` | GEO, NCBI-generated TPM matrix (`py/40_fetch_inputs.py lengths`) |
| `TargetScan80_human_3families_summary_counts.tsv` | `round3/R/43` | `py/40_fetch_inputs.py targetscan` |
| Single-cell libraries of GSE271413 | `round3/py/45` | `py/40_fetch_inputs.py gse271413 DIR` |
| Clinical covariates of the miRNA cohort | `round2/R/23` (part 3d) | Not in this archive |

`py/40_fetch_inputs.py check` reports the three downloadable round-3 files as missing
until they are placed in `round3_ijms-4745208/data/`. Their checksums are in
`SHA256SUMS.txt`.

The LM22 signature matrix is taken from the CRAN package `ADAPTS`. Random seeds are
fixed in every script. Versions: `sessionInfo.txt` (round 1), `round2/logs/` and
`round3_ijms-4745208/logs/`.

## Licence

Code: MIT (see `LICENSE`). Result tables are derived from public data and are released
under CC BY 4.0. The table `round3_ijms-4745208/tables/R3_C_analysis_set_93.csv` is
derived from Table S1 of Cho et al. (2023); cite that article when using it.

## Citation

Please cite the article above and this archive (see `CITATION.cff`).
