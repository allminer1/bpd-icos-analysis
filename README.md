# T-cell costimulation genes and immune composition in bronchopulmonary dysplasia

Analysis code and intermediate results for:

> Tarabayeva A, Abilbayeva A, Seitkhan B, Isgandarov I, Abeuova G, Izmailova S.
> *Putative let-7b-5p/miR-27a-3p–ICOS regulatory axis associated with T-cell
> dysregulation and a proinflammatory transcriptomic profile in bronchopulmonary
> dysplasia.* International Journal of Molecular Sciences (manuscript ijms-4587310).

## Data sources

All input data are public and are downloaded from GEO by the scripts.

| Dataset   | Role | Samples used | Platform |
|-----------|------|--------------|----------|
| GSE32472  | Discovery | Timeline B, days 12–17: 57 BPD+, 38 BPD− | Affymetrix HuGene 1.0 ST (GPL6244) |
| GSE220135 | External validation | Day 14: 14 BPD, 54 non-BPD | Illumina RNA-seq (whole blood) |

## Repository contents

```
R/                               analysis scripts, run in numerical order
results/
  00_analysis_datasets/          analysis-ready per-sample tables
  01_immune_deconvolution/       CIBERSORT (LM22) fractions and immune comparisons
  02_lasso_model/                nine-gene LASSO model (20 x 10-fold CV)
  03_revision_analyses/          analyses added during peer review (Tables S5-S13)
sessionInfo.txt                  R and package versions
```

### Scripts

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

### Key result files

| File | Contents |
|---|---|
| `00_analysis_datasets/GSE32472_timelineB_nine_genes_clinical_LIS.csv` | 95 samples: BPD status and severity, gestational age, birth weight, sex, RMA log2 expression of the nine genes, LIS6 |
| `00_analysis_datasets/GSE220135_day14_nine_genes_vst_clinical.csv` | 68 samples: BPD status, clinical covariates, estimated cell %, library QC flag, VST expression of the nine genes |
| `01_immune_deconvolution/cibersort_LM22_fractions_per_sample.csv` | 22 LM22 fractions, CIBERSORT p-value, correlation and RMSE per sample |
| `02_lasso_model/nine_gene_performance.csv` | AUC, sensitivity, specificity, calibration, optimism, permutation p |
| `03_revision_analyses/Supplementary_Tables_S5-S13.xlsx` | Supplementary Tables S5–S13 of the revised manuscript |

## Reproducing the analysis

```r
Sys.setenv(BPD_PROJECT_ROOT = "/path/to/this/repository")
# then source the scripts in R/ in numerical order
```

The LM22 signature matrix is taken from the CRAN package `ADAPTS`. Random seeds
are fixed in every script. Package versions are listed in `sessionInfo.txt`.

## Licence

Code: MIT (see `LICENSE`). Result tables are derived from public GEO data and are
released under CC BY 4.0.

## Citation

Please cite the article above and this archive (see `CITATION.cff`).
