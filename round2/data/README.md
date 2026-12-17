# round2/data

This folder is empty in the archive. The round-2 scripts write their intermediate
objects here (`r2_objects.rds`, `phase1_results.rds` to `phase8_*.rds`) and read the
inputs below from it.

| Path | Content | Source |
|---|---|---|
| `targets/miRDB_v6.0_prediction_result.txt.gz` | miRDB 6.0 predictions | miRDB |
| `targets/All_Target_Locations.hg19.bed.zip`, `targets/miR_Family_Info.txt.zip`, `targets/ts8_*` | TargetScan 8.0 site locations and family information, and the subsets derived from them | TargetScan 8.0 (vert_80 downloads) |
| `targets/mirwalk/<miRNA>_3UTR_bp095.csv` | miRWalk 3.0 web exports: 3′UTR, binding probability ≥ 0.95 | miRWalk 3.0 |
| `tableS3_pairs.json`, `tableS3_genes.json` | miRNA–gene pairs and genes of Supplementary Table S3 | Manuscript supplement |
| `rnahybrid/ensembl_canonical_utr3.json`, `rnahybrid/tableS4.json` | 3′UTR sequences of the Ensembl canonical transcripts; Supplementary Table S4 | Ensembl; manuscript supplement |
| `utr3_length_hg38.rds` | 3′UTR length per gene | Built during round 2; not in this archive |
| `cel/*.CEL.gz` | CEL files of the 95 GSE32472 arrays | GEO |
| `env_rnahybrid/bin/RNAhybrid` | RNAhybrid program | RNAhybrid |
| `mirna_cohort_clinical.csv`, `mirna_cohort_sex.csv` | Clinical covariates of the miRNA cohort | Not in this archive |
