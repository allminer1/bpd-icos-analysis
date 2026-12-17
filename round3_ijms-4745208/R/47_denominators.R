# Round 3 (ijms-4745208) -- denominators and sample sets asked for by Reviewer 2 (minor comments)
#   D1  the two day-14 arrays of GSE32472 that were in the 97-array differential expression but not in the 95-array analyses
#   D2  the four miRWalk pairs returned by the rebuilt export (binding probability >= 0.95) that are not in Table S3
#   D3  the 68 / 67 / 61 infants of GSE220135 used in Figure 7B and Tables S14 and S22
#   D4  genes of the 65 down- and 53 up-regulated sets that have a 3'UTR annotation (miRNA-target universe)
# Reads only objects made in round 2; writes tables/R3_D*.csv. No random numbers are used.
suppressPackageStartupMessages({library(jsonlite); library(data.table)})
REV <- Sys.getenv("BPD_REV", ".")
R2 <- file.path(REV, "round2"); R3 <- file.path(REV, "round3_ijms-4745208")
S <- readRDS(file.path(R2, "data", "r2_objects.rds"))

# ---- D1
if (!is.null(S$s97)) {
  s97 <- S$s97; out <- s97[!s97$gsm %in% S$d$gsm, ]
  keep <- intersect(c("gsm", "title", "timepoint", "grade", "day", "ga_weeks", "birthweight_g", "sex", "patient", "patient_id"), names(out))
  d1 <- out[, keep, drop = FALSE]
  d1$in_97_array_DE <- TRUE; d1$in_95_array_analyses <- FALSE
  cat(sprintf("[D1] arrays in the 97-array differential expression: %d (BPD+ %d, BPD- %d); in the 95-array analyses: %d\n",
              nrow(s97), sum(s97$grade > 0), sum(s97$grade == 0), length(S$d$gsm)))
  print(d1, row.names = FALSE)
  na_cols <- names(s97)[vapply(s97, function(x) any(is.na(x[!s97$gsm %in% S$d$gsm]) | x[!s97$gsm %in% S$d$gsm] %in% c("", "NA")), TRUE)]
  cat("    fields missing or empty for these arrays in the GEO phenotype table:", paste(na_cols, collapse = ", "), "\n")
  write.csv(d1, file.path(R3, "tables", "R3_D1_GSE32472_two_excluded_arrays.csv"), row.names = FALSE)
} else cat("[D1] s97 not stored in r2_objects.rds\n")

# ---- D2
T3 <- readRDS(file.path(R2, "data", "targets_md_mw.rds")); mw <- as.data.table(T3$mw); grid <- T3$grid
s3 <- fromJSON(file.path(R2, "data", "tableS3_pairs.json"))
key <- paste(grid$mirna, grid$gene)
call <- key %in% unique(mw[bindingp >= 0.95, paste(mirnaid, genesymbol)])
truth <- key %in% paste(s3$mirna, s3$gene)[s3$miRWalk == "Yes"]
extra <- grid[call & !truth, ]
best <- mw[, .(max_bindingp = max(bindingp), n_sites = .N), by = .(mirna = mirnaid, gene = genesymbol)]
extra <- merge(extra, best, by = c("mirna", "gene"), all.x = TRUE)
in_s3 <- paste(extra$mirna, extra$gene) %in% paste(s3$mirna, s3$gene)
extra$pair_listed_in_TableS3 <- in_s3
extra$TableS3_support <- s3$support[match(paste(extra$mirna, extra$gene), paste(s3$mirna, s3$gene))]
cat(sprintf("\n[D2] miRWalk (3'UTR, binding probability >= 0.95): %d calls in the rebuilt export, %d in Table S3, %d in both, %d only in the rebuild\n",
            sum(call), sum(truth), sum(call & truth), sum(call & !truth)))
print(extra, row.names = FALSE)
gs3 <- unique(s3$gene); cat(sprintf("    genes with any resource support in Table S3: %d; after adding the extra miRWalk pairs: %d\n",
                                    length(gs3), length(unique(c(gs3, extra$gene)))))
write.csv(extra, file.path(R3, "tables", "R3_D2_miRWalk_pairs_not_in_TableS3.csv"), row.names = FALSE)

# ---- D3
m <- S$v$meta
cellc <- grep("_pct$", names(m), value = TRUE)
m$has_covariates <- complete.cases(m[, c("ga", "bw", "sex")]); m$has_methylation <- complete.cases(m[, cellc])
sets <- data.frame(
  set = c("all day-14 RNA-seq libraries", "with gestational age, birth weight and sex", "with DNA-methylation cell proportions",
          "with covariates and DNA-methylation cell proportions"),
  n = c(nrow(m), sum(m$has_covariates), sum(m$has_methylation), sum(m$has_covariates & m$has_methylation)),
  severe_BPD = c(sum(m$y), sum(m$y[m$has_covariates]), sum(m$y[m$has_methylation]), sum(m$y[m$has_covariates & m$has_methylation])),
  used_in = c("unadjusted models (Figure 7B; Table S14; Figure 10)", "models adjusted for GA, birth weight and sex (Figure 7B; Table S14)",
              "-", "models with cell proportions (Figure 7B; Figure 8; Tables S14 and S22)"))
cat("\n[D3] GSE220135 day 14\n"); print(sets, row.names = FALSE)
cat("    libraries without complete covariates:\n"); print(m[!m$has_covariates, c("gsm", "id", "y", "ga", "bw", "sex", "has_methylation")], row.names = FALSE)
cat("    libraries without methylation proportions:\n"); print(m[!m$has_methylation, c("gsm", "id", "y", "ga", "bw", "sex")], row.names = FALSE)
write.csv(sets, file.path(R3, "tables", "R3_D3_GSE220135_analysis_sets.csv"), row.names = FALSE)
write.csv(m[, c("gsm", "id", "y", "has_covariates", "has_methylation")], file.path(R3, "tables", "R3_D3_GSE220135_set_membership.csv"), row.names = FALSE)

# ---- D4
P3 <- readRDS(file.path(R2, "data", "phase3_results.rds")); G <- P3$G
sym <- if ("gene" %in% names(G)) G$gene else if ("symbol" %in% names(G)) G$symbol else rownames(G)
d4 <- data.frame(gene_set = c("65 down-regulated genes", "53 up-regulated genes"),
                 n_genes = c(length(S$down65), length(S$up_genes)),
                 n_with_3UTR_in_universe = c(sum(S$down65 %in% sym), sum(S$up_genes %in% sym)),
                 not_in_universe = c(paste(sort(setdiff(S$down65, sym)), collapse = "; "), paste(sort(setdiff(S$up_genes, sym)), collapse = "; ")),
                 universe_size = length(unique(sym)))
cat("\n[D4] 3'UTR denominators\n"); print(d4, row.names = FALSE)
write.csv(d4, file.path(R3, "tables", "R3_D4_3UTR_denominators.csv"), row.names = FALSE)
