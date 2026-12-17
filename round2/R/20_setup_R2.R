# =====================================================================
# Round 2 / Phase 0 -- set-up and checks (no new statistics)
#   1. load round-1 data object d (95 samples) and check n
#   2. re-run the GEO2R reproduction (97 timeline-B arrays) and check counts
#   3. parse BPD grade and oxygen variables for the 95 samples
#   4. build the GSE220135 day-14 object (68 samples)
#   5. sampling-age table, grade counts, sessionInfo
# =====================================================================
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))   # placeholders contain – Δ ρ ≥; a C locale would escape them
set.seed(20261011)
BAL <- Sys.getenv("BPD_PROJECT_ROOT", ".")
REV <- Sys.getenv("BPD_REV", ".")
R2  <- file.path(REV, "round2")
suppressPackageStartupMessages({
  library(limma); library(hugene10sttranscriptcluster.db); library(AnnotationDbi)
  library(DESeq2); library(jsonlite)
})
LOG <- file.path(R2, "logs", "20_setup_R2.log")
sink(LOG, split = TRUE)
cat("Phase 0 run:", format(Sys.time()), "\n\n")

# ------------------------------------------------------------------ 1. d
d <- readRDS(file.path(REV, "revision_data.rds"))
stopifnot(length(d$y) == 95, sum(d$y) == 57, sum(d$y == 0) == 38)
cat(sprintf("[1] revision_data.rds: n = %d (BPD+ %d, BPD- %d)  OK\n\n", length(d$y), sum(d$y), sum(d$y == 0)))

# ------------------------------------------------------------------ 2. GEO2R reproduction
SM <- file.path(BAL, "GSE32472_cibersort", "data", "GSE32472_series_matrix.txt.gz")
L  <- readLines(gzfile(SM))
meta <- grep("^!Sample_", L, value = TRUE)
getf <- function(key) lapply(grep(paste0("^!", key, "\t"), meta, value = TRUE),
                             function(l) gsub('^"|"$', "", strsplit(l, "\t")[[1]][-1]))
gsm   <- getf("Sample_geo_accession")[[1]]
title <- getf("Sample_title")[[1]]
ch    <- getf("Sample_characteristics_ch1")
key_of <- function(v) gsub("_+$", "", gsub("[^a-z0-9]+", "_", tolower(unique(sub(":.*$", "", v))[1])))
ph <- data.frame(gsm = gsm, title = title, stringsAsFactors = FALSE)
for (v in ch) ph[[key_of(v)]] <- trimws(sub("^[^:]*:\\s*", "", v))
cat("GEO characteristic fields:", paste(setdiff(names(ph), c("gsm","title")), collapse = ", "), "\n")
ph$timepoint <- toupper(sub(".*time([ABC]).*", "\\1", ph$title))
ph$day       <- suppressWarnings(as.numeric(ph$days_of_life))
ph$grade     <- suppressWarnings(as.integer(sub("\\s*\\(.*$", "", ph$bronchopulmonary_dysplasia_bpd_group)))

b <- grep("^!series_matrix_table_begin", L); e <- grep("^!series_matrix_table_end", L)
P <- as.matrix(read.delim(text = L[(b+1):(e-1)], row.names = 1, check.names = FALSE))
sym <- AnnotationDbi::mapIds(hugene10sttranscriptcluster.db, rownames(P), "SYMBOL", "PROBEID", multiVals = "first")

s97 <- ph[ph$timepoint == "B" & !is.na(ph$grade), ]
yb  <- factor(ifelse(s97$grade > 0, "bpd", "cont"), levels = c("cont", "bpd"))
M   <- normalizeBetweenArrays(P[, s97$gsm], method = "quantile")
des <- model.matrix(~ yb)
# Two fits: plain limma (the round-1 reproduction that returned exactly 65 down genes and was
# described in the round-1 response) and limma + vooma weights (GEO2R option named in Section 2.4).
# Neither reproduces the manuscript's 56 up-genes / 6 symbol-less transcripts exactly; the published
# counts appear to be transcripts under GEO2R's own (older) annotation. See logs/diag_geo2r_annotation.R.
run_de <- function(weights) {
  fit <- if (weights) eBayes(lmFit(vooma(M, des), des)) else eBayes(lmFit(M, des))
  tt  <- topTable(fit, coef = 2, number = Inf, adjust.method = "BH", sort.by = "none")
  tt$sym <- sym[rownames(tt)]
  sig <- tt$adj.P.Val < 0.05 & abs(tt$logFC) >= 0.5; annot <- sig & !is.na(tt$sym)
  list(tt = tt, down = unique(tt$sym[annot & tt$logFC < 0]), up = unique(tt$sym[annot & tt$logFC > 0]),
       counts = c(transcripts = sum(sig), symbolless = sum(sig & is.na(tt$sym)), annotated = sum(annot),
                  down_tx = sum(annot & tt$logFC < 0), up_tx = sum(annot & tt$logFC > 0),
                  down_genes = length(unique(tt$sym[annot & tt$logFC < 0])),
                  up_genes = length(unique(tt$sym[annot & tt$logFC > 0])),
                  cand_in_down = sum(d$GENES9 %in% tt$sym[annot & tt$logFC < 0]))) }
DE_l <- run_de(FALSE); DE_v <- run_de(TRUE)
s3 <- jsonlite::fromJSON(file.path(R2, "data", "tableS3_genes.json"))
cat("\n[2] GEO2R reproduction, 97 timeline-B arrays (58 BPD+, 39 BPD-):\n")
print(rbind(`limma (primary)` = DE_l$counts, `limma + vooma` = DE_v$counts))
cat("    manuscript: 127 transcripts; 6 symbol-less; 121 annotated = 65 down / 56 up; 9 candidates\n")
cat(sprintf("    Table S3 genes (33, all from the published down-list) present: limma %d/33, vooma %d/33\n",
            sum(s3 %in% DE_l$down), sum(s3 %in% DE_v$down)))
cat("    vooma down-list lacks:", paste(setdiff(DE_l$down, DE_v$down), collapse=", "),
    "| limma down-list lacks:", paste(setdiff(DE_v$down, DE_l$down), collapse=", "), "\n")
ok_core <- DE_l$counts[["transcripts"]] == 127 && DE_l$counts[["down_genes"]] == 65 &&
           DE_l$counts[["cand_in_down"]] == 9 && all(s3 %in% DE_l$down)
cat(sprintf("    core check on primary list (127 transcripts, 65 down genes, 9/9 candidates, 33/33 S3 genes): %s\n",
            ifelse(ok_core, "PASS", "FAIL")))
cat(sprintf("    up-regulated genes: %d (limma) / %d (vooma) vs 56 in manuscript -- NOT reproduced; flagged for the user\n",
            DE_l$counts[["up_genes"]], DE_v$counts[["up_genes"]]))
if (!ok_core) { sink(); stop("GEO2R reproduction does not match the published down-list -- stopping as required") }
tt <- DE_l$tt; down_genes <- DE_l$down; up_genes <- DE_l$up
rep <- list(primary = DE_l$counts, vooma = DE_v$counts)
de_U_97 <- tt

# ------------------------------------------------------------------ 3. grade and oxygen, 95 samples
ph95 <- ph[match(d$gsm, ph$gsm), ]
stopifnot(identical(ph95$gsm, d$gsm))
o28 <- grep("^oxygen_28", names(ph95), value = TRUE)
o36 <- grep("^oxygen_36", names(ph95), value = TRUE)
clin95 <- data.frame(
  gsm = d$gsm, y = d$y, grade = ph95$grade,
  grade_label = factor(ph95$grade, 0:3, c("none","mild","moderate","severe")),
  oxygen_28d = as.integer(sub("\\s*\\(.*$", "", ph95[[o28]])),
  oxygen_36wk_pma = as.integer(sub("\\s*\\(.*$", "", ph95[[o36]])),
  day = d$clin$day, ga_weeks = d$clin$ga_weeks, birthweight_g = d$clin$birthweight_g, male = d$clin$male)
stopifnot(all((clin95$grade > 0) == (clin95$y == 1)))
cat("\n[3] Grade x oxygen (95 samples):\n")
print(table(grade = clin95$grade_label, oxygen_28d = clin95$oxygen_28d))
print(table(grade = clin95$grade_label, oxygen_36wk = clin95$oxygen_36wk_pma))

# ------------------------------------------------------------------ 4. GSE220135 day 14
VD <- file.path(REV, "validation", "gse220135")
Lv <- readLines(gzfile(file.path(VD, "sm.txt.gz")))
gv <- gsub('"', "", strsplit(grep("^!Sample_geo_accession", Lv, value = TRUE), "\t")[[1]][-1])
chv <- grep("^!Sample_characteristics_ch1", Lv, value = TRUE)
cells <- do.call(cbind, lapply(chv, function(l) gsub('"', "", strsplit(l, "\t")[[1]][-1])))
kv <- lapply(seq_len(nrow(cells)), function(i) { x <- cells[i, ]; x <- x[nzchar(x)]
  setNames(trimws(sub("^.*:\\s*", "", x)), tolower(trimws(sub(":\\s*[^:]*$", "", x)))) })
fld <- function(k) vapply(kv, function(z) if (k %in% names(z)) z[[k]] else NA_character_, "")
num <- function(x) suppressWarnings(as.numeric(sub("%", "", x)))
mv <- data.frame(gsm = gv, id = fld("sample id"), time = fld("variable-time"), bpd = fld("variable-disease"),
                 o2 = fld("variable-o2 treatment"),
                 ga = num(fld("covariate-ga")), bw = num(fld("covariate-bw")), sex = fld("covariate-sex"),
                 b_pct = num(fld("covariate-b cell%")), cd4t_pct = num(fld("covariate: cd4t_%")),
                 cd8t_pct = num(fld("covariate: cd8t_%")), nk_pct = num(fld("covariate: nk_%")),
                 gran_pct = num(fld("covariate: granulocyte_%")), mono_pct = num(fld("covariate: monocyte_%")),
                 nrbc_pct = num(fld("covariate: nrbc_%")), stringsAsFactors = FALSE)
mv <- mv[mv$time == "Day14", ]; mv$y <- as.integer(mv$bpd == "BPD")
fs <- list.files(file.path(VD, "counts"), full.names = TRUE); names(fs) <- sub("_.*", "", basename(fs))
stopifnot(all(mv$gsm %in% names(fs)))
cnt <- do.call(cbind, lapply(mv$gsm, function(g) { x <- read.delim(gzfile(fs[[g]]), header = FALSE); setNames(x$V2, x$V1) }))
colnames(cnt) <- mv$gsm; cnt <- cnt[!duplicated(rownames(cnt)), ]
cnt_f <- cnt[rowSums(cnt >= 10) >= 10, ]
vst_m <- assay(vst(DESeqDataSetFromMatrix(cnt_f, data.frame(row.names = mv$gsm, y = factor(mv$y)), ~ 1), blind = TRUE))
cat(sprintf("\n[4] GSE220135 day 14: n = %d (BPD %d = severe only, non-BPD %d); genes after filter %d\n",
            nrow(mv), sum(mv$y), sum(1 - mv$y), nrow(vst_m)))
cat("    cell-type %% (B, CD4T, CD8T, NK, granulocyte, monocyte, nRBC) are DNA-methylation-derived\n",
    "   (Cho et al. 2023 Sci Rep 13:12262, PMID 37507442: IDOL deconvolution of methylation arrays,\n",
    "   FlowSorted.CordBloodCombined.450k reference). They are independent of the RNA-seq data.\n")
cat(sprintf("    missing: GA %d, BW %d, cell %% %d samples\n", sum(is.na(mv$ga)), sum(is.na(mv$bw)),
            sum(!complete.cases(mv[, grep("_pct$", names(mv))]))))
cat("    sum of the 7 cell %% (should be ~100): range", paste(round(range(rowSums(mv[, grep("_pct$", names(mv))]), na.rm=TRUE),1), collapse=" - "), "\n")

# ------------------------------------------------------------------ 5. sampling ages, grade counts
q <- function(x) sprintf("median %g (IQR %g-%g; range %g-%g; n = %d)", median(x), quantile(x,.25), quantile(x,.75), min(x), max(x), length(x))
age <- data.frame(cohort = c("GSE32472","GSE32472","GSE32472","GSE220135"),
                  group  = c("all","BPD+","BPD-","all"),
                  day_of_life = c(q(clin95$day), q(clin95$day[clin95$y==1]), q(clin95$day[clin95$y==0]),
                                  "nominal day 14 (GEO 'Day14'; Cho et al. give no sampling window)"))
cat("\n[5] Sampling ages\n"); print(age, row.names = FALSE)
cat(sprintf("    BPD+ vs BPD- day of life, Wilcoxon P = %.3f\n", wilcox.test(day ~ y, clin95, exact = FALSE)$p.value))
gc4 <- table(clin95$grade_label)
cat("\n    BPD grade counts (95):", paste(names(gc4), gc4, sep = " ", collapse = "; "), "\n")
write.csv(age, file.path(R2, "tables", "R2_M0_sampling_age.csv"), row.names = FALSE)

# ------------------------------------------------------------------ save
saveRDS(list(d = d, clin95 = clin95, ph_all = ph, probes_97 = P[, s97$gsm], s97 = s97, sym = sym,
             de_U_97 = de_U_97, down65 = down_genes, up_genes = up_genes, geo2r = rep,
             DE_vooma = DE_v, tableS3_genes = s3,
             v = list(meta = mv, counts = cnt, counts_f = cnt_f, vst = vst_m)),
        file.path(R2, "data", "r2_objects.rds"))

ph_file <- file.path(R2, "tables", "placeholders_R2.json")
P2 <- if (file.exists(ph_file)) fromJSON(ph_file) else list()
P2[["M0.day_32472_all"]]   <- age$day_of_life[1]
P2[["M0.day_32472_bpd"]]   <- age$day_of_life[2]
P2[["M0.day_32472_nobpd"]] <- age$day_of_life[3]
P2[["M0.day_220135"]]      <- "nominal postnatal day 14"
P2[["M8.grade_counts"]]    <- sprintf("no BPD %d, mild %d, moderate %d, severe %d", gc4[1], gc4[2], gc4[3], gc4[4])
write(toJSON(P2, auto_unbox = TRUE, pretty = TRUE), ph_file)
cat("\nPlaceholders written:", length(P2), "keys\n")
sink()
writeLines(capture.output(sessionInfo()), file.path(R2, "logs", "sessionInfo_R2.txt"))
