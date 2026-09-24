if (!exists("PROJECT_ROOT")) PROJECT_ROOT <- Sys.getenv("BPD_PROJECT_ROOT", ".")
# =====================================================================
# 01 -- Prepare GSE32472 data for CIBERSORT
#   Dataset : GSE32472 (Kwinta / Nygard) -- GPL6244 HuGene 1.0 ST,
#             peripheral blood of VLBW preterm infants, RMA-normalised.
#   Subset  : timeline B = 12-17 days of life
#   Groups  : BPD+ (mild + moderate + severe)  vs  BPD- (no BPD)
# =====================================================================

suppressPackageStartupMessages({
  library(hugene10sttranscriptcluster.db)
  library(AnnotationDbi)
})

ROOT <- file.path(PROJECT_ROOT, "deconvolution")
SM   <- file.path(ROOT, "data", "GSE32472_series_matrix.txt.gz")
dir.create(file.path(ROOT, "data"),    showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(ROOT, "tables"),  showWarnings = FALSE, recursive = TRUE)

message("== Reading series matrix ==")
con   <- gzfile(SM, "rt")
lines <- readLines(con)
close(con)

# ---------------------------------------------------------------- meta
meta_lines <- grep("^!Sample_", lines, value = TRUE)

get_field <- function(key) {
  ln <- grep(paste0("^!", key, "\t"), meta_lines, value = TRUE)
  if (!length(ln)) return(NULL)
  lapply(ln, function(l) {
    v <- strsplit(l, "\t")[[1]][-1]
    gsub('^"|"$', "", v)
  })
}

gsm    <- get_field("Sample_geo_accession")[[1]]
title  <- get_field("Sample_title")[[1]]
charv  <- get_field("Sample_characteristics_ch1")   # list of 11 vectors

# turn "key: value" characteristics into named columns
pheno <- data.frame(gsm = gsm, title = title, stringsAsFactors = FALSE)
for (v in charv) {
  key <- unique(sub(":.*$", "", v))
  key <- key[1]
  colname <- gsub("[^a-z0-9]+", "_", tolower(key))
  colname <- gsub("_+$", "", colname)
  pheno[[colname]] <- trimws(sub("^[^:]*:\\s*", "", v))
}

message("Characteristic columns found:")
print(setdiff(names(pheno), c("gsm", "title")))

# ------------------------------------------------------- derived vars
day_col <- grep("days_of_life", names(pheno), value = TRUE)[1]
bpd_col <- grep("bronchopulmonary", names(pheno), value = TRUE)[1]

pheno$day        <- as.numeric(pheno[[day_col]])
pheno$bpd_code   <- as.integer(sub("\\s*\\(.*$", "", pheno[[bpd_col]]))
pheno$bpd_label  <- factor(pheno$bpd_code, levels = 0:3,
                           labels = c("no BPD", "mild", "moderate", "severe"))
pheno$group      <- factor(ifelse(pheno$bpd_code > 0, "BPD+", "BPD-"),
                           levels = c("BPD-", "BPD+"))

# timeline label from the GEO sample title (timeA / timeB / timeC)
pheno$timepoint  <- toupper(sub(".*time([ABC]).*", "\\1", pheno$title))
pheno$subject    <- sub(".*rep\\s*", "", pheno$title)

sex_col <- grep("^gender", names(pheno), value = TRUE)[1]
ga_col  <- grep("gestational_age", names(pheno), value = TRUE)[1]
bw_col  <- grep("birth_weight", names(pheno), value = TRUE)[1]
pheno$sex <- ifelse(grepl("female", pheno[[sex_col]]), "female", "male")
pheno$ga_weeks   <- as.numeric(sub("\\D*(\\d+).*", "\\1", pheno[[ga_col]]))
pheno$birthweight_g <- as.numeric(sub("\\D*(\\d+).*", "\\1", pheno[[bw_col]]))

cat("\n== Full cohort: timepoint x day-of-life ==\n")
print(table(pheno$timepoint, useNA = "ifany"))
cat("\nDay-of-life range per declared timepoint:\n")
print(tapply(pheno$day, pheno$timepoint, function(x) sprintf("%d-%d (median %g, n=%d)",
      min(x, na.rm=TRUE), max(x, na.rm=TRUE), median(x, na.rm=TRUE), sum(!is.na(x)))))

# ----------------------------------------------- SUBSET: timeline B
# user definition: 12-17 days of life
keep <- which(pheno$day >= 12 & pheno$day <= 17 & !is.na(pheno$bpd_code))
phB  <- pheno[keep, ]

cat("\n== Timeline B subset (12-17 days of life) ==\n")
cat("n samples:", nrow(phB), "\n")
print(table(phB$group, phB$bpd_label))
cat("\nDeclared GEO timepoint of the selected samples:\n")
print(table(phB$timepoint))
cat("\nDay-of-life distribution:\n")
print(table(phB$day))

# ---------------------------------------------------------- expression
message("\n== Reading expression table ==")
b <- grep("^!series_matrix_table_begin", lines)
e <- grep("^!series_matrix_table_end",   lines)
tab <- read.delim(text = lines[(b + 1):(e - 1)], header = TRUE,
                  row.names = 1, check.names = FALSE)
expr <- as.matrix(tab)
message(sprintf("expression matrix: %d probes x %d samples", nrow(expr), ncol(expr)))
message(sprintf("value range: %.2f - %.2f  (log2 RMA)", min(expr, na.rm=TRUE), max(expr, na.rm=TRUE)))

stopifnot(all(phB$gsm %in% colnames(expr)))
exprB <- expr[, phB$gsm, drop = FALSE]

# --------------------------------------------------- probe -> symbol
message("\n== Annotating probes to gene symbols ==")
sym <- AnnotationDbi::mapIds(hugene10sttranscriptcluster.db,
                             keys = rownames(exprB), keytype = "PROBEID",
                             column = "SYMBOL", multiVals = "first")
ok  <- !is.na(sym)
message(sprintf("probes with a gene symbol: %d / %d", sum(ok), length(sym)))
exprB <- exprB[ok, , drop = FALSE]
sym   <- sym[ok]

# collapse duplicate symbols: keep the probe with the highest mean signal
ord   <- order(rowMeans(exprB), decreasing = TRUE)
exprB <- exprB[ord, , drop = FALSE]
sym   <- sym[ord]
dup   <- duplicated(sym)
exprB <- exprB[!dup, , drop = FALSE]
rownames(exprB) <- sym[!dup]
message(sprintf("unique gene-level matrix: %d genes x %d samples", nrow(exprB), ncol(exprB)))

# ---------------------------------------------------------------- save
saveRDS(list(expr = exprB, pheno = phB, pheno_all = pheno),
        file.path(ROOT, "data", "gse32472_timelineB.rds"))

write.csv(phB[, c("gsm","subject","timepoint","day","group","bpd_label",
                  "sex","ga_weeks","birthweight_g")],
          file.path(ROOT, "tables", "T1_sample_metadata_timelineB.csv"),
          row.names = FALSE)

# CIBERSORT mixture file (linear space, tab-delimited, gene symbols)
mix <- 2^exprB
mixdf <- data.frame(GeneSymbol = rownames(mix), mix, check.names = FALSE)
write.table(mixdf, file.path(ROOT, "data", "mixture_timelineB.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)

message("\nDone. Mixture written to data/mixture_timelineB.txt")
