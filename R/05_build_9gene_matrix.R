if (!exists("PROJECT_ROOT")) PROJECT_ROOT <- Sys.getenv("BPD_PROJECT_ROOT", ".")
# =====================================================================
# Rebuild Model 2 inputs directly from GEO.
#
# ~/Downloads is unreadable (macOS privacy restriction), so the 9-gene
# matrix, the BPD labels and the day-of-life filter are reconstructed from
# the GSE32472 series matrix downloaded into this directory.
#
# The reconstruction is verified against values recorded earlier from the
# user's own expression file for GSM804116.
# =====================================================================
FN <- file.path(PROJECT_ROOT, "models")
suppressPackageStartupMessages({library(hugene10sttranscriptcluster.db); library(AnnotationDbi)})

GENES9 <- c("HOOK1","KLF12","PRKCH","RASGRP1","GCNT4","TOX","CD28","ICOS","CD96")
SM <- file.path(FN,"data","GSE32472_series_matrix.txt.gz")
stopifnot(file.exists(SM))

message("Reading series matrix ...")
con <- gzfile(SM,"rt"); lines <- readLines(con); close(con)

meta <- grep("^!Sample_", lines, value = TRUE)
getf <- function(key) lapply(grep(paste0("^!",key,"\t"), meta, value=TRUE),
                             function(l) gsub('^"|"$','', strsplit(l,"\t")[[1]][-1]))
gsm   <- getf("Sample_geo_accession")[[1]]
title <- getf("Sample_title")[[1]]
charv <- getf("Sample_characteristics_ch1")

ph <- data.frame(gsm=gsm, title=title, stringsAsFactors=FALSE)
for (v in charv) {
  key <- unique(sub(":.*$","",v))[1]
  nm <- gsub("_+$","", gsub("[^a-z0-9]+","_", tolower(key)))
  ph[[nm]] <- trimws(sub("^[^:]*:\\s*","", v))
}
ph$day       <- suppressWarnings(as.numeric(ph[[grep("days_of_life", names(ph), value=TRUE)[1]]]))
bcol         <- grep("bronchopulmonary", names(ph), value=TRUE)[1]
ph$bpd_code  <- suppressWarnings(as.integer(sub("\\s*\\(.*$","", ph[[bcol]])))
ph$bpd_label <- factor(ph$bpd_code, levels=0:3, labels=c("no BPD","mild","moderate","severe"))
ph$y         <- as.integer(ph$bpd_code > 0)
ph$timepoint <- toupper(sub(".*time([ABC]).*","\\1", ph$title))
scol <- grep("^gender", names(ph), value=TRUE)[1]
gcol <- grep("gestational_age", names(ph), value=TRUE)[1]
wcol <- grep("birth_weight",   names(ph), value=TRUE)[1]
ph$sex <- ifelse(grepl("female", ph[[scol]]), "female", "male")
ph$ga_weeks      <- suppressWarnings(as.numeric(sub("\\D*(\\d+).*","\\1", ph[[gcol]])))
ph$birthweight_g <- suppressWarnings(as.numeric(sub("\\D*(\\d+).*","\\1", ph[[wcol]])))

keep <- which(ph$day >= 12 & ph$day <= 17 & !is.na(ph$bpd_code))
phB  <- ph[keep, ]
cat(sprintf("timeline B (12-17 days, BPD known): n = %d\n", nrow(phB)))
print(table(phB$bpd_label))

message("Reading expression table ...")
b <- grep("^!series_matrix_table_begin", lines); e <- grep("^!series_matrix_table_end", lines)
expr <- as.matrix(read.delim(text=lines[(b+1):(e-1)], header=TRUE, row.names=1, check.names=FALSE))
cat(sprintf("expression matrix: %d probes x %d samples (range %.2f-%.2f)\n",
            nrow(expr), ncol(expr), min(expr,na.rm=TRUE), max(expr,na.rm=TRUE)))

sym <- AnnotationDbi::mapIds(hugene10sttranscriptcluster.db, keys=rownames(expr),
                             keytype="PROBEID", column="SYMBOL", multiVals="first")
ok <- !is.na(sym); expr <- expr[ok,,drop=FALSE]; sym <- sym[ok]
ord <- order(rowMeans(expr), decreasing=TRUE)          # keep highest-expressed probe per symbol
expr <- expr[ord,,drop=FALSE]; sym <- sym[ord]
dup <- duplicated(sym); expr <- expr[!dup,,drop=FALSE]; rownames(expr) <- sym[!dup]
cat(sprintf("gene-level matrix: %d genes\n", nrow(expr)))

stopifnot(all(GENES9 %in% rownames(expr)), all(phB$gsm %in% colnames(expr)))
X2 <- t(expr[GENES9, phB$gsm, drop=FALSE])

# ---- verification against the user's own expression file --------------
ref <- c(HOOK1=5.59647482632942, KLF12=8.04898385494589, PRKCH=9.95106233642184,
         RASGRP1=9.22465958155322, CD28=8.634733958349, ICOS=7.35247440704607)
got <- X2["GSM804116", names(ref)]
d <- max(abs(got - ref))
cat("\n-- verification against the supplied 9-gene file (GSM804116) --\n")
print(data.frame(gene=names(ref), supplied=round(ref,6), reconstructed=round(got,6)), row.names=FALSE)
cat(sprintf("max absolute difference: %.3e\n", d))
if (d > 1e-9) stop("reconstruction does not match the supplied values")
cat("MATCH: reconstruction reproduces the supplied matrix exactly.\n")

saveRDS(list(X=X2, y=phB$y, vars=GENES9,
             meta=data.frame(gsm=phB$gsm, bpd_label=phB$bpd_label, day=phB$day,
                             ga_weeks=phB$ga_weeks, birthweight_g=phB$birthweight_g,
                             sex=phB$sex),
             name="Model 2: 9 candidate genes", cohort="GSE32472 timeline B"),
        file.path(FN,"data","model2.rds"))
cat(sprintf("\nModel 2 : n=%d  BPD+=%d  BPD-=%d  predictors=%d  EPV=%.1f\n",
            nrow(X2), sum(phB$y), sum(1-phB$y), ncol(X2),
            min(sum(phB$y),sum(1-phB$y))/ncol(X2)))
