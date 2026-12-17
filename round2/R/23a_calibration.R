# Phase 3a -- calibration of rebuilt prediction tables against Table S3 (260 miRNA x gene pairs)
suppressPackageStartupMessages({library(org.Hs.eg.db); library(AnnotationDbi); library(jsonlite); library(data.table)})
R2 <- file.path(Sys.getenv("BPD_REV", "."), "round2"); TD <- file.path(R2, "data", "targets")
S <- readRDS(file.path(R2, "data", "r2_objects.rds")); down65 <- S$down65
MIR <- c("hsa-let-7b-5p","hsa-let-7c-5p","hsa-miR-27a-3p","hsa-miR-182-5p")
s3 <- fromJSON(file.path(R2, "data", "tableS3_pairs.json"))
grid <- expand.grid(mirna = MIR, gene = down65, stringsAsFactors = FALSE)
key <- paste(grid$mirna, grid$gene)
truth <- function(res) { y <- rep("No", nrow(grid)); m <- match(paste(s3$mirna, s3$gene), key); y[m] <- s3[[res]]; y == "Yes" }
agree <- function(call, res) { t <- truth(res); c(agree_pct = 100 * mean(call == t), n_yes_S3 = sum(t), n_yes_rebuilt = sum(call),
  both = sum(call & t), S3_only = sum(t & !call), rebuilt_only = sum(call & !t)) }

# ---- miRDB v6.0 (RefSeq -> symbol) ----
md <- fread(file.path(TD, "miRDB_v6.0_prediction_result.txt.gz"), header = FALSE, col.names = c("mirna","refseq","score"))
md <- md[mirna %in% MIR]
rs <- unique(sub("\\..*", "", md$refseq))
map <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, rs, c("SYMBOL"), "REFSEQ"))
md$gene <- map$SYMBOL[match(sub("\\..*", "", md$refseq), map$REFSEQ)]
cat(sprintf("miRDB rows for 4 miRNAs: %d; RefSeq mapped to symbol: %.1f%%\n", nrow(md), 100 * mean(!is.na(md$gene))))
res <- list()
for (thr in c(50, 60, 70, 80)) { g <- unique(md[score >= thr, paste(mirna, gene)]); res[[paste0("miRDB score >= ", thr)]] <- agree(key %in% g, "miRDB") }
# ---- miRWalk 3.0 export ----
mw <- rbindlist(lapply(MIR, function(m) { x <- fread(file.path(TD, "mirwalk", paste0(m, "_3UTR_bp095.csv")), encoding = "UTF-8"); names(x)[1] <- "mirnaid"; x }))
cat(sprintf("miRWalk rows (3'UTR, bindingp >= 0.95): %d; genes %d\n", nrow(mw), uniqueN(mw$genesymbol)))
for (thr in c(0.95, 0.97, 0.99, 1)) { g <- unique(mw[bindingp >= thr, paste(mirnaid, genesymbol)]); res[[sprintf("miRWalk bindingp >= %.2f", thr)]] <- agree(key %in% g, "miRWalk") }
cal <- do.call(rbind, res); print(round(cal, 1))
saveRDS(list(md = md, mw = mw, cal = cal, grid = grid), file.path(R2, "data", "targets_md_mw.rds"))
write.csv(data.frame(rule = rownames(cal), cal), file.path(R2, "tables", "R2_M3_calibration_TableS3.csv"), row.names = FALSE)
