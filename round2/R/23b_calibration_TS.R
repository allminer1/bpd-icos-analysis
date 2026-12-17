suppressPackageStartupMessages({library(jsonlite); library(data.table)})
R2 <- file.path(Sys.getenv("BPD_REV", "."), "round2"); TD <- file.path(R2, "data", "targets")
S <- readRDS(file.path(R2, "data", "r2_objects.rds")); down65 <- S$down65
MIR <- c("hsa-let-7b-5p","hsa-let-7c-5p","hsa-miR-27a-3p","hsa-miR-182-5p")
FAM <- c(`hsa-let-7b-5p` = "let-7-5p/98-5p", `hsa-let-7c-5p` = "let-7-5p/98-5p", `hsa-miR-27a-3p` = "miR-27-3p", `hsa-miR-182-5p` = "miR-182-5p")
s3 <- fromJSON(file.path(R2, "data", "tableS3_pairs.json"))
grid <- expand.grid(mirna = MIR, gene = down65, stringsAsFactors = FALSE); key <- paste(grid$mirna, grid$gene)
t3 <- rep(FALSE, nrow(grid)); t3[match(paste(s3$mirna, s3$gene)[s3$TargetScan == "Yes"], key)] <- TRUE
ts <- fread(file.path(TD, "ts8_sites_3families.tsv"), header = FALSE, col.names = c("gene","family","file","pctile"))
ts$cons <- grepl("\\.consSite", ts$file)
call <- function(sub) { g <- unique(paste(sub$family, sub$gene)); paste(FAM[grid$mirna], grid$gene) %in% g }
ev <- function(cl, lab) data.frame(rule = lab, agree_pct = 100*mean(cl == t3), n_yes_S3 = sum(t3), n_yes_rebuilt = sum(cl),
                                   both = sum(cl & t3), S3_only = sum(t3 & !cl), rebuilt_only = sum(cl & !t3))
cal <- rbind(ev(call(ts[cons == TRUE]), "TargetScan 8.0 conserved sites only"),
             ev(call(ts), "TargetScan 8.0 all sites (conserved + poorly conserved)"))
print(cal, row.names = FALSE)
bad <- data.frame(grid, S3 = t3, cons = call(ts[cons == TRUE]), all = call(ts))[t3 != call(ts[cons == TRUE]) | t3 != call(ts), ]
cat("\nDiscordant pairs:\n"); print(bad, row.names = FALSE)
old <- read.csv(file.path(R2, "tables", "R2_M3_calibration_TableS3.csv"))
write.csv(rbind(old, cal), file.path(R2, "tables", "R2_M3_calibration_TableS3.csv"), row.names = FALSE)
