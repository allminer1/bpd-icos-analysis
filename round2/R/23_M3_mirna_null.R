# =====================================================================
# Round 2 / Phase 3 -- Reviewer 3 M3 and Reviewer 2 comment 1:
# null-model tests of the miRNA -> target-gene link
#   3a prediction tables (calibrated against Table S3; see 23a/23b)
#   3b universe
#   3c Fisher (down vs up control), matched random sets, genome-wide shift,
#      targets vs non-targets among T-cell genes
#   3d the miRNA panel itself in the original cohort (n = 41)
# Decision rule written to logs/decisions_R2.md before this script was run.
# =====================================================================
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))   # placeholders contain – Δ ρ ≥; a C locale would escape them
set.seed(20261011)
REV <- Sys.getenv("BPD_REV", "."); R2 <- file.path(REV, "round2"); TD <- file.path(R2, "data", "targets")
suppressPackageStartupMessages({library(data.table); library(jsonlite); library(dplyr); library(ggplot2); library(patchwork)})
sink(file.path(R2, "logs", "23_M3_mirna_null.log"), split = TRUE); cat("Phase 3 run:", format(Sys.time()), "\n")
S <- readRDS(file.path(R2, "data", "r2_objects.rds")); P1 <- readRDS(file.path(R2, "data", "phase1_results.rds"))
d <- S$d; down65 <- S$down65; up53 <- S$up_genes
PH <- file.path(R2, "tables", "placeholders_R2.json"); PHL <- fromJSON(PH); put <- function(k, v) PHL[[k]] <<- v
fmt_p <- function(p) ifelse(p < 0.001, formatC(p, format = "e", digits = 1), sprintf("%.3f", p))
B <- 10000
MIR <- c("hsa-let-7b-5p","hsa-let-7c-5p","hsa-miR-27a-3p","hsa-miR-182-5p")
FAM <- c(`hsa-let-7b-5p` = "let7", `hsa-let-7c-5p` = "let7", `hsa-miR-27a-3p` = "miR27a", `hsa-miR-182-5p` = "miR182")
TSFAM <- c(`let-7-5p/98-5p` = "let7", `miR-27-3p` = "miR27a", `miR-182-5p` = "miR182")

# ------------------------------------------------------------------ 3a. prediction tables
mm <- readRDS(file.path(R2, "data", "targets_md_mw.rds"))
miRDB  <- lapply(setNames(MIR, MIR), function(m) unique(na.omit(mm$md[mirna == m & score >= 50]$gene)))
miRWalk <- lapply(setNames(MIR, MIR), function(m) unique(mm$mw[mirnaid == m & bindingp >= 0.95]$genesymbol))
ts <- fread(file.path(TD, "ts8_sites_3families.tsv"), header = FALSE, col.names = c("gene","family","file","pctile"))
ts <- ts[grepl("\\.consSite", file)]
TScons <- lapply(setNames(MIR, MIR), function(m) unique(ts[TSFAM[family] == FAM[m]]$gene))
cal <- read.csv(file.path(R2, "tables", "R2_M3_calibration_TableS3.csv"))
put("M3.calibration_pct", "TargetScan 8.0 conserved sites 100% (20/20 calls), miRDB v6.0 score ≥ 50 100% (20/20), miRWalk 3.0 binding probability ≥ 0.95 98.5% (25/25 calls plus 4 additional pairs) across all 260 miRNA–gene pairs")

# ------------------------------------------------------------------ 3b. universe
utr <- readRDS(file.path(R2, "data", "utr3_length_hg38.rds"))
tsgenes <- readLines(file.path(TD, "ts8_all_genes.txt"))
consN <- fread(file.path(TD, "ts8_conserved_site_counts_allfam.tsv"), header = FALSE, col.names = c("gene","n"))
gl <- function(tt) { tt <- tt[order(tt$P.Value), ]; tt[!duplicated(tt$sym), ] }
U <- gl(P1$TT$U); A1 <- gl(P1$TT$A1)
univ <- Reduce(intersect, list(U$sym, utr$symbol, tsgenes, rownames(d$expr)))
cat(sprintf("Universe: %d genes (DE-tested, gene-level, with 3'UTR annotation in hg38 and TargetScan 8.0)\n", length(univ)))
cat(sprintf("  of the 65 down-genes in universe: %d | of the 53 up-genes: %d\n", sum(down65 %in% univ), sum(up53 %in% univ)))
put("M3.universe_n", format(length(univ), big.mark = ","))
G <- data.table(gene = univ)
G[, utrlen := utr$len[match(gene, utr$symbol)]]
G[, meanexpr := rowMeans(d$expr[gene, ])]
G[, tsN := consN$n[match(gene, consN$gene)]][is.na(tsN), tsN := 0]
G[, lfc_U := U$logFC[match(gene, U$sym)]]; G[, lfc_A1 := A1$logFC[match(gene, A1$sym)]]
G[, down := gene %in% down65]; G[, up := gene %in% up53]

# target calls per miRNA and resource -> gene-level definitions
for (m in MIR) { G[, (paste0("TS_", m)) := gene %in% TScons[[m]]]; G[, (paste0("DB_", m)) := gene %in% miRDB[[m]]]
                 G[, (paste0("MW_", m)) := gene %in% miRWalk[[m]]] }
nres <- function(m) G[[paste0("TS_", m)]] + G[[paste0("DB_", m)]] + G[[paste0("MW_", m)]]
G[, t_any := Reduce(`|`, lapply(MIR, function(m) nres(m) >= 1))]
G[, t_cons := Reduce(`|`, lapply(MIR, function(m) nres(m) >= 2))]
for (f in unique(FAM)) { ms <- names(FAM)[FAM == f]
  G[, (paste0("any_", f)) := Reduce(`|`, lapply(ms, function(m) nres(m) >= 1))]
  G[, (paste0("cons_", f)) := Reduce(`|`, lapply(ms, function(m) nres(m) >= 2))] }
cat(sprintf("Target rate in universe: any resource %.1f%%, >= 2 resources %.1f%%\n", 100*mean(G$t_any), 100*mean(G$t_cons)))
cat("Consensus (>=2) targets among the 65:", paste(sort(G[down & t_cons]$gene), collapse = ", "), "\n")
jac <- sapply(MIR, function(m) { a <- G[[paste0("TS_", m)]]; b <- G[[paste0("DB_", m)]]; sum(a & b) / sum(a | b) })
cat("Jaccard TargetScan vs miRDB per miRNA (universe):", paste(sprintf("%s %.2f", MIR, jac), collapse = "; "), "\n")
cat("  note: let-7b-5p and let-7c-5p share the let-7/98 seed; TargetScan calls are identical; TargetScan and miRDB are both seed-based.\n")
put("M3.TS_miRDB_jaccard", paste(sprintf("%s %.2f", sub("hsa-", "", MIR), jac), collapse = "; "))

# ------------------------------------------------------------------ 3c.1-2 Fisher, down vs up control
fis <- function(set, tcol, lab) { x <- G[[set]]; t <- G[[tcol]]
  ft <- fisher.test(table(factor(x, c(FALSE, TRUE)), factor(t, c(FALSE, TRUE))))
  data.frame(gene_set = lab, target_def = tcol, n_set = sum(x), observed = sum(x & t), expected = sum(x) * mean(t),
             OR = unname(ft$estimate), lo = ft$conf.int[1], hi = ft$conf.int[2], P = ft$p.value) }
defs <- c("t_any","t_cons", paste0("any_", unique(FAM)), paste0("cons_", unique(FAM)))
FT <- rbind(do.call(rbind, lapply(defs, function(t) fis("down", t, "65 down-genes"))),
            do.call(rbind, lapply(defs, function(t) fis("up",   t, "53 up-genes (control)"))))
cat("\n== Fisher tests (target status vs gene set; universe as background) ==\n"); print(FT, row.names = FALSE, digits = 3)
write.csv(FT, file.path(R2, "tables", "R2_M3_fisher.csv"), row.names = FALSE)
g <- function(s, t, col) FT[FT$gene_set == s & FT$target_def == t, col]
for (t in c("any","cons")) { tc <- paste0("t_", t)
  put(sprintf("M3.down_obs_%s", t), as.character(g("65 down-genes", tc, "observed")))
  put(sprintf("M3.down_exp_%s", t), sprintf("%.1f", g("65 down-genes", tc, "expected")))
  put(sprintf("M3.down_OR_%s", t), sprintf("%.2f (95%% CI %.2f–%.2f)", g("65 down-genes", tc, "OR"), g("65 down-genes", tc, "lo"), g("65 down-genes", tc, "hi")))
  put(sprintf("M3.down_P_%s", t), fmt_p(g("65 down-genes", tc, "P")))
  put(sprintf("M3.up_OR_%s", t), sprintf("%.2f (95%% CI %.2f–%.2f)", g("53 up-genes (control)", tc, "OR"), g("53 up-genes (control)", tc, "lo"), g("53 up-genes (control)", tc, "hi")))
  put(sprintf("M3.up_P_%s", t), fmt_p(g("53 up-genes (control)", tc, "P"))) }

# ------------------------------------------------------------------ 3c.3 matched random sets
qbin <- function(x, k) { br <- unique(quantile(x, seq(0, 1, length.out = k + 1), na.rm = TRUE)); as.integer(cut(x, br, include.lowest = TRUE)) }
G[, bin := paste(qbin(log(utrlen), 10), qbin(meanexpr, 3), qbin(tsN, 3))]
obs_genes <- G[down == TRUE]$gene
pool <- split(G[down == FALSE]$gene, G[down == FALSE]$bin)
need <- table(G[down == TRUE]$bin)
short <- names(need)[sapply(names(need), function(b) length(pool[[b]]) < need[[b]])]
cat(sprintf("\n== Matched random sets: %d bins used by the 65 genes; bins with too few genes: %d ==\n", length(need), length(short)))
tvec_any <- setNames(G$t_any, G$gene); tvec_cons <- setNames(G$t_cons, G$gene)
null <- t(replicate(B, { s <- unlist(lapply(names(need), function(b) sample(pool[[b]], need[[b]], replace = length(pool[[b]]) < need[[b]])))
  c(any = sum(tvec_any[s]), cons = sum(tvec_cons[s])) }))
obs <- c(any = sum(tvec_any[obs_genes]), cons = sum(tvec_cons[obs_genes]))
MN <- data.frame(target_def = c("any resource", ">= 2 resources"), observed = obs, null_mean = colMeans(null),
                 null_lo = apply(null, 2, quantile, .025), null_hi = apply(null, 2, quantile, .975),
                 empirical_P = (1 + colSums(sweep(null, 2, obs, ">="))) / (B + 1), B = B)
print(MN, row.names = FALSE, digits = 3)
write.csv(MN, file.path(R2, "tables", "R2_M3_matched_null.csv"), row.names = FALSE)
put("M3.matched_P_any", sprintf("%s (observed %d vs matched-null mean %.1f, 95%% range %g–%g; B = %d)", fmt_p(MN$empirical_P[1]), obs[1], MN$null_mean[1], MN$null_lo[1], MN$null_hi[1], B))
put("M3.matched_P_cons", sprintf("%s (observed %d vs matched-null mean %.1f, 95%% range %g–%g)", fmt_p(MN$empirical_P[2]), obs[2], MN$null_mean[2], MN$null_lo[2], MN$null_hi[2]))

# ------------------------------------------------------------------ 3c.4 genome-wide shift
shift <- do.call(rbind, lapply(unique(FAM), function(f) do.call(rbind, lapply(c("lfc_U","lfc_A1"), function(lf) {
  m <- lm(reformulate(c(paste0("any_", f), "log(utrlen)", "meanexpr"), lf), G); s <- summary(m)$coefficients
  b <- s[paste0("any_", f, "TRUE"), ]
  data.frame(family = f, model = sub("lfc_", "", lf), n_targets = sum(G[[paste0("any_", f)]]), beta = b[1], se = b[2],
             P_one_sided_lower = pt(b[3], df = m$df.residual)) }))))
cat("\n== Genome-wide shift: log2FC ~ target + log(3'UTR length) + mean expression ==\n"); print(shift, row.names = FALSE, digits = 3)
write.csv(shift, file.path(R2, "tables", "R2_M3_shift.csv"), row.names = FALSE)
sh_txt <- function(md) { s <- shift[shift$model == md, ]; paste(sprintf("%s β = %+.4f (one-sided P = %s)", s$family, s$beta, fmt_p(s$P_one_sided_lower)), collapse = "; ") }
put("M3.shift_U", sh_txt("U")); put("M3.shift_A1", sh_txt("A1"))
s1 <- shift[shift$model == "A1", ]
put("M3.shift_A1_text", if (any(s1$beta < 0 & s1$P_one_sided_lower < 0.05)) "predicted targets of at least one family were shifted downward after adjustment" else
    "predicted targets were not shifted downward relative to non-targets for any miRNA family after adjustment")

# ------------------------------------------------------------------ 3c.5 targets vs non-targets among T-cell genes
tcr <- intersect(P1$tcr, G$gene)
TV <- do.call(rbind, lapply(list(list("KEGG TCR genes", G$gene %in% tcr), list("65 down-genes", G$down)), function(z) {
  Gs <- G[z[[2]]]; do.call(rbind, lapply(c("lfc_U","lfc_A1"), function(lf) {
    w <- wilcox.test(Gs[[lf]][Gs$t_any], Gs[[lf]][!Gs$t_any], exact = FALSE)
    m <- lm(reformulate(c("t_any", "log(utrlen)", "meanexpr"), lf), Gs); s <- summary(m)$coefficients["t_anyTRUE", ]
    data.frame(gene_set = z[[1]], model = sub("lfc_", "", lf), n_targets = sum(Gs$t_any), n_nontargets = sum(!Gs$t_any),
               median_lfc_targets = median(Gs[[lf]][Gs$t_any]), median_lfc_nontargets = median(Gs[[lf]][!Gs$t_any]),
               wilcox_P = w$p.value, lm_beta = s[1], lm_P = s[4]) })) }))
cat("\n== Predicted targets vs non-targets among T-cell genes ==\n"); print(TV, row.names = FALSE, digits = 3)
write.csv(TV, file.path(R2, "tables", "R2_M3_target_vs_nontarget.csv"), row.names = FALSE)
nt <- G[down == TRUE & t_any == FALSE][order(lfc_U)]
cat("Non-target genes among the 65 (no prediction by any resource for any of the 4 miRNAs):\n"); print(nt[, .(gene, lfc_U = round(lfc_U, 2))])
key_t <- intersect(c("CD3D","CD3E","CD3G","LCK","ZAP70","CD2","CD5","CD6","CD247","LAT","ITK","TRAT1"), G[down == TRUE]$gene)
cat("Canonical T-cell genes among the 65 and their target status:\n"); print(G[gene %in% key_t, .(gene, target_any = t_any, target_cons = t_cons, lfc_U = round(lfc_U, 2))])
put("M3.nontarget_examples", paste(sprintf("%s (log2FC %.2f)", nt$gene[nt$gene %in% key_t | seq_len(nrow(nt)) <= 6], nt$lfc_U[nt$gene %in% key_t | seq_len(nrow(nt)) <= 6]), collapse = ", "))
tv65 <- TV[TV$gene_set == "65 down-genes" & TV$model == "U", ]; tvk <- TV[TV$gene_set == "KEGG TCR genes" & TV$model == "U", ]
put("M3.target_vs_nontarget_T", sprintf("among the 65 genes, predicted targets (n = %d) and non-targets (n = %d) had median log2FC %.2f and %.2f (Wilcoxon P = %s); among KEGG T-cell receptor genes, %.2f vs %.2f (P = %s)",
    tv65$n_targets, tv65$n_nontargets, tv65$median_lfc_targets, tv65$median_lfc_nontargets, fmt_p(tv65$wilcox_P),
    tvk$median_lfc_targets, tvk$median_lfc_nontargets, fmt_p(tvk$wilcox_P)))

# ------------------------------------------------------------------ verdict (pre-specified rule)
c1 <- MN$empirical_P[1] < 0.05
dn <- FT[FT$gene_set == "65 down-genes" & FT$target_def == "t_any", ]; upc <- FT[FT$gene_set == "53 up-genes (control)" & FT$target_def == "t_any", ]
c2 <- (upc$lo > dn$OR | upc$hi < dn$OR) | upc$P >= 0.05
c3 <- any(s1$beta < 0 & s1$P_one_sided_lower < 0.05)
verdict <- if (c1 && c2 && c3) "supported" else "not supported"
cat(sprintf("\n== Verdict: (i) matched-null P < 0.05: %s; (ii) up-gene control not similarly enriched: %s; (iii) negative shift under A1 for >= 1 family: %s  ->  %s ==\n",
            c1, c2, c3, toupper(verdict)))
put("M3.verdict", verdict)

# ------------------------------------------------------------------ supplementary CDF figure
cd <- rbindlist(lapply(unique(FAM), function(f) rbindlist(lapply(c("lfc_U","lfc_A1"), function(lf)
  data.table(family = f, model = ifelse(lf == "lfc_U", "Unadjusted", "Adjusted (A1)"), lfc = G[[lf]],
             status = ifelse(G[[paste0("any_", f)]], "predicted target", "non-target"))))))
cd$model <- factor(cd$model, levels = c("Unadjusted", "Adjusted (A1)"))
cd$family <- factor(c(let7 = "let-7b/c-5p (let-7 family)", miR27a = "miR-27a-3p", miR182 = "miR-182-5p")[cd$family], levels = c("let-7b/c-5p (let-7 family)", "miR-27a-3p", "miR-182-5p"))
pc <- ggplot(cd, aes(lfc, colour = status)) + stat_ecdf(linewidth = .7) + facet_grid(model ~ family) +
  coord_cartesian(xlim = c(-.4, .4)) + scale_colour_manual(values = c(`predicted target` = "#D55E00", `non-target` = "#0072B2"), name = NULL) +
  labs(x = expression(log[2]*" fold change, BPD vs no BPD (GSE32472)"), y = "Cumulative fraction of genes",
       title = "Expression changes of predicted targets and non-targets") +
  theme_bw(base_size = 11) + theme(legend.position = "bottom", panel.grid.minor = element_blank())
ggsave(file.path(R2, "figures", "R2_FigS_miRNA_target_CDF.png"), pc, width = 10, height = 6, dpi = 600)
ggsave(file.path(R2, "figures", "R2_FigS_miRNA_target_CDF.tiff"), pc, width = 10, height = 6, dpi = 600, compression = "lzw")

# ------------------------------------------------------------------ 3d. the miRNA panel, original cohort
mi <- read.csv(file.path(REV, "..", "stage6_models", "data", "mirna_clean.csv"), check.names = FALSE)
cl <- read.csv(file.path(R2, "data", "mirna_cohort_clinical.csv")); sx <- read.csv(file.path(R2, "data", "mirna_cohort_sex.csv"))
mi <- merge(merge(mi, cl, by = "sample"), sx, by = "sample", all.x = TRUE)
stopifnot(nrow(mi) == 41, all(mi$y == mi$bpd))
mirs <- c("let-7b-5p","let-7c-5p","miR-27a-3p","miR-182-5p")
hedges <- function(a, b) { n1 <- length(a); n2 <- length(b); sp <- sqrt(((n1-1)*var(a)+(n2-1)*var(b))/(n1+n2-2))
  g <- (1 - 3/(4*(n1+n2)-9)) * (mean(a)-mean(b))/sp; se <- sqrt((n1+n2)/(n1*n2) + g^2/(2*(n1+n2))); c(g, g-1.96*se, g+1.96*se) }
ME <- do.call(rbind, lapply(mirs, function(m) { x <- mi[[m]]; z <- as.numeric(scale(x)); h <- hedges(x[mi$y == 1], x[mi$y == 0])
  f1 <- summary(lm(z ~ y + ga_weeks + I(birthweight_g/100), mi))$coefficients["y", ]; c1 <- confint(lm(z ~ y + ga_weeks + I(birthweight_g/100), mi))["y", ]
  m2 <- lm(z ~ y + ga_weeks + I(birthweight_g/100) + male, mi); f2 <- summary(m2)$coefficients["y", ]; c2 <- confint(m2)["y", ]
  data.frame(miRNA = m, mean_BPD = mean(x[mi$y == 1]), mean_noBPD = mean(x[mi$y == 0]), mean_diff = mean(x[mi$y == 1]) - mean(x[mi$y == 0]),
             hedges_g = h[1], g_lo = h[2], g_hi = h[3], P_welch = t.test(x[mi$y == 1], x[mi$y == 0])$p.value,
             adj_GA_BW_SD = f1[1], adj_lo = c1[1], adj_hi = c1[2], adj_P = f1[4],
             adj_GA_BW_sex_SD = f2[1], adj2_lo = c2[1], adj2_hi = c2[2], adj2_P = f2[4], n_adj2 = nobs(m2)) }))
cat("\n== 3d. miRNA panel, original cohort (n = 41; GA and birth weight from blood2.xlsx; sex from the second file, 40/41) ==\n")
print(ME, row.names = FALSE, digits = 3)
cat(sprintf("GA vs BPD in this cohort: %.1f vs %.1f weeks (Wilcoxon P = %s)\n", mean(mi$ga_weeks[mi$y == 1]), mean(mi$ga_weeks[mi$y == 0]),
            fmt_p(wilcox.test(ga_weeks ~ y, mi, exact = FALSE)$p.value)))
write.csv(ME, file.path(R2, "tables", "R2_M3_mirna_panel_effects.csv"), row.names = FALSE)
put("M3.mirna_effects", paste(sprintf("%s g = %.2f (95%% CI %.2f–%.2f)", ME$miRNA, ME$hedges_g, ME$g_lo, ME$g_hi), collapse = "; "))
put("M3.mirna_effects_adj", paste(sprintf("%s %.2f SD (95%% CI %.2f–%.2f; P = %s)", ME$miRNA, ME$adj_GA_BW_SD, ME$adj_lo, ME$adj_hi, fmt_p(ME$adj_P)), collapse = "; "))

saveRDS(list(G = G, FT = FT, MN = MN, null = null, shift = shift, TV = TV, ME = ME, verdict = verdict, jac = jac),
        file.path(R2, "data", "phase3_results.rds"))
write(toJSON(PHL, auto_unbox = TRUE, pretty = TRUE), PH); cat("\nPlaceholders now:", length(PHL), "keys\n"); sink()
