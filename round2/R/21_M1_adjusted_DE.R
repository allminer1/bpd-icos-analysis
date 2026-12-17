# =====================================================================
# Round 2 / Phase 1 -- Reviewer 3, M1: confounding by prematurity
#   1a adjusted limma (U, A1, A1-lin, A1-cat) on the 95 GSE32472 samples
#   1b a-priori gene-set test (KEGG TCR signalling) under U and A1
#   1c candidate list and enrichment under A1
#   1d nine genes and module score, adjusted, both cohorts
#   1e replication of the 65-gene set in GSE220135 (camera / fry)
#   1f GA-stratified and GA-matched analyses
# Definitions fixed in logs/decisions_R2.md before this script was run.
# =====================================================================
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))   # placeholders contain – Δ ρ ≥; a C locale would escape them
set.seed(20261011)
REV <- Sys.getenv("BPD_REV", "."); R2 <- file.path(REV, "round2")
suppressPackageStartupMessages({
  library(limma); library(splines); library(logistf); library(MatchIt); library(car)
  library(msigdbr); library(fgsea); library(clusterProfiler); library(ReactomePA); library(org.Hs.eg.db)
  library(jsonlite); library(dplyr)
})
sink(file.path(R2, "logs", "21_M1_adjusted_DE.log"), split = TRUE)
cat("Phase 1 run:", format(Sys.time()), "\n")
S <- readRDS(file.path(R2, "data", "r2_objects.rds"))
d <- S$d; cl <- S$clin95; down65 <- S$down65; up53 <- S$up_genes; G9 <- d$GENES9
PH <- file.path(R2, "tables", "placeholders_R2.json"); PHL <- fromJSON(PH)
put <- function(k, v) PHL[[k]] <<- v
fmt_or <- function(or, lo, hi, p) sprintf("%.2f (95%% CI %.2f–%.2f; P = %s)", or, lo, hi, fmt_p(p))
fmt_p  <- function(p) ifelse(p < 0.001, formatC(p, format = "e", digits = 1), sprintf("%.3f", p))

# ------------------------------------------------------------------ covariates
cv <- data.frame(y = factor(ifelse(cl$y == 1, "bpd", "cont"), levels = c("cont","bpd")),
                 ga = cl$ga_weeks, bw100 = cl$birthweight_g / 100, male = cl$male, day = cl$day)
cv$ga_cat <- cut(cv$ga, c(-Inf, 25, 27, 29, Inf), labels = c("<=25","26-27","28-29",">=30"))
cat("\nGA category x BPD (A1-cat):\n"); print(table(cv$ga_cat, cv$y))
if (any(table(cv$ga_cat, cv$y) < 3)) {
  cv$ga_cat <- cut(cv$ga, c(-Inf, 27, 29, Inf), labels = c("<=27","28-29",">=30"))
  cat("sparse cells -> merged to <=27 / 28-29 / >=30\n"); print(table(cv$ga_cat, cv$y))
}
designs <- list(
  U        = model.matrix(~ y, cv),
  A1       = model.matrix(~ y + ns(ga, df = 3) + bw100 + male + day, cv),
  `A1-lin` = model.matrix(~ y + ga + bw100 + male + day, cv),
  `A1-cat` = model.matrix(~ y + ga_cat + bw100 + male + day, cv))
vf <- car::vif(lm(rnorm(nrow(cv)) ~ y + ns(ga, df = 3) + bw100 + male + day, cv))
vf_lin <- car::vif(lm(rnorm(nrow(cv)) ~ y + ga + bw100 + male + day, cv))
cat("\nVIF / GVIF^(1/(2df)), A1:\n"); print(round(vf, 2)); cat("VIF, A1-lin:\n"); print(round(vf_lin, 2))
put("M1.vif_max", sprintf("%.2f", max(vf_lin)))
put("M1.vif_text", sprintf("variance inflation factors %.2f–%.2f (linear-GA model; GVIF^(1/2df) for the spline model %.2f–%.2f)",
                           min(vf_lin), max(vf_lin), min(vf[, 3]), max(vf[, 3])))

# ------------------------------------------------------------------ 1a. limma, 95 samples
M95 <- normalizeBetweenArrays(d$probes, method = "quantile"); sym <- d$probe_sym[rownames(M95)]
run <- function(des, weights = FALSE) {
  fit <- if (weights) eBayes(lmFit(vooma(M95, des), des)) else eBayes(lmFit(M95, des))
  tt <- topTable(fit, coef = "ybpd", number = Inf, adjust.method = "BH", sort.by = "none")
  tt$sym <- sym[rownames(tt)]; tt[!is.na(tt$sym), ] }
gene_level <- function(tt) {                      # one row per gene: its most significant probe
  tt <- tt[order(tt$P.Value), ]; tt[!duplicated(tt$sym), ] }
calls <- function(tt) { s <- tt$adj.P.Val < 0.05 & abs(tt$logFC) >= 0.5
  list(down = unique(tt$sym[s & tt$logFC < 0]), up = unique(tt$sym[s & tt$logFC > 0]),
       down_q = unique(tt$sym[tt$adj.P.Val < 0.05 & tt$logFC < 0])) }
TT  <- lapply(designs, run)
TTv <- lapply(designs[c("U","A1")], run, weights = TRUE)
C   <- lapply(TT, calls); Cv <- lapply(TTv, calls)

U_gl <- gene_level(TT$U)
ref_probe <- setNames(rownames(U_gl), U_gl$sym)[down65]     # probe carrying each of the 65 under U (95)
summ <- do.call(rbind, lapply(names(TT), function(k) {
  tt <- TT[[k]]; lf <- tt[ref_probe, "logFC"]; lfu <- TT$U[ref_probe, "logFC"]
  data.frame(model = k, weights = "none", n_down = length(C[[k]]$down), n_up = length(C[[k]]$up),
             overlap65 = sum(down65 %in% C[[k]]$down), overlap65_qonly = sum(down65 %in% C[[k]]$down_q),
             median_attenuation_pct = 100 * median(1 - abs(lf) / abs(lfu)),
             rho_logFC_all = cor(TT$U$logFC, tt$logFC, method = "spearman"),
             rho_logFC_65 = cor(lfu, lf, method = "spearman"), cand9_down = sum(G9 %in% C[[k]]$down)) }))
summ <- rbind(summ, do.call(rbind, lapply(names(TTv), function(k) data.frame(model = k, weights = "vooma",
  n_down = length(Cv[[k]]$down), n_up = length(Cv[[k]]$up), overlap65 = sum(down65 %in% Cv[[k]]$down),
  overlap65_qonly = sum(down65 %in% Cv[[k]]$down_q), median_attenuation_pct = NA, rho_logFC_all = NA,
  rho_logFC_65 = NA, cand9_down = sum(G9 %in% Cv[[k]]$down)))))
cat("\n== 1a. Differential expression, 95 samples ==\n"); print(summ, row.names = FALSE, digits = 3)
write.csv(summ, file.path(R2, "tables", "R2_M1_DE_summary.csv"), row.names = FALSE)
a1 <- summ[summ$model == "A1" & summ$weights == "none", ]
put("M1.n_down_A1", as.character(a1$n_down)); put("M1.n_up_A1", as.character(a1$n_up))
put("M1.n_overlap_A1", as.character(a1$overlap65)); put("M1.n_overlap_A1_qonly", as.character(a1$overlap65_qonly))
put("M1.median_attenuation_A1", sprintf("%.0f%%", a1$median_attenuation_pct))
put("M1.rho_logFC_A1", sprintf("ρ = %.2f across all genes and %.2f across the 65 genes", a1$rho_logFC_all, a1$rho_logFC_65))
put("M1.n_overlap_A1lin", as.character(summ$overlap65[summ$model == "A1-lin"]))
put("M1.n_overlap_A1cat", as.character(summ$overlap65[summ$model == "A1-cat"]))
cat("\n65 genes still meeting both thresholds under A1:", paste(intersect(down65, C$A1$down), collapse = ", "), "\n")
cat("New down-genes under A1 (not in the 65):", paste(setdiff(C$A1$down, down65), collapse = ", "), "\n")

nine <- do.call(rbind, lapply(c("U","A1"), function(k) { g <- gene_level(TT[[k]]); g <- g[g$sym %in% G9, ]
  data.frame(model = k, gene = g$sym, log2FC = g$logFC, t = g$t, P = g$P.Value, q_genomewide = g$adj.P.Val) }))
nine <- nine[order(nine$gene, nine$model), ]
cat("\nNine candidates, U vs A1:\n"); print(nine, row.names = FALSE, digits = 3)
write.csv(nine, file.path(R2, "tables", "R2_M1_nine_genes_DE.csv"), row.names = FALSE)

# ------------------------------------------------------------------ 1b. KEGG TCR, camera / fry
kg <- msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP:KEGG_LEGACY")
tcr <- unique(kg$gene_symbol[kg$gs_name == "KEGG_T_CELL_RECEPTOR_SIGNALING_PATHWAY"])
E  <- d$expr; idx <- list(TCR = which(rownames(E) %in% tcr))
cat(sprintf("\n== 1b. KEGG_T_CELL_RECEPTOR_SIGNALING_PATHWAY (MSigDB KEGG_LEGACY, %s): %d genes, %d on array ==\n",
            as.character(packageVersion("msigdbr")), length(tcr), length(idx$TCR)))
gst <- do.call(rbind, lapply(c("U","A1"), function(k) {
  des <- designs[[k]]; cam <- camera(E, idx, des, contrast = "ybpd", inter.gene.cor = NA)
  fr <- fry(E, idx, des, contrast = "ybpd")
  data.frame(model = k, set = "KEGG TCR", n_genes = cam$NGenes, direction = cam$Direction,
             camera_P = cam$PValue, fry_P = fr$PValue) }))
print(gst, row.names = FALSE, digits = 3)
put("M1.camera_TCR_U_P", fmt_p(gst$camera_P[gst$model == "U"])); put("M1.camera_TCR_A1_P", fmt_p(gst$camera_P[gst$model == "A1"]))
put("M1.camera_TCR_A1_text", sprintf("%s (camera P = %s; fry P = %s)",
    tolower(gst$direction[gst$model=="A1"]), fmt_p(gst$camera_P[gst$model=="A1"]), fmt_p(gst$fry_P[gst$model=="A1"])))

# ------------------------------------------------------------------ 1c. candidates and enrichment under A1
cons9 <- G9                                    # consensus (>= 2 resources) genes of Table S3
candA1 <- intersect(C$A1$down, cons9)
cand_txt <- if (setequal(candA1, cons9)) "unchanged (all nine)" else
  sprintf("%d of 9 (%s)", length(candA1), if (length(candA1)) paste(candA1, collapse = ", ") else "none")
cat("\n== 1c. Candidates under A1 (A1 down-genes ∩ consensus target table):", cand_txt, "\n")
cat("   note: the Table S3 prediction table covers only the 65 published genes; A1 down-genes outside the 65 (",
    length(setdiff(C$A1$down, down65)), ") are rescored against the full prediction tables in Phase 3.\n")
put("M1.cand_A1", cand_txt)
rank_t <- gene_level(TT$A1); stat <- setNames(rank_t$t, rank_t$sym)
eg <- bitr(names(stat), "SYMBOL", "ENTREZID", OrgDb = org.Hs.eg.db); eg <- eg[!duplicated(eg$SYMBOL), ]
if (length(C$A1$down) >= 10) {
  enr <- enrichGO(bitr(C$A1$down, "SYMBOL", "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID, OrgDb = org.Hs.eg.db,
                  ont = "BP", universe = eg$ENTREZID, pvalueCutoff = 1)
  enr_tab <- as.data.frame(enr)[1:10, c("Description","Count","p.adjust")]
  cat("ORA on A1 down-list (GO BP), top 10:\n"); print(enr_tab, row.names = FALSE)
  put("M1.enrich_A1", sprintf("over-representation on %d A1 down-genes: top GO term '%s' (FDR %s)",
      length(C$A1$down), enr_tab$Description[1], fmt_p(enr_tab$p.adjust[1])))
}
kegg_sets <- split(kg$gene_symbol, kg$gs_name)
gobp <- msigdbr(species = "Homo sapiens", collection = "C5", subcollection = "GO:BP")
go_sets <- split(gobp$gene_symbol, gobp$gs_name)
fg <- function(sets, st) { set.seed(20261011); r <- fgsea(sets, st, minSize = 15, maxSize = 500, eps = 0); r[order(r$pval), ] }
fgK <- fg(kegg_sets, stat); fgG <- fg(go_sets, stat)
fgK_U <- fg(kegg_sets, setNames(gene_level(TT$U)$t, gene_level(TT$U)$sym))
pick <- function(r, nm) r[r$pathway == nm, c("pathway","NES","pval","padj","size")]
tcr_gsea <- rbind(cbind(model = "U", pick(fgK_U, "KEGG_T_CELL_RECEPTOR_SIGNALING_PATHWAY")),
                  cbind(model = "A1", pick(fgK, "KEGG_T_CELL_RECEPTOR_SIGNALING_PATHWAY")),
                  cbind(model = "A1", pick(fgG, "GOBP_T_CELL_RECEPTOR_SIGNALING_PATHWAY")))
cat("\nPreranked GSEA (fgsea, t statistic), T-cell receptor signalling:\n"); print(as.data.frame(tcr_gsea), digits = 3)
cat("Top 10 KEGG under A1 by P:\n"); print(as.data.frame(fgK[1:10, c("pathway","NES","padj")]), digits = 3)
k_a1 <- tcr_gsea[tcr_gsea$model == "A1" & grepl("^KEGG", tcr_gsea$pathway), ]
put("M1.gsea_TCR_A1", sprintf("NES %.2f, q = %s", k_a1$NES, fmt_p(k_a1$padj)))
write.csv(as.data.frame(fgK[, c("pathway","NES","pval","padj","size")]), file.path(R2, "tables", "R2_M1_fgsea_KEGG_A1.csv"), row.names = FALSE)

# ------------------------------------------------------------------ 1d. nine genes + module, both cohorts
v <- S$v; mv <- v$meta; Xv <- t(v$vst[G9, ]); yv <- mv$y
zsc <- function(X) scale(X)
mod32 <- rowMeans(zsc(d$genes9[, G9])); mod22 <- rowMeans(zsc(Xv))
cat(sprintf("\n== 1d. Module score (fixed definition): GSE32472 SD %.2f, GSE220135 SD %.2f; re-standardised to SD 1 ==\n",
            sd(mod32), sd(mod22)))
D32 <- data.frame(y = cl$y, ga = cl$ga_weeks, bw100 = cl$birthweight_g/100, male = cl$male, day = cl$day,
                  scale(d$genes9[, G9]), module = as.numeric(scale(mod32)))
D22 <- data.frame(y = yv, ga = mv$ga, bw100 = mv$bw/100, male = as.integer(mv$sex == "M"),
                  scale(Xv), module = as.numeric(scale(mod22)))
fitlog <- function(D, term, adj, cohort) {
  rhs <- c(term, adj); f <- reformulate(rhs, "y"); Dd <- D[complete.cases(D[, c("y", term, if (length(adj)) all.vars(reformulate(adj)))]), ]
  m <- glm(f, binomial, Dd); s <- summary(m)$coefficients; ci <- suppressMessages(confint.default(m))
  fm <- tryCatch(logistf(f, data = Dd), error = function(e) NULL)
  data.frame(cohort = cohort, term = term, adjusted = length(adj) > 0, n = nrow(Dd), events = sum(Dd$y),
             OR = exp(s[term, 1]), lo = exp(ci[term, 1]), hi = exp(ci[term, 2]), P = s[term, 4],
             Firth_OR = if (!is.null(fm)) exp(coef(fm)[term]) else NA,
             Firth_lo = if (!is.null(fm)) exp(fm$ci.lower[term]) else NA,
             Firth_hi = if (!is.null(fm)) exp(fm$ci.upper[term]) else NA,
             Firth_P  = if (!is.null(fm)) fm$prob[term] else NA) }
adj32 <- c("ns(ga, df = 3)", "bw100", "male", "day"); adj22 <- c("ga", "bw100", "male")
GM <- rbind(do.call(rbind, lapply(c(G9, "module"), function(t) rbind(fitlog(D32, t, character(), "GSE32472"), fitlog(D32, t, adj32, "GSE32472")))),
            do.call(rbind, lapply(c(G9, "module"), function(t) rbind(fitlog(D22, t, character(), "GSE220135"), fitlog(D22, t, adj22, "GSE220135")))))
GM <- GM %>% group_by(cohort, adjusted) %>%
  mutate(q_BH_9 = ifelse(term == "module", NA, p.adjust(ifelse(term == "module", NA, P), "BH"))) %>% ungroup() %>% as.data.frame()
cat("\nPer-SD odds ratios (lower expression -> OR < 1 means lower expression predicts BPD):\n")
print(GM %>% mutate(across(c(OR, lo, hi, Firth_OR), ~ round(.x, 2)), across(c(P, Firth_P, q_BH_9), ~ signif(.x, 2))) %>%
        select(cohort, term, adjusted, n, events, OR, lo, hi, P, q_BH_9, Firth_OR, Firth_P), row.names = FALSE)
write.csv(GM, file.path(R2, "tables", "R2_M1_genes_module_adjusted.csv"), row.names = FALSE)
gm <- function(co, ad) GM[GM$cohort == co & GM$term == "module" & GM$adjusted == ad, ]
for (co in c("32472","220135")) for (ad in c(FALSE, TRUE)) {
  r <- gm(paste0("GSE", co), ad); put(sprintf("M1.module_OR_%s_%s", co, ifelse(ad, "adj", "unadj")), fmt_or(r$OR, r$lo, r$hi, r$P)) }
put("M1.n9_sig_adj_32472",  as.character(sum(GM$cohort=="GSE32472"  & GM$adjusted & GM$term != "module" & GM$q_BH_9 < 0.05)))
put("M1.n9_sig_adj_220135", as.character(sum(GM$cohort=="GSE220135" & GM$adjusted & GM$term != "module" & GM$q_BH_9 < 0.05)))
put("M1.n9_nomP_adj_32472",  as.character(sum(GM$cohort=="GSE32472"  & GM$adjusted & GM$term != "module" & GM$P < 0.05)))
put("M1.n9_nomP_adj_220135", as.character(sum(GM$cohort=="GSE220135" & GM$adjusted & GM$term != "module" & GM$P < 0.05)))

# ------------------------------------------------------------------ 1e. GSE220135 gene-set replication
desv_U <- model.matrix(~ factor(y), data.frame(y = yv))
okv <- complete.cases(D22[, c("ga","bw100","male")])
desv_A <- model.matrix(~ factor(y) + ga + bw100 + male, D22[okv, ])
idxv <- function(Ev) list(down65 = which(rownames(Ev) %in% down65), TCR = which(rownames(Ev) %in% tcr), nine = which(rownames(Ev) %in% G9))
rep22 <- do.call(rbind, lapply(list(list("U", v$vst, desv_U), list("A (GA+BW+sex)", v$vst[, okv], desv_A)), function(z) {
  ix <- idxv(z[[2]]); cam <- camera(z[[2]], ix, z[[3]], contrast = 2, inter.gene.cor = NA); fr <- fry(z[[2]], ix, z[[3]], contrast = 2)
  data.frame(model = z[[1]], set = rownames(cam), n_genes = cam$NGenes, direction = cam$Direction,
             camera_P = cam$PValue, fry_P = fr[rownames(cam), "PValue"], n = ncol(z[[2]])) }))
cat("\n== 1e. GSE220135 (VST, limma design), gene-set tests ==\n"); print(rep22, row.names = FALSE, digits = 3)
write.csv(rep22, file.path(R2, "tables", "R2_M1_GSE220135_genesets.csv"), row.names = FALSE)
g <- function(m, s, col) rep22[rep22$model == m & rep22$set == s, col]
put("M1.camera65_220135_U_P", sprintf("%s (%s)", fmt_p(g("U","down65","camera_P")), tolower(g("U","down65","direction"))))
put("M1.camera65_220135_A_P", sprintf("%s (%s)", fmt_p(g("A (GA+BW+sex)","down65","camera_P")), tolower(g("A (GA+BW+sex)","down65","direction"))))
put("M6.camera9_220135_P", sprintf("unadjusted %s, adjusted %s", fmt_p(g("U","nine","camera_P")), fmt_p(g("A (GA+BW+sex)","nine","camera_P"))))

# ------------------------------------------------------------------ 1f. GA strata and matching
hedges <- function(a, b) { n1 <- length(a); n2 <- length(b); sp <- sqrt(((n1-1)*var(a)+(n2-1)*var(b))/(n1+n2-2))
  dd <- (mean(a)-mean(b))/sp; J <- 1 - 3/(4*(n1+n2)-9); g <- J*dd; se <- sqrt((n1+n2)/(n1*n2) + g^2/(2*(n1+n2)))
  c(g = g, lo = g - 1.96*se, hi = g + 1.96*se, n_bpd = n1, n_cont = n2) }
strata <- function(D, co) {
  D <- D[!is.na(D$ga), ]; D$stratum <- factor(ifelse(D$ga <= 27, "GA<=27", "GA>=28"))
  out <- do.call(rbind, lapply(levels(D$stratum), function(s) { x <- D[D$stratum == s, ]
    h <- hedges(x$module[x$y == 1], x$module[x$y == 0])
    data.frame(cohort = co, stratum = s, n_bpd = h[["n_bpd"]], n_cont = h[["n_cont"]], g_bpd_minus_cont = h[["g"]],
               lo = h[["lo"]], hi = h[["hi"]], note = ifelse(h[["n_bpd"]] < 5 | h[["n_cont"]] < 5, "<5 in a group", "")) }))
  m <- lm(module ~ y * stratum + bw100 + male, D); ip <- summary(m)$coefficients
  out$interaction_P <- ip[grep("^y:stratum", rownames(ip)), 4]; out }
ST <- rbind(strata(D32, "GSE32472"), strata(D22, "GSE220135"))
cat("\n== 1f. GA strata (module score, Hedges g BPD minus control) ==\n"); print(ST, row.names = FALSE, digits = 3)
for (co in c("32472","220135")) { s <- ST[ST$cohort == paste0("GSE", co), ]
  put(sprintf("M1.strata_%s", co), paste(sprintf("%s: g = %.2f (%.2f to %.2f; %d BPD/%d control)%s", s$stratum, s$g_bpd_minus_cont,
      s$lo, s$hi, s$n_bpd, s$n_cont, ifelse(nzchar(s$note), " [<5 in a group]", "")), collapse = "; "))
  put(sprintf("M1.int_P_%s", co), fmt_p(s$interaction_P[1])) }

D32$ga_week <- D32$ga
m1 <- matchit(y ~ ga, data = D32, method = "nearest", exact = ~ ga_week, ratio = 1)
dropped <- 1 - sum(m1$weights[D32$y == 1] > 0) / sum(D32$y == 1)
cat(sprintf("\nExact 1:1 GA-week matching keeps %d of %d BPD cases (%.0f%% dropped)\n",
            sum(m1$weights[D32$y == 1] > 0), sum(D32$y == 1), 100 * dropped))
if (dropped > 0.30) { m1 <- matchit(y ~ ga, data = D32, method = "full", exact = ~ ga_week); cat("-> fell back to full matching within GA week\n") }
md <- match.data(m1)
mm <- lm(module ~ y, md, weights = weights)
# cluster-robust SE by matched subclass (MatchIt guidance for full matching)
vc <- sandwich::vcovCL(mm, cluster = ~ subclass); sm <- lmtest::coeftest(mm, vcov. = vc)
ci <- lmtest::coefci(mm, vcov. = vc)["y", ]
cat(sprintf("GA range of retained BPD cases: %s weeks; BPD cases excluded (no control in their GA week): %d (GA %s)\n",
    paste(range(md$ga[md$y == 1]), collapse = "-"), sum(D32$y == 1) - sum(md$y), paste(sort(unique(D32$ga[D32$y == 1 & !(rownames(D32) %in% rownames(md))])), collapse = ", ")))
cat(sprintf("Matched sample: %d infants (%d BPD, %d control); module difference BPD - control = %.2f SD (95%% CI %.2f to %.2f; P = %s)\n",
            nrow(md), sum(md$y), sum(1 - md$y), sm["y", 1], ci[1], ci[2], fmt_p(sm["y", 4])))
put("M1.matched_n", sprintf("%d infants (%d BPD, %d control; %s matching on GA week; BPD infants born at GA weeks without any control excluded)", nrow(md), sum(md$y), sum(1-md$y),
                            ifelse(dropped > 0.30, "full", "exact 1:1")))
put("M1.matched_diff", sprintf("%.2f SD (95%% CI %.2f to %.2f; P = %s)", sm["y",1], ci[1], ci[2], fmt_p(sm["y",4])))

saveRDS(list(TT = TT, TTv = TTv, C = C, summ = summ, nine = nine, gst = gst, GM = GM, rep22 = rep22, ST = ST,
             D32 = D32, D22 = D22, fgK = fgK, fgG = fgG, tcr = tcr, matched = md, ref_probe = ref_probe),
        file.path(R2, "data", "phase1_results.rds"))
write(toJSON(PHL, auto_unbox = TRUE, pretty = TRUE), PH)
cat("\nPlaceholders now:", length(PHL), "keys\n"); sink()
