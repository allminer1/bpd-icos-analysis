# =====================================================================
# Round 2 / Phase 2 -- Reviewer 3, M2: cell composition and circularity
#   2a composition covariates: (1) LM22 lineages, (2) LM22 minus tested genes,
#      (3) marker scores (candidates excluded), (4) GSE220135 methylation %
#   2b does the signal survive composition? limma A2 variants, module and nine
#      genes with composition, expression per T cell
# Pre-specifications in logs/decisions_R2.md (2026-10-13), written before running.
# =====================================================================
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))   # placeholders contain – Δ ρ ≥; a C locale would escape them
set.seed(20261011)
BAL <- Sys.getenv("BPD_PROJECT_ROOT", "."); REV <- Sys.getenv("BPD_REV", "."); R2 <- file.path(REV, "round2")
suppressPackageStartupMessages({library(limma); library(splines); library(logistf); library(ADAPTS); library(jsonlite); library(dplyr)})
PROJECT_ROOT <- REV; source(file.path(REV, "R", "01_cibersort_core.R"))
sink(file.path(R2, "logs", "22_M2_composition.log"), split = TRUE)
cat("Phase 2 run:", format(Sys.time()), "\n")
S <- readRDS(file.path(R2, "data", "r2_objects.rds")); P1 <- readRDS(file.path(R2, "data", "phase1_results.rds"))
d <- S$d; cl <- S$clin95; down65 <- S$down65; G9 <- d$GENES9; E <- d$expr
PH <- file.path(R2, "tables", "placeholders_R2.json"); PHL <- fromJSON(PH); put <- function(k, v) PHL[[k]] <<- v
fmt_p  <- function(p) ifelse(p < 0.001, formatC(p, format = "e", digits = 1), sprintf("%.3f", p))
fmt_or <- function(or, lo, hi, p) sprintf("%.2f (95%% CI %.2f–%.2f; P = %s)", or, lo, hi, fmt_p(p))
lg <- function(p) qlogis(pmin(pmax(p, 0.001), 0.999))

# ------------------------------------------------------------------ 2a.1 LM22 lineages
lineage <- function(fr) { g <- function(p) rowSums(fr[, grep(p, colnames(fr)), drop = FALSE])
  data.frame(T = g("^T\\.cells"), B = g("^B\\.cells|^Plasma"), NK = g("^NK"), MonoMac = g("^Monocytes|^Macrophages"),
             DC = g("^Dendritic"), Gran = g("^Neutrophils|^Eosinophils"), Mast = g("^Mast")) }
lin1 <- lineage(d$frac); stopifnot(all(abs(rowSums(lin1) - 1) < 1e-6))
cat("\n2a.1 LM22 lineage means (BPD- / BPD+):\n"); print(round(rbind(`BPD-` = colMeans(lin1[cl$y == 0, ]), `BPD+` = colMeans(lin1[cl$y == 1, ])), 3))

# ------------------------------------------------------------------ 2a.2 LM22 minus tested genes
data("LM22", package = "ADAPTS"); sig <- as.matrix(LM22); if (max(sig) < 50) sig <- 2^sig
mix <- 2^E
cat(sprintf("\n2a.2 LM22: %d genes; of the 9 candidates %d in LM22 (%s); of the 65 down-genes %d in LM22 (%s)\n",
            nrow(sig), sum(G9 %in% rownames(sig)), paste(intersect(G9, rownames(sig)), collapse = ", "),
            sum(down65 %in% rownames(sig)), paste(intersect(down65, rownames(sig)), collapse = ", ")))
run_cs <- function(drop, tag) { s <- sig[!rownames(sig) %in% drop, ]
  set.seed(20261011); r <- CIBERSORT(s, mix, perm = 1000, QN = FALSE, verbose = FALSE)
  cat(sprintf("   %-14s %d signature genes; samples with P < 0.05: %d/95; median R %.3f\n", tag, nrow(s),
              sum(r$`P-value` < 0.05), median(r$Correlation)))
  as.matrix(r[d$gsm, colnames(sig)]) }
fr_m9  <- run_cs(G9, "minus 9")
fr_m65 <- run_cs(unique(c(down65, G9)), "minus 65")
lin9 <- lineage(fr_m9); lin65 <- lineage(fr_m65)
rho <- sapply(names(lin1), function(k) c(minus9 = cor(lin1[[k]], lin9[[k]], method = "spearman"),
                                          minus65 = cor(lin1[[k]], lin65[[k]], method = "spearman")))
cat("Spearman rho, original vs re-estimated lineage fractions:\n"); print(round(rho, 3))
put("M2.lm22_minus65_rho_T", sprintf("%.3f", rho["minus65", "T"]))
put("M2.lm22_minus65_rho_text", sprintf("T %.2f, Mono/Mac %.2f, B %.2f, NK %.2f", rho["minus65","T"], rho["minus65","MonoMac"], rho["minus65","B"], rho["minus65","NK"]))
write.csv(cbind(gsm = d$gsm, round(fr_m65, 6)), file.path(R2, "tables", "R2_M2_LM22_minus65_fractions.csv"), row.names = FALSE)

# ------------------------------------------------------------------ 2a.3 marker scores
MK <- list(panT = c("CD3E","CD3D","CD3G","CD2","CD5","CD6","CD247","LCK"), B = c("MS4A1","CD79A","CD79B","CD19"),
           NK = c("KLRD1","NKG7","GNLY","PRF1"), mono = c("CD14","FCN1","LYZ","CSF1R"), neut = c("FCGR3B","CSF3R","CXCR2","FPR1"))
stopifnot(!any(unlist(MK) %in% c(G9, "S100A8", "S100A9")))
cat("\n2a.3 marker genes found on the array:\n"); for (k in names(MK)) cat(sprintf("   %-5s %d/%d %s\n", k, sum(MK[[k]] %in% rownames(E)), length(MK[[k]]), paste(setdiff(MK[[k]], rownames(E)), collapse = " ")))
score <- function(Em, genes) rowMeans(scale(t(Em[intersect(genes, rownames(Em)), , drop = FALSE])))
mk32 <- sapply(MK, function(g) score(E, g))
cat("Marker score vs LM22 lineage (Spearman): panT~T", round(cor(mk32[, "panT"], lin1$T, method = "s"), 2),
    "| mono~MonoMac", round(cor(mk32[, "mono"], lin1$MonoMac, method = "s"), 2), "| neut~Gran", round(cor(mk32[, "neut"], lin1$Gran, method = "s"), 2), "\n")
mk_in65 <- intersect(unlist(MK), down65); cat("Marker genes that are among the 65 (refitted leave-one-out):", paste(mk_in65, collapse = ", "), "\n")

# ------------------------------------------------------------------ 2b. limma A2 variants (95 samples)
cv <- data.frame(y = factor(ifelse(cl$y == 1, "bpd", "cont"), levels = c("cont","bpd")), ga = cl$ga_weeks,
                 bw100 = cl$birthweight_g/100, male = cl$male, day = cl$day,
                 lT = lg(lin1$T), lMM = lg(lin1$MonoMac), lT65 = lg(lin65$T), lMM65 = lg(lin65$MonoMac),
                 panT = mk32[, "panT"], mono = mk32[, "mono"], neut = mk32[, "neut"])
des <- list(A1 = model.matrix(~ y + ns(ga, df = 3) + bw100 + male + day, cv),
            A2 = model.matrix(~ y + ns(ga, df = 3) + bw100 + male + day + lT + lMM, cv),
            `A2-minus65` = model.matrix(~ y + ns(ga, df = 3) + bw100 + male + day + lT65 + lMM65, cv),
            `A2-markers` = model.matrix(~ y + ns(ga, df = 3) + bw100 + male + day + panT + mono + neut, cv),
            `U+composition` = model.matrix(~ y + lT + lMM, cv))
M95 <- normalizeBetweenArrays(d$probes, method = "quantile"); sym <- d$probe_sym[rownames(M95)]
fitk <- function(X) { tt <- topTable(eBayes(lmFit(M95, X)), coef = "ybpd", number = Inf, sort.by = "none"); tt$sym <- sym[rownames(tt)]; tt[!is.na(tt$sym), ] }
TT2 <- lapply(des, fitk)
ref <- P1$ref_probe
# leave-one-out refit for any of the 65 genes that is a marker gene (A2-markers only)
if (length(mk_in65)) for (g in mk_in65) {
  k <- names(MK)[sapply(MK, function(x) g %in% x)]; cvl <- cv
  for (kk in intersect(k, c("panT","mono","neut"))) cvl[[kk]] <- score(E, setdiff(MK[[kk]], g))
  Xl <- model.matrix(~ y + ns(ga, df = 3) + bw100 + male + day + panT + mono + neut, cvl)
  f <- eBayes(lmFit(M95[ref[g], , drop = FALSE], Xl)); TT2$`A2-markers`[ref[g], c("logFC","P.Value")] <- c(f$coefficients[1, "ybpd"], f$p.value[1, "ybpd"])
  cat(sprintf("   LOO refit %s: log2FC %.3f, P %.3g (genome-wide q kept from full model)\n", g, f$coefficients[1, "ybpd"], f$p.value[1, "ybpd"])) }
s2 <- do.call(rbind, lapply(names(TT2), function(k) { tt <- TT2[[k]]; s <- tt$adj.P.Val < 0.05 & abs(tt$logFC) >= 0.5
  dn <- unique(tt$sym[s & tt$logFC < 0])
  data.frame(model = k, n_down = length(dn), n_up = length(unique(tt$sym[s & tt$logFC > 0])),
             overlap65 = sum(down65 %in% dn), overlap65_qonly = sum(down65 %in% unique(tt$sym[tt$adj.P.Val < 0.05 & tt$logFC < 0])),
             median_attenuation_pct = 100 * median(1 - abs(tt[ref, "logFC"]) / abs(P1$TT$U[ref, "logFC"])),
             n_genes_q05_any = length(unique(tt$sym[tt$adj.P.Val < 0.05]))) }))
cat("\n2b. limma with composition (95 samples):\n"); print(s2, row.names = FALSE, digits = 3)
write.csv(s2, file.path(R2, "tables", "R2_M2_DE_composition_summary.csv"), row.names = FALSE)
put("M2.n_overlap_A2", as.character(s2$overlap65[s2$model == "A2"]))
put("M2.n_overlap_A2_minus65", as.character(s2$overlap65[s2$model == "A2-minus65"]))
put("M2.n_overlap_A2_markers", as.character(s2$overlap65[s2$model == "A2-markers"]))
put("M2.n_overlap_Ucomp", as.character(s2$overlap65[s2$model == "U+composition"]))
nine2 <- do.call(rbind, lapply(names(TT2), function(k) { tt <- TT2[[k]][ref[G9], ]
  data.frame(model = k, gene = G9, log2FC = tt$logFC, P = tt$P.Value, q_genomewide = tt$adj.P.Val) }))
write.csv(nine2, file.path(R2, "tables", "R2_M2_nine_genes_DE_composition.csv"), row.names = FALSE)
cat("\nNine genes, log2FC by model:\n"); print(reshape(nine2[, c("model","gene","log2FC")], idvar = "gene", timevar = "model", direction = "wide"), row.names = FALSE, digits = 2)

# ------------------------------------------------------------------ module and nine genes, logistic with composition
D32 <- P1$D32; D22 <- P1$D22
D32$lT <- cv$lT; D32$lMM <- cv$lMM; D32$panT <- cv$panT; D32$mono <- cv$mono; D32$neut <- cv$neut
mv <- S$v$meta
D22$lT <- lg((mv$cd4t_pct + mv$cd8t_pct)/100); D22$lGran <- lg(mv$gran_pct/100)
mkv <- sapply(MK, function(g) score(S$v$vst, g)); D22$panT_rna <- mkv[, "panT"]
fitlog <- function(D, term, adj, cohort, label) {
  f <- reformulate(c(term, adj), "y"); vars <- unique(c("y", term, all.vars(reformulate(adj))))
  Dd <- D[complete.cases(D[, vars]), ]; m <- glm(f, binomial, Dd); s <- summary(m)$coefficients; ci <- suppressMessages(confint.default(m))
  fm <- tryCatch(logistf(f, data = Dd), error = function(e) NULL)
  data.frame(cohort = cohort, model = label, term = term, n = nrow(Dd), events = sum(Dd$y),
             OR = exp(s[term, 1]), lo = exp(ci[term, 1]), hi = exp(ci[term, 2]), P = s[term, 4],
             Firth_OR = if (!is.null(fm)) exp(coef(fm)[term]) else NA, Firth_P = if (!is.null(fm)) fm$prob[term] else NA) }
a32 <- c("ns(ga, df = 3)", "bw100", "male", "day"); a22 <- c("ga", "bw100", "male")
specs <- list(
  list(D32, a32, "GSE32472", "GA (spline) + BW + sex + day"),
  list(D32, c(a32, "lT", "lMM"), "GSE32472", "+ LM22 T and Mono/Mac (logit)"),
  list(D32, c(a32, "panT", "mono", "neut"), "GSE32472", "+ marker scores (T, monocyte, neutrophil)"),
  list(D22, a22, "GSE220135", "GA + BW + sex"),
  list(D22[complete.cases(D22[, c("lT","lGran")]), ], a22, "GSE220135", "GA + BW + sex (n with methylation data)"),
  list(D22, c(a22, "lT", "lGran"), "GSE220135", "+ methylation T and granulocyte % (logit)"),
  list(D22, c(a22, "panT_rna"), "GSE220135", "+ RNA pan-T marker score"))
CM <- do.call(rbind, lapply(specs, function(z) do.call(rbind, lapply(c(G9, "module"), function(t) fitlog(z[[1]], t, z[[2]], z[[3]], z[[4]])))))
CM <- CM %>% group_by(cohort, model) %>% mutate(q_BH_9 = { q <- rep(NA_real_, n()); k <- term != "module"; q[k] <- p.adjust(P[k], "BH"); q }) %>% ungroup() %>% as.data.frame()
cat("\nModule score OR per SD with composition:\n")
print(CM %>% filter(term == "module") %>% mutate(across(c(OR, lo, hi, Firth_OR), ~ round(.x, 2)), across(c(P, Firth_P), ~ signif(.x, 2))) %>%
        select(cohort, model, n, events, OR, lo, hi, P, Firth_OR, Firth_P), row.names = FALSE)
cat("\nNine genes with composition (OR per SD, BH q across 9):\n")
print(CM %>% filter(term != "module", grepl("^\\+", model)) %>% mutate(OR = round(OR, 2), P = signif(P, 2), q_BH_9 = signif(q_BH_9, 2)) %>%
        select(cohort, model, term, OR, P, q_BH_9), row.names = FALSE)
write.csv(CM, file.path(R2, "tables", "R2_M2_genes_module_composition.csv"), row.names = FALSE)
r1 <- CM[CM$term == "module" & CM$model == "+ LM22 T and Mono/Mac (logit)", ]; r2 <- CM[CM$term == "module" & CM$model == "+ methylation T and granulocyte % (logit)", ]
r3 <- CM[CM$term == "module" & CM$model == "+ marker scores (T, monocyte, neutrophil)", ]; r4 <- CM[CM$term == "module" & CM$model == "GA + BW + sex (n with methylation data)", ]
put("M2.module_OR_32472_A2", fmt_or(r1$OR, r1$lo, r1$hi, r1$P)); put("M2.module_OR_32472_markers", fmt_or(r3$OR, r3$lo, r3$hi, r3$P))
put("M2.module_OR_220135_meth", fmt_or(r2$OR, r2$lo, r2$hi, r2$P)); put("M2.module_OR_220135_GAonly_n61", fmt_or(r4$OR, r4$lo, r4$hi, r4$P))
put("M2.n9_sig_220135_meth", as.character(sum(CM$model == "+ methylation T and granulocyte % (logit)" & CM$term != "module" & CM$q_BH_9 < 0.05)))
fr <- CM %>% filter(term == "module", grepl("^\\+", model)) %>% select(cohort, model, OR, lo, hi, P)
saveRDS(fr, file.path(R2, "data", "phase2_module_forest_rows.rds"))

# ------------------------------------------------------------------ expression per T cell
perT <- function(D, Xg, tvar, adj, cohort, label) do.call(rbind, lapply(G9, function(g) {
  r <- resid(lm(Xg[, g] ~ D[[tvar]], na.action = na.exclude)); Dd <- data.frame(D, r = as.numeric(scale(r)))
  m <- lm(reformulate(c("y", adj), "r"), Dd); s <- summary(m)$coefficients
  data.frame(cohort = cohort, normaliser = label, gene = g, diff_SD = s["y", 1], P = s["y", 4]) })) %>%
  mutate(q_BH_9 = p.adjust(P, "BH"))
PT <- rbind(perT(D32, d$genes9[, G9], "panT", a32, "GSE32472", "RNA pan-T score"),
            perT(D22, t(S$v$vst[G9, ]), "panT_rna", a22, "GSE220135", "RNA pan-T score"),
            perT(D22, t(S$v$vst[G9, ]), "lT", a22, "GSE220135", "methylation T %"))
cat("\nExpression per T cell (gene residualised on T-cell abundance; BPD effect, SD units, GA-adjusted):\n")
print(PT %>% mutate(across(c(diff_SD), ~ round(.x, 2)), across(c(P, q_BH_9), ~ signif(.x, 2))), row.names = FALSE)
write.csv(PT, file.path(R2, "tables", "R2_M2_expression_per_Tcell.csv"), row.names = FALSE)
pts <- PT %>% group_by(cohort, normaliser) %>% summarise(n = sum(q_BH_9 < 0.05), lower = sum(diff_SD < 0 & q_BH_9 < 0.05), .groups = "drop")
put("M2.perT_summary", paste(sprintf("%s (%s): %d of 9 differ at q < 0.05", pts$cohort, pts$normaliser, pts$n), collapse = "; "))

# ------------------------------------------------------------------ framing rule (Phase 10), provisional
GM1 <- P1$GM
ci_inc1 <- function(r) r$lo <= 1 & r$hi >= 1
a_32 <- GM1[GM1$cohort == "GSE32472" & GM1$term == "module" & GM1$adjusted, ]; a_22 <- GM1[GM1$cohort == "GSE220135" & GM1$term == "module" & GM1$adjusted, ]
condA <- (s2$overlap65[s2$model == "A2"] <= 6) && (ci_inc1(a_32) || ci_inc1(a_22)) && ci_inc1(r2)
condC <- !ci_inc1(r1) && !ci_inc1(r2)
verdict <- if (condA) "A (largely explained)" else if (condC) "C (persists)" else "B (explained by composition, not by GA)"
cat(sprintf("\nFraming rule (pre-specified): overlap A2 = %d (<= 6? %s); module CI incl. 1 after GA adj: GSE32472 %s, GSE220135 %s; after composition: GSE220135 %s, GSE32472 %s\n -> provisional variant: %s\n",
            s2$overlap65[s2$model == "A2"], s2$overlap65[s2$model == "A2"] <= 6, ci_inc1(a_32), ci_inc1(a_22), ci_inc1(r2), ci_inc1(r1), verdict))
put("M2.framing_provisional", verdict)

saveRDS(list(lin1 = lin1, lin9 = lin9, lin65 = lin65, rho = rho, mk32 = mk32, TT2 = TT2, s2 = s2, nine2 = nine2, CM = CM, PT = PT, D22 = D22, D32 = D32),
        file.path(R2, "data", "phase2_results.rds"))
write(toJSON(PHL, auto_unbox = TRUE, pretty = TRUE), PH); cat("\nPlaceholders now:", length(PHL), "keys\n"); sink()
