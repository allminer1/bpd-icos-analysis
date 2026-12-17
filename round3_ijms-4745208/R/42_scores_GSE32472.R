# =====================================================================
# Round 3 (ijms-4745208) / Reviewer 2, comments 2-3: GSE32472 (Ficoll-enriched fraction, arrays), analysed separately
#   a) agreement between RNA-based T-cell scores (MCP-counter, xCell, LM22 lineages, pan-T marker score): Spearman, BCa 95% CI
#   b) OR per SD of each score for BPD, unadjusted and adjusted (A1: GA spline + BW + sex + day); ordinary and Firth logistic
#   c) nine genes and module: adjusted difference BPD vs no BPD (SD units) with 95% CI, without and with the pan-T score
# Input: data/R3_GSE32472_table.csv (R/40). Run in R >= 4.5 with logistf, boot.
# =====================================================================
set.seed(20261217)
REV <- Sys.getenv("BPD_REV", "."); R3 <- file.path(REV, "round3_ijms-4745208")
suppressPackageStartupMessages({library(splines); library(logistf); library(boot)})
sink(file.path(R3, "logs", "42_scores_GSE32472.log"), split = TRUE)
cat("Run:", format(Sys.time()), "\n")
D <- read.csv(file.path(R3, "data", "R3_GSE32472_table.csv"), check.names = FALSE)
G9 <- c("HOOK1","KLF12","PRKCH","RASGRP1","GCNT4","TOX","CD28","ICOS","CD96")
lg <- function(p) qlogis(pmin(pmax(p, 0.001), 0.999)); z <- function(x) as.numeric(scale(x))
D$severe <- as.integer(D$grade == 3)
D$l_lm22_T <- lg(D$lm22_T); D$l_lm22_CD4 <- lg(D$lm22_CD4); D$l_lm22_CD8 <- lg(D$lm22_CD8)
cat(sprintf("n = %d; any BPD %d; severe BPD %d\n", nrow(D), sum(D$y), sum(D$severe)))

# ---- a) agreement
prs <- list(c("mcp_T","panT"), c("mcp_T","l_lm22_T"), c("panT","l_lm22_T"), c("mcp_T","module"), c("mcp_CD8","l_lm22_CD8"), c("xcell_CD8","l_lm22_CD8"),
            c("mcp_CD8","xcell_CD8"), c("xcell_CD4","l_lm22_CD4"), c("xcell_CD4","xcell_CD8"), c("mcp_neut","neut_score"))
AG <- do.call(rbind, lapply(prs, function(p) { x <- D[[p[1]]]; y <- D[[p[2]]]
  b <- boot(cbind(x, y), function(d, i) cor(d[i, 1], d[i, 2], method = "spearman"), R = 5000); ci <- boot.ci(b, type = "bca")$bca[4:5]
  data.frame(score_1 = p[1], score_2 = p[2], n = nrow(D), spearman_rho = b$t0, ci_lo = ci[1], ci_hi = ci[2]) }))
cat("\n== a) agreement between RNA-based scores ==\n"); print(AG, row.names = FALSE, digits = 2)
write.csv(AG, file.path(R3, "tables", "R3_S1_GSE32472_score_agreement.csv"), row.names = FALSE)

# ---- b) OR per SD
fitone <- function(out, term, adj) { f <- reformulate(c(sprintf("z(%s)", term), adj), out)
  m <- glm(f, binomial, D); s <- summary(m)$coefficients; ci <- suppressMessages(confint.default(m)); fm <- logistf(f, data = D); k <- 2
  data.frame(outcome = out, score = term, model = ifelse(length(adj), "GA spline + BW + sex + day", "unadjusted"), n = nrow(D), events = sum(D[[out]]),
             OR = exp(s[k, 1]), lo = exp(ci[k, 1]), hi = exp(ci[k, 2]), P = s[k, 4],
             Firth_OR = exp(coef(fm)[k]), Firth_lo = exp(fm$ci.lower[k]), Firth_hi = exp(fm$ci.upper[k]), Firth_P = fm$prob[k]) }
a1 <- c("ns(ga, df = 3)", "bw100", "male", "day")
sc <- c("mcp_T","mcp_CD8","xcell_CD4","xcell_CD4naive","xcell_CD8","xcell_CD8naive","panT","l_lm22_T","l_lm22_CD4","l_lm22_CD8","module","mcp_neut")
OR <- do.call(rbind, lapply(c("y","severe"), function(o) do.call(rbind, lapply(sc, function(s) rbind(fitone(o, s, character(0)), fitone(o, s, a1))))))
cat("\n== b) OR per SD ==\n"); print(transform(OR, OR = round(OR, 2), lo = round(lo, 2), hi = round(hi, 2), P = signif(P, 2), Firth_OR = round(Firth_OR, 2),
                                             Firth_lo = round(Firth_lo, 2), Firth_hi = round(Firth_hi, 2), Firth_P = signif(Firth_P, 2)), row.names = FALSE)
write.csv(OR, file.path(R3, "tables", "R3_S2_GSE32472_score_OR.csv"), row.names = FALSE)

# ---- c) nine genes: adjusted difference with CI, without and with pan-T score
PG <- do.call(rbind, lapply(c(G9, "module"), function(g) do.call(rbind, lapply(list(c("GA spline + BW + sex + day", ""), c("+ pan-T marker score", " + panT"),
                                                                                    c("+ pan-T, monocyte and neutrophil scores", " + panT + mono_score + neut_score")), function(v) {
  D$gz <- z(D[[g]]); m <- lm(as.formula(paste0("gz ~ y + ns(ga, df = 3) + bw100 + male + day", v[2])), D); ci <- confint(m)["y", ]
  data.frame(gene = g, model = v[1], n = nrow(D), diff_SD = coef(m)["y"], ci_lo = ci[1], ci_hi = ci[2], P = summary(m)$coefficients["y", 4]) }))))
PG$q_BH_9 <- NA; for (m in unique(PG$model)) { k <- PG$model == m & PG$gene != "module"; PG$q_BH_9[k] <- p.adjust(PG$P[k], "BH") }
cat("\n== c) nine genes, adjusted difference (SD) ==\n"); print(transform(PG, diff_SD = round(diff_SD, 2), ci_lo = round(ci_lo, 2), ci_hi = round(ci_hi, 2), P = signif(P, 2), q_BH_9 = signif(q_BH_9, 2)), row.names = FALSE)
write.csv(PG, file.path(R3, "tables", "R3_S3_GSE32472_bulk_expression_adjusted.csv"), row.names = FALSE)
sink()
