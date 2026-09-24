if (!exists("PROJECT_ROOT")) PROJECT_ROOT <- Sys.getenv("BPD_PROJECT_ROOT", ".")
# =====================================================================
# Reviewer analyses on the 9-gene model (GSE32472 timeline B, n = 95)
#   R1.1  multivariable model adding sex and birth weight
#   R1.2 / R3.3  LASSO stability under collinearity
#   R3.5  individual-gene AUCs and paired comparison with ICOS
# Reuses the Stage-6 engine: all data-driven steps inside training folds.
# =====================================================================
REV <- file.path(PROJECT_ROOT, "revision")
source(file.path(PROJECT_ROOT, "R", "04_ml_core.R"))
suppressPackageStartupMessages({library(dplyr); library(glmnet); library(pROC); library(car)})
d <- readRDS(file.path(REV,"revision_data.rds"))
y <- d$y; X <- d$genes9; G <- d$GENES9
cl <- d$clin; cl$bw100 <- cl$birthweight_g/100
OUT <- list()

or_row <- function(m, term, label, scale = 1) {
  s <- summary(m)$coefficients; ci <- suppressMessages(confint.default(m))
  data.frame(Term=label, OR=exp(s[term,1]*scale), lo=exp(ci[term,1]*scale),
             hi=exp(ci[term,2]*scale), P=s[term,4])
}

# ---------------------------------------------------------------- R1.1
cat("==================== R1.1 multivariable models ====================\n")
dd <- data.frame(y=y, icos=X[,"ICOS"], icos_sd=as.numeric(scale(X[,"ICOS"])),
                 ga=cl$ga_weeks, bw100=cl$bw100, male=cl$male)
cat(sprintf("GA-BW Spearman rho = %.2f\n", cor(dd$ga, dd$bw100, method="spearman")))
m_ga    <- glm(y ~ ga, binomial, dd)
m_ga_ic <- glm(y ~ ga + icos, binomial, dd)
m_clin  <- glm(y ~ ga + bw100 + male, binomial, dd)
m_full  <- glm(y ~ ga + bw100 + male + icos, binomial, dd)
cat("\nVIF, full model:\n"); print(round(vif(m_full),2))

tabR1 <- rbind(
  cbind(Model="A: GA + ICOS (as in manuscript)",
        rbind(or_row(m_ga_ic,"ga","Gestational age, per week"),
              or_row(m_ga_ic,"icos","ICOS, per 1 log2 unit"))),
  cbind(Model="B: GA + birth weight + sex",
        rbind(or_row(m_clin,"ga","Gestational age, per week"),
              or_row(m_clin,"bw100","Birth weight, per 100 g"),
              or_row(m_clin,"male","Male sex"))),
  cbind(Model="C: GA + birth weight + sex + ICOS",
        rbind(or_row(m_full,"ga","Gestational age, per week"),
              or_row(m_full,"bw100","Birth weight, per 100 g"),
              or_row(m_full,"male","Male sex"),
              or_row(m_full,"icos","ICOS, per 1 log2 unit"),
              or_row(glm(y~ga+bw100+male+icos_sd,binomial,dd),"icos_sd","ICOS, per 1 SD"))))
print(tabR1 %>% mutate(across(c(OR,lo,hi),~round(.x,3)), P=signif(P,3)), row.names=FALSE)

lr1 <- anova(m_ga, m_ga_ic, test="LRT"); lr2 <- anova(m_clin, m_full, test="LRT")
lrt <- data.frame(Comparison=c("GA vs GA + ICOS","GA + BW + sex vs GA + BW + sex + ICOS"),
                  Chi2=c(lr1$Deviance[2], lr2$Deviance[2]), df=1,
                  P=c(lr1$`Pr(>Chi)`[2], lr2$`Pr(>Chi)`[2]),
                  AIC_reduced=c(AIC(m_ga),AIC(m_clin)), AIC_full=c(AIC(m_ga_ic),AIC(m_full)))
cat("\nLikelihood ratio tests:\n"); print(lrt, row.names=FALSE, digits=4)

# Firth penalised likelihood as a small-sample sensitivity check
suppressPackageStartupMessages(library(logistf))
ff <- logistf(y ~ ga + bw100 + male + icos, data=dd)
cat(sprintf("\nFirth sensitivity: ICOS OR = %.3f (%.3f-%.3f), p = %.4f\n",
            exp(coef(ff)["icos"]), exp(ff$ci.lower["icos"]), exp(ff$ci.upper["icos"]), ff$prob["icos"]))

# incremental discrimination, cross-validated (unpenalised, identical folds)
Xc  <- as.matrix(dd[,c("ga","bw100","male")]); Xci <- cbind(Xc, icos=dd$icos)
cvc <- nested_cv(Xc,  y, alpha=NA, n_rep=20, n_fold=10, seed=2026)
cvi <- nested_cv(Xci, y, alpha=NA, n_rep=20, n_fold=10, seed=2026)
dA  <- cvi$auc_rep - cvc$auc_rep
rt  <- roc.test(roc(y,cvc$oof_mean,quiet=TRUE,direction="<"), roc(y,cvi$oof_mean,quiet=TRUE,direction="<"),
                method="delong", paired=TRUE)
inc <- data.frame(Model=c("GA + BW + sex","GA + BW + sex + ICOS"),
                  AUC_cv=c(mean(cvc$auc_rep),mean(cvi$auc_rep)),
                  AUC_pooled=c(perf(y,cvc$oof_mean)$AUC, perf(y,cvi$oof_mean)$AUC),
                  lo=c(perf(y,cvc$oof_mean)$AUC_lo, perf(y,cvi$oof_mean)$AUC_lo),
                  hi=c(perf(y,cvc$oof_mean)$AUC_hi, perf(y,cvi$oof_mean)$AUC_hi))
cat("\nCross-validated discrimination (20 x 10-fold):\n"); print(inc, row.names=FALSE, digits=3)
cat(sprintf("dAUC = %+.3f (2.5-97.5%% over repeats %+.3f to %+.3f); DeLong p = %.3f\n",
            mean(dA), quantile(dA,.025), quantile(dA,.975), rt$p.value))

# every candidate gene adjusted for GA + BW + sex
gadj <- do.call(rbind, lapply(G, function(g) {
  z <- as.numeric(scale(X[,g])); m <- glm(y ~ ga + bw100 + male + z, binomial, dd)
  m0 <- glm(y ~ ga + bw100 + male, binomial, dd)
  cbind(Gene=g, or_row(m,"z","per 1 SD")[,-1], LRT_P=anova(m0,m,test="LRT")$`Pr(>Chi)`[2]) })) %>%
  mutate(q_BH=p.adjust(P,"BH")) %>% arrange(P)
cat("\nEach gene adjusted for GA + BW + sex (OR per SD):\n")
print(gadj %>% mutate(across(c(OR,lo,hi),~round(.x,3)), across(c(P,LRT_P,q_BH),~signif(.x,3))), row.names=FALSE)
OUT$R1 <- list(tab=tabR1, lrt=lrt, inc=inc, dA=dA, delong=rt$p.value, gadj=gadj,
               firth=c(OR=exp(coef(ff)["icos"]), lo=exp(ff$ci.lower["icos"]), hi=exp(ff$ci.upper["icos"]), p=ff$prob["icos"]))

# ---------------------------------------------------------------- R3.5
cat("\n==================== R3.5 individual AUCs ====================\n")
rocs <- lapply(G, function(g) roc(y, X[,g], quiet=TRUE, direction=">"))   # lower in BPD+
names(rocs) <- G
auc_t <- do.call(rbind, lapply(G, function(g) { r <- rocs[[g]]; ci <- as.numeric(ci.auc(r))
  data.frame(Gene=g, AUC=as.numeric(auc(r)), lo=ci[1], hi=ci[3],
             in_LM22=g %in% c("CD28","ICOS","CD96")) }))
cmpI <- do.call(rbind, lapply(setdiff(G,"ICOS"), function(g) {
  t <- roc.test(rocs$ICOS, rocs[[g]], method="delong", paired=TRUE)
  data.frame(Gene=g, dAUC_ICOS_minus_gene=as.numeric(auc(rocs$ICOS))-as.numeric(auc(rocs[[g]])),
             P_DeLong=t$p.value) })) %>% mutate(q_BH=p.adjust(P_DeLong,"BH"))
auc_t <- left_join(auc_t, cmpI, by="Gene") %>% arrange(-AUC)
# bootstrap: how often does ICOS rank first?
set.seed(11); B <- 2000
first <- replicate(B, { i <- sample(length(y), replace=TRUE)
  if (length(unique(y[i]))<2) return(NA)
  a <- sapply(G, function(g) as.numeric(auc(roc(y[i], X[i,g], quiet=TRUE, direction=">")))); names(which.max(a)) })
rank1 <- sort(table(first)/sum(!is.na(first)), decreasing=TRUE)
auc_t$P_rank_first <- as.numeric(rank1[auc_t$Gene]); auc_t$P_rank_first[is.na(auc_t$P_rank_first)] <- 0
print(auc_t %>% mutate(across(where(is.numeric),~signif(.x,3))), row.names=FALSE)
OUT$R35 <- auc_t

# ---------------------------------------------------------------- R1.2 / R3.3
cat("\n==================== R1.2 / R3.3 stability ====================\n")
cm <- cor(X, method="spearman")
off <- cm[upper.tri(cm)]
cat(sprintf("pairwise Spearman rho among the 9 genes: median %.2f, range %.2f-%.2f\n",
            median(off), min(off), max(off)))
cat(sprintf("rho(ICOS, CD28) = %.2f ; rho(ICOS, RASGRP1) = %.2f\n", cm["ICOS","CD28"], cm["ICOS","RASGRP1"]))

# (a) 20 x 10-fold CV: non-zero frequency and frequency of being the largest |beta|
cvL <- nested_cv(X, y, alpha=1, n_rep=20, n_fold=10, seed=2026)
top_in_fold <- local({
  fq <- setNames(numeric(length(G)), G); nf <- 0
  for (r in 1:20) { fold <- strat_folds(y,10,2026+r)
    for (k in 1:10) { tr <- which(fold!=k)
      co <- fit_predict(X[tr,],y[tr],X[tr,],alpha=1)$coef; nf <- nf+1
      if (any(abs(co)>1e-8)) fq[names(which.max(abs(co)))] <- fq[names(which.max(abs(co)))]+1 } }
  fq/nf })
# (b) bootstrap selection
bsel <- boot_stability(X, y, alpha=1, B=500, seed=7)
# (c) complementary-pairs stability selection (Shah & Samworth 2013), subsamples of n/2
Z <- scale(X); lam_grid <- glmnet(Z, y, family="binomial", alpha=1, standardize=FALSE)$lambda
cps <- function(Bp=100, seed=5) {
  set.seed(seed); n <- length(y); sel <- array(0, c(2*Bp, length(G), length(lam_grid)))
  first <- character(0); s <- 0
  for (b in 1:Bp) { perm <- sample(n); halves <- list(perm[1:floor(n/2)], perm[(floor(n/2)+1):(2*floor(n/2))])
    for (h in halves) { s <- s+1
      f <- glmnet(Z[h,], y[h], family="binomial", alpha=1, standardize=FALSE, lambda=lam_grid)
      B <- as.matrix(f$beta) != 0; sel[s,,1:ncol(B)] <- B
      ent <- apply(B, 1, function(v) if (any(v)) which(v)[1] else Inf)
      if (is.finite(min(ent))) { w <- which(ent==min(ent))
        first <- c(first, if (length(w)==1) G[w] else G[w][which.max(abs(f$beta[w, min(ent)]))]) } } }
  prob <- apply(sel, c(2,3), mean); dimnames(prob) <- list(G, NULL)
  q_avg <- colSums(prob)                     # average number selected at each lambda
  pick <- function(q) prob[, which.min(abs(q_avg - q))]
  list(pi_max = apply(prob, 1, max), at_q1 = pick(1), at_q2 = pick(2), at_q3 = pick(3),
       first = table(factor(first, levels=G))/length(first), prob=prob, q_avg=q_avg) }
cp <- cps(100)
stab <- data.frame(Gene=G, CV_nonzero=as.numeric(cvL$sel_freq[G]), CV_largest_beta=as.numeric(top_in_fold[G]),
                   Bootstrap_nonzero=as.numeric(bsel[G]), CPSS_first_to_enter=as.numeric(cp$first[G]),
                   CPSS_prob_q1=as.numeric(cp$at_q1[G]), CPSS_prob_q2=as.numeric(cp$at_q2[G]),
                   CPSS_prob_q3=as.numeric(cp$at_q3[G])) %>% arrange(-CV_nonzero, -CPSS_first_to_enter)
print(stab %>% mutate(across(where(is.numeric),~round(.x,3))), row.names=FALSE)

# (d) grouping-aware penalties: elastic net and ridge
en <- lapply(c(LASSO=1, `Elastic net (alpha 0.5)`=0.5, Ridge=0), function(a) {
  cv <- nested_cv(X, y, alpha=a, n_rep=20, n_fold=10, seed=2026)
  set.seed(2026); f <- cv.glmnet(Z, y, family="binomial", alpha=a, foldid=strat_folds(y,10,2026), standardize=FALSE)
  co <- as.numeric(coef(f, s="lambda.min"))[-1]; names(co) <- G
  list(auc=mean(cv$auc_rep), pooled=perf(y,cv$oof_mean), co=co, nz=sum(abs(co)>1e-8)) })
pen <- do.call(rbind, lapply(names(en), function(k) data.frame(Penalty=k, AUC_cv=en[[k]]$auc,
        AUC_pooled=en[[k]]$pooled$AUC, lo=en[[k]]$pooled$AUC_lo, hi=en[[k]]$pooled$AUC_hi,
        n_nonzero=en[[k]]$nz, cal_slope=en[[k]]$pooled$cal_slope)))
coefs <- sapply(en, function(e) e$co)
cat("\nPenalty comparison:\n"); print(pen, row.names=FALSE, digits=3)
cat("\nStandardised coefficients at lambda.min:\n"); print(round(coefs,3))
OUT$R33 <- list(stab=stab, pen=pen, coefs=coefs, cm=cm, cp=cp)

saveRDS(OUT, file.path(REV,"results_R1_R3_models.rds"))
cat("\nDone.\n")
