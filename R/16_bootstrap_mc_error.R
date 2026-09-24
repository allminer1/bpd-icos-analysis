if (!exists("PROJECT_ROOT")) PROJECT_ROOT <- Sys.getenv("BPD_PROJECT_ROOT", ".")
# =====================================================================
# R1 minor 1 -- justification for 5,000 bootstrap replicates (BCa CIs)
# Monte Carlo error of BCa interval endpoints as a function of B.
# Reproduces the LIS index (Section 2.11) and Figure 8 correlations.
# =====================================================================
REV <- file.path(PROJECT_ROOT, "revision")
suppressPackageStartupMessages({library(boot); library(parallel); library(dplyr)})
d <- readRDS(file.path(REV,"revision_data.rds")); E <- d$expr
z <- function(v) (v - mean(v)) / sd(v)
LIS6 <- rowMeans(sapply(d$LIS6, function(g) z(E[g, ])))
S100pair <- (z(E["S100A8",]) + z(E["S100A9",])) / 2
LISp <- rowMeans(cbind(sapply(c("IL6","TNF","IL1B","CXCL8"), function(g) z(E[g,])), S100pair))
cat(sprintf("LIS6 vs LISpaired: Pearson r = %.3f, Spearman rho = %.3f  (manuscript: 0.986 / 0.982)\n",
            cor(LIS6, LISp), cor(LIS6, LISp, method="spearman")))
cat(sprintf("LIS6 median [IQR]: BPD+ %.3f [%.3f; %.3f], BPD- %.3f [%.3f; %.3f], Wilcoxon p = %.4f  (manuscript: 0.163 / -0.225, p = 0.0295)\n",
            median(LIS6[d$y==1]), quantile(LIS6[d$y==1],.25), quantile(LIS6[d$y==1],.75),
            median(LIS6[d$y==0]), quantile(LIS6[d$y==0],.25), quantile(LIS6[d$y==0],.75),
            wilcox.test(LIS6[d$y==1], LIS6[d$y==0], exact=FALSE)$p.value))

sp <- function(dat, i) cor(dat[i,1], dat[i,2], method="spearman")
bca <- function(g, B, seed) { set.seed(seed); b <- boot(cbind(E[g,], LIS6), sp, R=B)
  ci <- boot.ci(b, type="bca")$bca; c(lo=ci[4], hi=ci[5]) }

cat("\nFigure 8 reproduction (B = 5000, seed 1):\n")
f8 <- do.call(rbind, lapply(d$GENES9, function(g) { ci <- bca(g, 5000, 1)
  data.frame(Gene=g, rho=cor(E[g,], LIS6, method="spearman"), lo=ci[1], hi=ci[2]) })) %>% arrange(rho)
print(f8 %>% mutate(across(where(is.numeric), ~round(.x,3))), row.names=FALSE)

cat("\nMonte Carlo error of BCa endpoints (SD across 20 independent seeds):\n")
grid <- expand.grid(gene=c("ICOS","CD28","GCNT4"), B=c(1000,2000,5000,10000), seed=1:20, stringsAsFactors=FALSE)
res <- mclapply(seq_len(nrow(grid)), function(i) bca(grid$gene[i], grid$B[i], 1000 + grid$seed[i]),
                mc.cores=max(1, detectCores()-1))
grid$lo <- sapply(res, `[`, 1); grid$hi <- sapply(res, `[`, 2)
mc <- grid %>% group_by(B, gene) %>% summarise(sd_lo=sd(lo), sd_hi=sd(hi),
        range_lo=diff(range(lo)), range_hi=diff(range(hi)), .groups="drop") %>%
  group_by(B) %>% summarise(max_MC_SD=max(sd_lo, sd_hi), max_range_across_seeds=max(range_lo, range_hi), .groups="drop")
print(mc %>% mutate(across(-B, ~round(.x,4))), row.names=FALSE)
write.csv(mc, file.path(REV,"tables","R1_bootstrap_MC_error.csv"), row.names=FALSE)
write.csv(f8, file.path(REV,"tables","R1_figure8_reproduction.csv"), row.names=FALSE)
saveRDS(list(mc=mc, grid=grid, f8=f8, LIS6=LIS6), file.path(REV,"results_bca.rds"))
