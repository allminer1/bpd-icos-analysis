if (!exists("PROJECT_ROOT")) PROJECT_ROOT <- Sys.getenv("BPD_PROJECT_ROOT", ".")
# =====================================================================
# Immune-cell revisions
#   R3.6  raw p, BH q and direction for all 22 LM22 subsets; figure legend clarity
#   R3.8  granulocytes marked as exploratory inside the figure
#   R2.2  explicit, pre-specified criterion for the 13 subsets in Figure 7A
#   (+)   GA / birth weight / sex adjusted comparison, for consistency with R1.1
# =====================================================================
REV <- file.path(PROJECT_ROOT, "revision")
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(ggplot2); library(patchwork); library(effsize)})
d <- readRDS(file.path(REV,"revision_data.rds"))
y <- d$y; fr <- d$frac; cl <- d$clin
nice <- function(x) trimws(gsub("  +"," ",gsub("\\."," ",x)))
nice2 <- function(x) sub("regulatory Tregs","regulatory (Tregs)", nice(x))
GRAN <- c("Neutrophils","Eosinophils")

tab <- do.call(rbind, lapply(colnames(fr), function(v) {
  a <- fr[y==0, v]; b <- fr[y==1, v]
  det <- sum(fr[,v] > 0)
  # quasi-binomial GLM on the fraction, adjusted for GA, birth weight and sex
  pa <- tryCatch({ m <- glm(fr[,v] ~ y + cl$ga_weeks + I(cl$birthweight_g/100) + cl$male, family=quasibinomial)
                   summary(m)$coefficients["y","Pr(>|t|)"] }, error=function(e) NA_real_)
  data.frame(Cell=v, Detected_n=det, Detected_pct=100*det/length(y),
    BPDneg_median=median(a), BPDneg_q1=quantile(a,.25), BPDneg_q3=quantile(a,.75),
    BPDpos_median=median(b), BPDpos_q1=quantile(b,.25), BPDpos_q3=quantile(b,.75),
    Direction=ifelse(mean(b)>mean(a),"higher in BPD+","lower in BPD+"),
    Cliffs_delta=as.numeric(cliff.delta(b, a)$estimate),
    P_raw=if (det == 0) NA_real_ else wilcox.test(b, a, exact=FALSE)$p.value,
    P_adjusted_GA_BW_sex=if (det < 0.2*length(y)) NA_real_ else pa) })) %>%   # sparse subsets: model not estimable
  mutate(q_BH_22={ q <- rep(NA_real_, n()); k <- !is.na(P_raw); q[k] <- p.adjust(P_raw[k], "BH"); q },
         # BH over the 20 subsets that could be tested (2 are zero in every sample)
         Set=case_when(Cell %in% GRAN ~ "Excluded: granulocyte, Ficoll-depleted (exploratory)",
                       Detected_pct < 20 ~ "Excluded: non-zero in <20% of samples",
                       TRUE ~ "Included in gene-immune correlation analysis"),
         q_BH_adjusted_primary13=NA_real_) %>% arrange(P_raw)
inc <- tab$Set == "Included in gene-immune correlation analysis"
tab$q_BH_adjusted_primary13[inc] <- p.adjust(tab$P_adjusted_GA_BW_sex[inc], "BH")
stopifnot(sum(inc) == 13, setequal(tab$Cell[inc], d$FRAC13))

out <- tab %>% transmute(`Cell type`=nice2(Cell), Set,
  `Non-zero, n (%)`=sprintf("%d (%.0f%%)", Detected_n, Detected_pct),
  `BPD- median (IQR)`=sprintf("%.3f (%.3f-%.3f)", BPDneg_median, BPDneg_q1, BPDneg_q3),
  `BPD+ median (IQR)`=sprintf("%.3f (%.3f-%.3f)", BPDpos_median, BPDpos_q1, BPDpos_q3),
  Direction=ifelse(Detected_n==0, "not estimable (zero in all samples)", Direction),
  `Cliff's delta`=round(Cliffs_delta,2),
  `P (Mann-Whitney, raw)`=signif(P_raw,3), `q (BH, 20 testable subsets)`=signif(q_BH_22,3),
  `FDR < 0.05`=ifelse(q_BH_22<0.05,"yes","no"),
  `P adjusted for GA, BW, sex`=signif(P_adjusted_GA_BW_sex,3),
  `q adjusted (13 primary subsets)`=signif(q_BH_adjusted_primary13,3))
write.csv(out, file.path(REV,"tables","TableS_immune_22_subsets.csv"), row.names=FALSE)
print(tab %>% transmute(Cell=substr(nice2(Cell),1,28), set=substr(Set,1,12), nz=Detected_n,
        delta=round(Cliffs_delta,2), p=signif(P_raw,2), q22=signif(q_BH_22,2),
        p_adj=signif(P_adjusted_GA_BW_sex,2), q_adj13=signif(q_BH_adjusted_primary13,2)), row.names=FALSE)
cat(sprintf("\nFDR<0.05 across 22 subsets (unadjusted comparison): %s\n",
            paste(nice(tab$Cell[which(tab$q_BH_22<0.05)]), collapse=", ")))
cat(sprintf("Primary subsets with adjusted q<0.05: %d of 13 (min q = %.3f)\n",
            sum(tab$q_BH_adjusted_primary13<0.05, na.rm=TRUE), min(tab$q_BH_adjusted_primary13, na.rm=TRUE)))

# ---------------------------------------------------------------- Figure 5B (revised)
COL <- c("BPD-"="#8E44AD","BPD+"="#27AE60")
lg <- as.data.frame(fr) %>% mutate(grp=factor(ifelse(y==1,"BPD+","BPD-"), levels=c("BPD-","BPD+"))) %>%
  pivot_longer(-grp, names_to="Cell", values_to="v") %>% left_join(tab[,c("Cell","P_raw","q_BH_22","Set")], by="Cell")
fmtp <- function(p) ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
shortn <- function(x) sub("T cells CD4 memory ","CD4 memory ", sub("Dendritic cells ","DC ", x))
lg$lab <- ifelse(is.na(lg$P_raw), sprintf("%s\nzero in all samples", shortn(nice2(lg$Cell))),
                 sprintf("%s\np = %s, q = %s", shortn(nice2(lg$Cell)), fmtp(lg$P_raw), fmtp(lg$q_BH_22)))
th <- theme_bw(base_size=10) + theme(panel.grid.minor=element_blank(), legend.position="none",
        strip.background=element_rect(fill="grey96", colour="grey75"), strip.text=element_text(size=8),
        plot.title=element_text(size=11, face="bold", hjust=0), axis.text.x=element_text(size=8))
panel <- function(set, title, ncol, shade=NA) {
  s <- lg %>% filter(Set==set)
  ord <- tab %>% filter(Set==set) %>% arrange(is.na(P_raw), P_raw) %>% pull(Cell)
  s$lab <- factor(s$lab, levels=unique(s$lab[order(match(s$Cell, ord))]))
  s$v_lim <- ave(s$v, s$Cell, FUN=function(z) if (all(z==0)) 0.01 else max(z))
  p <- ggplot(s, aes(grp, v, fill=grp)) + geom_blank(aes(y=v_lim)) + geom_blank(aes(y=0))
  if (!is.na(shade)) p <- p + annotate("rect", xmin=-Inf, xmax=Inf, ymin=-Inf, ymax=Inf, fill=shade, alpha=.55)
  p + geom_boxplot(outlier.shape=NA, alpha=.8, width=.55) + geom_jitter(width=.14, height=0, size=.55, alpha=.5) +
    facet_wrap(~lab, scales="free_y", ncol=ncol) + scale_fill_manual(values=COL) +
    labs(x=NULL, y="Estimated fraction", title=title) + th }
p1 <- panel("Included in gene-immune correlation analysis",
            "Subsets included in the gene-immune correlation analysis (n = 13)", 7)
p2 <- panel("Excluded: granulocyte, Ficoll-depleted (exploratory)",
            "Granulocytes: exploratory only (depleted by Ficoll-Isopaque)", 2, shade="grey88")
p3 <- panel("Excluded: non-zero in <20% of samples", "Subsets with non-zero estimates in <20% of samples", 7, shade="grey94")
leg <- ggplot(data.frame(g=factor(c("BPD-","BPD+"),levels=c("BPD-","BPD+")), x=1, y=1), aes(x,y,fill=g)) +
  geom_tile() + scale_fill_manual(values=COL, name=NULL) + theme_void() + theme(legend.position="top")
fig <- (p1 / (p2 | plot_spacer() | guide_area()) / p3) +
  plot_layout(heights=c(2, 1, 1), guides="collect") +
  plot_annotation(title="Estimated immune cell fractions by BPD status",
                  caption="",
                  theme=theme(plot.title=element_text(size=13), plot.caption=element_text(size=8.5, hjust=0)))
fig <- (p1 / (p2 + plot_spacer() + plot_layout(widths=c(2,5))) / p3) +
  plot_layout(heights=c(2.1, 1.05, 1.05)) +
  plot_annotation(title="Estimated immune cell fractions by BPD status",
                  caption="Purple: BPD-; green: BPD+.  p: two-sided Mann-Whitney test (unadjusted).  q: Benjamini-Hochberg adjusted across the 20 testable LM22 subsets (two were zero in all samples).\nShaded panels were excluded from the gene-immune correlation analysis; granulocyte estimates are exploratory because Ficoll-Isopaque separation depletes granulocytes.",
                  theme=theme(plot.title=element_text(size=13), plot.caption=element_text(size=8.5, hjust=0)))
ggsave(file.path(REV,"figures","Figure5B_revised.png"), fig, width=13, height=10.5, dpi=300)
ggsave(file.path(REV,"figures","Figure5B_revised.tiff"), fig, width=13, height=10.5, dpi=300, compression="lzw")

# ---------------------------------------------------------------- Figure 5A (revised)
ordS <- order(-(y==0), -fr[,"Neutrophils"])   # BPD- first, then by neutrophil fraction
cells <- colnames(fr)
pal <- colorRampPalette(RColorBrewer::brewer.pal(12,"Paired"))(length(cells)); names(pal) <- cells
labs_leg <- setNames(ifelse(cells %in% GRAN, paste0(nice2(cells), " †"), nice2(cells)), cells)
sa <- as.data.frame(fr) %>% mutate(gsm=d$gsm, grp=factor(ifelse(y==1,"BPD+","BPD-"),levels=c("BPD-","BPD+"))) %>%
  pivot_longer(-c(gsm,grp), names_to="Cell", values_to="v") %>%
  mutate(gsm=factor(gsm, levels=d$gsm[ordS]), Cell=factor(Cell, levels=cells))
f5a <- ggplot(sa, aes(gsm, v, fill=Cell)) + geom_col(width=1) +
  facet_grid(~grp, scales="free_x", space="free_x") +
  scale_fill_manual(values=pal, labels=labs_leg, name=NULL) +
  scale_y_continuous(expand=c(0,0), labels=scales::percent) +
  labs(x=NULL, y="Estimated fraction", title="Estimated immune cell composition of peripheral blood",
       caption="Each bar is one sample; samples ordered by neutrophil fraction within group.\n† Granulocyte estimates are exploratory: Ficoll-Isopaque separation depletes granulocytes.") +
  theme_bw(base_size=11) + theme(axis.text.x=element_blank(), axis.ticks.x=element_blank(),
    panel.grid=element_blank(), legend.text=element_text(size=7.5), legend.key.size=unit(9,"pt"),
    plot.caption=element_text(size=8.5, hjust=0), strip.background=element_rect(fill="grey96"))
ggsave(file.path(REV,"figures","Figure5A_revised.png"), f5a, width=12, height=6.2, dpi=300)
ggsave(file.path(REV,"figures","Figure5A_revised.tiff"), f5a, width=12, height=6.2, dpi=300, compression="lzw")
saveRDS(tab, file.path(REV,"results_immune.rds"))
cat("figures written\n")
