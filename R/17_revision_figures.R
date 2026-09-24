if (!exists("PROJECT_ROOT")) PROJECT_ROOT <- Sys.getenv("BPD_PROJECT_ROOT", ".")
# =====================================================================
# New figures for the revision
#   Figure S_stability  : gene correlation + LASSO selection stability (R1.2, R3.3)
#   Figure S_auc        : individual-gene AUCs, discovery vs validation (R3.5, R2.1)
#   Figure 10 (new)     : external validation in GSE220135 (R2.1, R3.4)
# =====================================================================
REV <- file.path(PROJECT_ROOT, "revision")
suppressPackageStartupMessages({library(ggplot2); library(dplyr); library(tidyr); library(patchwork); library(pROC)})
M <- readRDS(file.path(REV,"results_R1_R3_models.rds")); V <- readRDS(file.path(REV,"results_validation.rds"))
d <- readRDS(file.path(REV,"revision_data.rds"))
G <- d$GENES9; LM22 <- c("CD28","ICOS","CD96")
COL <- c("BPD-"="#8E44AD","BPD+"="#27AE60")
th <- theme_bw(base_size=11) + theme(panel.grid.minor=element_blank(), plot.title=element_text(size=12),
                                     plot.tag=element_text(face="bold", size=13))

# ------------------------------------------------ stability figure
cm <- M$R33$cm; hc <- hclust(as.dist(1 - cm), method="average"); ord <- G[hc$order]
cmd <- as.data.frame(as.table(cm)) %>% setNames(c("a","b","rho")) %>%
  mutate(a=factor(a, levels=ord), b=factor(b, levels=rev(ord)))
pA <- ggplot(cmd, aes(a, b, fill=rho)) + geom_tile(colour="white") +
  geom_text(aes(label=sprintf("%.2f", rho)), size=3) +
  scale_fill_gradient(low="#FDEBD0", high="#A04000", limits=c(0.6,1), name="Spearman\nrho") +
  labs(x=NULL, y=NULL, title="Correlation among the nine candidate genes") + th +
  theme(axis.text.x=element_text(angle=45, hjust=1), panel.grid=element_blank())
st <- M$R33$stab %>% select(Gene, `CV folds (20 x 10)`=CV_nonzero, `Bootstrap (500)`=Bootstrap_nonzero,
                           `First to enter, subsampling`=CPSS_first_to_enter) %>%
  pivot_longer(-Gene, names_to="Measure", values_to="v") %>%
  mutate(Gene=factor(Gene, levels=rev(M$R33$stab$Gene)),
         Measure=factor(Measure, levels=c("CV folds (20 x 10)","Bootstrap (500)","First to enter, subsampling")))
pB <- ggplot(st, aes(Measure, Gene, fill=v)) + geom_tile(colour="white") +
  geom_text(aes(label=ifelse(v == 1, "100%", sprintf("%.1f%%", 100*v))), size=3.1) +
  scale_fill_gradient(low="#F4F6F7", high="#1F618D", limits=c(0,1), labels=scales::percent, name="Frequency") +
  labs(x=NULL, y=NULL, title="LASSO selection stability") + th +
  theme(axis.text.x=element_text(angle=20, hjust=1), panel.grid=element_blank())
ggsave(file.path(REV,"figures","FigureS2_LASSO_stability.png"), (pA | pB) + plot_annotation(tag_levels="A"),
       width=12.5, height=5.2, dpi=300)

# ------------------------------------------------ individual AUCs, both cohorts
disc <- M$R35 %>% transmute(Gene, cohort="Discovery: GSE32472", AUC, lo, hi)
val  <- V$rep %>% transmute(Gene, cohort="Validation: GSE220135", AUC=AUC_locked_direction, lo, hi)
aa <- rbind(disc, val) %>% mutate(Gene=factor(Gene, levels=rev(disc$Gene[order(-disc$AUC)])),
                                   set=ifelse(Gene %in% LM22, "LM22 constituent", "non-LM22"))
pC <- ggplot(aa, aes(AUC, Gene, colour=cohort)) + geom_vline(xintercept=.5, linetype=2, colour="grey60") +
  geom_errorbar(aes(xmin=lo, xmax=hi), width=.25, position=position_dodge(width=.6), orientation="y") +
  geom_point(size=2.6, position=position_dodge(width=.6)) +
  scale_colour_manual(values=c("Discovery: GSE32472"="#1F618D","Validation: GSE220135"="#D35400"), name=NULL) +
  scale_x_continuous(limits=c(.35,1)) +
  labs(x="AUC (95% CI); lower expression predicts BPD", y=NULL,
       title="Discrimination of individual candidate genes") + th + theme(legend.position="top")
ggsave(file.path(REV,"figures","FigureS3_individual_gene_AUC.png"), pC, width=7.6, height=5.6, dpi=300)

# ------------------------------------------------ external validation figure
yv <- V$meta$y
rc <- function(s, lab) { r <- roc(yv, s, quiet=TRUE, direction="<")
  df <- data.frame(fpr=1-r$specificities, tpr=r$sensitivities); df <- df[order(df$fpr, df$tpr),]
  df <- rbind(data.frame(fpr=0,tpr=0), df, data.frame(fpr=1,tpr=1)); df <- df[!duplicated(df),]
  stopifnot(!is.unsorted(df$fpr), !is.unsorted(df$tpr)); ci <- as.numeric(ci.auc(r))
  df$model <- sprintf("%s: AUC %.3f (%.3f-%.3f)", lab, as.numeric(auc(r)), ci[1], ci[3]); df }
rr <- rbind(rc(V$score$LASSO, "ICOS (locked LASSO model)"), rc(V$score$Ridge, "9 genes, locked ridge"),
            rc(V$score$`9-gene mean score (unweighted)`, "9-gene mean score"))
rr$model <- factor(rr$model, levels=unique(rr$model))
pD <- ggplot(rr, aes(fpr, tpr, colour=model)) + geom_abline(slope=1, intercept=0, linetype=2, colour="grey65") +
  geom_step(direction="vh", linewidth=.9) + coord_equal(xlim=c(0,1), ylim=c(0,1)) +
  scale_colour_manual(values=c("#C0392B","#1F618D","#117864"), name=NULL) + guides(colour=guide_legend(ncol=1)) +
  labs(x="1 - Specificity", y="Sensitivity", title="Locked models in the validation cohort") +
  th + theme(legend.position="bottom", legend.text=element_text(size=8.5))
bx <- as.data.frame(V$Xv) %>% mutate(grp=factor(ifelse(yv==1,"BPD+","BPD-"), levels=c("BPD-","BPD+"))) %>%
  pivot_longer(-grp, names_to="Gene", values_to="v") %>% left_join(V$rep[,c("Gene","AUC_locked_direction","q_BH_one_sided")], by="Gene") %>%
  mutate(lab=sprintf("%s\nAUC %.2f, q %s", Gene, AUC_locked_direction, ifelse(q_BH_one_sided<0.001,"< 0.001",sprintf("= %.3f",q_BH_one_sided))))
bx$lab <- factor(bx$lab, levels=unique(bx$lab[order(-bx$AUC_locked_direction)]))
pE <- ggplot(bx, aes(grp, v, fill=grp)) + geom_boxplot(outlier.shape=NA, alpha=.8, width=.55) +
  geom_jitter(width=.14, height=0, size=.8, alpha=.55) + facet_wrap(~lab, scales="free_y", ncol=3) +
  scale_fill_manual(values=COL, guide="none") +
  labs(x=NULL, y="Expression (variance-stabilised)", title="Candidate genes in the validation cohort") +
  th + theme(strip.text=element_text(size=8.5), strip.background=element_rect(fill="grey96"))
fig10 <- (pD | pE) + plot_layout(widths=c(1, 1.25)) + plot_annotation(tag_levels="A",
  title="External validation in GSE220135 (day 14 whole blood; 14 BPD, 54 non-BPD)",
  caption="All models and the direction of effect were fixed in GSE32472 before GSE220135 was analysed. Genes were standardised within each cohort;\nonly discrimination is assessed because calibration does not transfer between microarray and RNA-seq platforms. q: BH-adjusted one-sided p (lower in BPD).",
  theme=theme(plot.title=element_text(size=13), plot.caption=element_text(size=8.5, hjust=0)))
ggsave(file.path(REV,"figures","Figure10_external_validation.png"), fig10, width=13.5, height=7.4, dpi=300)
ggsave(file.path(REV,"figures","Figure10_external_validation.tiff"), fig10, width=13.5, height=7.4, dpi=300, compression="lzw")
cat("done\n")
