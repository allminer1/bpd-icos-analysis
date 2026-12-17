# Round 2 / Phase 1 figure: (A) log2FC unadjusted vs A1 for the 65 genes; (B) module-score OR per SD by model
# Composition-adjusted rows (Phase 2) are appended by 22_M2_composition.R when available.
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))   # placeholders contain – Δ ρ ≥; a C locale would escape them
set.seed(20261011)
REV <- Sys.getenv("BPD_REV", "."); R2 <- file.path(REV, "round2")
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(dplyr); library(ggrepel)})
P1 <- readRDS(file.path(R2, "data", "phase1_results.rds")); S <- readRDS(file.path(R2, "data", "r2_objects.rds"))
G9 <- S$d$GENES9; OI <- c(blue = "#0072B2", orange = "#E69F00", green = "#009E73", red = "#D55E00", grey = "#999999")

pr <- P1$ref_probe
A <- data.frame(gene = names(pr), U = P1$TT$U[pr, "logFC"], A1 = P1$TT$A1[pr, "logFC"], qA1 = P1$TT$A1[pr, "adj.P.Val"])
A$cand <- A$gene %in% G9
lim <- range(c(A$U, A$A1, 0))
pA <- ggplot(A, aes(U, A1)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey55") +
  geom_hline(yintercept = 0, colour = "grey80") + geom_vline(xintercept = 0, colour = "grey80") +
  geom_point(aes(colour = cand), size = 2, alpha = .85) +
  ggrepel::geom_text_repel(data = A[A$cand, ], aes(label = gene), size = 3, fontface = "italic", max.overlaps = 20, min.segment.length = 0) +
  scale_colour_manual(values = c(`FALSE` = OI[["grey"]], `TRUE` = OI[["red"]]), labels = c("other published genes", "nine candidates"), name = NULL) +
  coord_equal(xlim = lim, ylim = lim) +
  labs(x = expression(log[2]*" fold change, unadjusted"), y = expression(log[2]*" fold change, adjusted (A1)"),
       title = "65 published genes, before and after adjustment") +
  theme_bw(base_size = 11) + theme(legend.position = "bottom", panel.grid.minor = element_blank())

GM <- P1$GM; m <- GM[GM$term == "module", ]
m$model <- ifelse(m$adjusted, ifelse(m$cohort == "GSE32472", "GA (spline) + BW + sex + day", "GA + BW + sex"), "Unadjusted")
extra <- file.path(R2, "data", "phase2_module_forest_rows.rds")
if (file.exists(extra)) m <- bind_rows(m, readRDS(extra))
m$model <- factor(m$model, levels = rev(unique(c("Unadjusted", "GA (spline) + BW + sex + day", "GA + BW + sex", m$model))))
pB <- ggplot(m, aes(OR, model, colour = cohort)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = .2, orientation = "y", position = position_dodge(width = .5)) +
  geom_point(size = 2.6, position = position_dodge(width = .5)) +
  scale_x_log10(breaks = c(.1, .2, .5, 1, 2)) +
  scale_colour_manual(values = c(GSE32472 = OI[["blue"]], GSE220135 = OI[["orange"]]), name = NULL) +
  labs(x = "Odds ratio for BPD per 1 SD higher module score (log scale)", y = NULL,
       title = "Nine-gene module score and BPD") +
  theme_bw(base_size = 11) + theme(legend.position = "bottom", panel.grid.minor = element_blank())

fig <- (pA | pB) + plot_layout(widths = c(1, 1.15)) + plot_annotation(tag_levels = "A")
ggsave(file.path(R2, "figures", "R2_Fig_adjustment.png"), fig, width = 12.5, height = 5.8, dpi = 600)
ggsave(file.path(R2, "figures", "R2_Fig_adjustment.tiff"), fig, width = 12.5, height = 5.8, dpi = 600, compression = "lzw")
cat("figure written\n")
