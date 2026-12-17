# -*- coding: utf-8 -*-
"""Round 3 (ijms-4745208): new Supplementary Tables S23-S29 (appended; existing Tables S1-S22 keep their numbers).
Each sheet is one table; its blocks are copied unchanged from tables/R3_*.csv (the source file is named above every block), so the
workbook holds no number that is not in a result table. Values are results of the analysis scripts, not spreadsheet formulas.
Run:  BPD_REV=<revision_ijms> python py/48_supplement_tables.py   ->  supplement/Supplementary_Tables_S23-S29.xlsx
"""
import os
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment
from openpyxl.utils import get_column_letter
REV = os.environ.get('BPD_REV', '.'); R3 = f'{REV}/round3_ijms-4745208'
T = lambda f: pd.read_csv(f'{R3}/tables/{f}')
ARIAL = 'Arial'; F0 = Font(name=ARIAL, size=10); FB = Font(name=ARIAL, size=10, bold=True); FT = Font(name=ARIAL, size=11, bold=True); FI = Font(name=ARIAL, size=9, italic=True)
GENERAL = ('Odds ratios (OR) are per 1 SD of the standardised predictor. "Firth": Firth penalised logistic regression with profile penalised-likelihood '
           '95% CI and P value; "ML": ordinary (maximum-likelihood) logistic regression with Wald 95% CI. Covariates: gestational age (GA), birth weight (BW) '
           'and sex in GSE220135; GA (natural spline, 3 df), BW, sex and sampling day in GSE32472 (model A1). BPD in GSE220135 = severe BPD.')
SPEC = [
 ('S23', 'Table S23. Cell proportions and severe BPD in GSE220135: all 93 day-14 infants with DNA-methylation data and the 61 with paired RNA-seq.',
  [GENERAL, 'Proportions are the DNA-methylation-derived estimates of Cho et al. (Sci. Rep. 2023; their Supplementary Table S1), logit-transformed and standardised '
            'within the analysed set unless stated. "nRBC removed": denominator restricted to nucleated leukocytes. n and events (infants with BPD) are given for every model.'],
  [('A. Firth models of cell proportions (C1) and infection sensitivity analyses (C2)', 'R3_C_firth_models.csv', lambda d: d[d.table.isin(['C1', 'C2'])]),
   ('B. Analysis set: one row per infant (proportions as fractions of 1; rnaseq = paired RNA-seq library available; inf_day14 = infection at day 14)', 'R3_C_analysis_set_93.csv', None)]),
 ('S24', 'Table S24. RNA-based cell-type scores (MCP-counter, xCell, pan-T marker score) in GSE220135 and, separately, in the Ficoll-enriched arrays of GSE32472.',
  [GENERAL, 'Scores are relative abundances, not proportions. Spearman correlations are between a score and the methylation-derived proportion of the same '
            '("cross": of the other) cell type in the 61 paired infants, with bias-corrected and accelerated bootstrap 95% CI (2,000 resamples of infants).'],
  [('A. GSE220135: agreement of RNA-based scores with methylation-derived proportions (n = 61)', 'R3_C4_rna_vs_methylation_spearman.csv', None),
   ('B. GSE220135: adjusted odds ratios per SD of each score (C4)', 'R3_C_firth_models.csv', lambda d: d[d.table == 'C4']),
   ('C. GSE32472: agreement between scores (n = 95 arrays)', 'R3_S1_GSE32472_score_agreement.csv', None),
   ('D. GSE32472: odds ratios per SD for any BPD (outcome y) and severe BPD, unadjusted and adjusted (ordinary and Firth)', 'R3_S2_GSE32472_score_OR.csv', None)]),
 ('S25', 'Table S25. MuSiC deconvolution of GSE220135 with a neonatal single-cell reference (GSE271413) and comparison of CD4+ and CD8+ T cells across methods.',
  [GENERAL, 'Reference: 12 libraries of 8 extremely preterm infants (1 week and 1 month), annotated by marker genes. "zero_CD4/zero_CD8": libraries (of 68) in which the '
            'estimate is zero. The main setting (6 leukocyte types, top 100 reference markers per type) was chosen on agreement with the methylation estimates only. '
            'diff_logOR_CD4_minus_CD8: difference of the two log-odds ratios from separate models, with a stratified bootstrap 95% interval.'],
  [('A. Reference cells per infant and annotated type', 'R3_MU0_reference_cells_per_infant.csv', None),
   ('B. Mean normalised expression of marker genes by annotated type (check of the annotation)', 'R3_MU0_reference_marker_check.csv', None),
   ('C. MuSiC settings: fit and agreement with methylation-derived proportions (Spearman rho, n = 61)', 'R3_MU1_music_variants_summary.csv', None),
   ('D. Main setting: agreement with methylation-derived proportions (BCa bootstrap 95% CI)', 'R3_MU2_music_vs_methylation.csv', None),
   ('E. CD4+ and CD8+ T cells and severe BPD by method (Firth; separate and joint models)', 'R3_MU3_cd4_cd8_by_method.csv', None),
   ('F. Other MuSiC estimates and severe BPD (main setting, n = 67)', 'R3_MU4_music_other_OR.csv', None)]),
 ('S26', 'Table S26. Bulk-expression differences of the nine genes with the T-cell content of the sample as a covariate, and module models with and without cell composition.',
  [GENERAL, 'diff_SD: adjusted difference BPD minus no BPD in within-cohort SD units, with 95% CI; q_BH_9: Benjamini-Hochberg across the nine genes within a model. '
            'These are differences in bulk expression after adjustment; they are not measurements of expression per T cell. Block D: change of the module log-odds ratio '
            'when the T-cell proportion is added, in stratified bootstrap resamples (an attenuation of a point estimate, not a mediated proportion).'],
  [('A. GSE220135 (n = 61): nine genes and module score', 'R3_C5_bulk_expression_adjusted.csv', None),
   ('B. GSE32472 (n = 95): nine genes and module score', 'R3_S3_GSE32472_bulk_expression_adjusted.csv', None),
   ('C. GSE220135: module score and severe BPD with and without composition (C3)', 'R3_C_firth_models.csv', lambda d: d[d.table == 'C3']),
   ('D. Bootstrap of the module log-odds ratio without and with the T-cell proportion: summary', 'R3_C3_bootstrap_module_logOR.csv',
    lambda d: d.assign(change=d.beta_module_with_T - d.beta_module_without_T).describe(percentiles=[.025, .25, .5, .75, .975]).T.reset_index().rename(columns={'index': 'quantity'}))]),
 ('S27', 'Table S27. Gene-set enrichment before and after adjustment (preranked GSEA with fgsea, and camera).',
  ['Genes ranked by the moderated t statistic of each model. GSE32472: U, unadjusted; A1, GA spline + BW + sex + day; A2-markers, A1 + pan-T, monocyte and neutrophil marker '
   'scores. GSE220135 (limma on variance-stabilised counts): U; A, GA + BW + sex; A (n with methylation), same model in the 61 infants; A+composition, A + methylation-derived '
   'T-cell and granulocyte proportions. Collections: GO biological process, KEGG (legacy), Reactome (MSigDB 2026.1.Hs; 15-500 genes). q: Benjamini-Hochberg within model and '
   'collection. T-cell-related sets: names matching T_CELL, TCR, LYMPHOCYTE, CD28, ZAP_70, PD_1 or IMMUNOLOGICAL_SYNAPSE.'],
  [('A. Number of gene sets with q < 0.05 by cohort, model and collection', 'R3_E1_gsea_summary.csv', None),
   ('B. T-cell-related gene sets with q < 0.05 and negative enrichment score', 'R3_E1_Tcell_sets_count.csv', None),
   ('C. The gene sets of Figure 4 under each model (fgsea NES and adjusted P; camera P)', 'R3_E1_figure4_sets_by_model.csv', None),
   ('D. Top 15 gene sets per cohort and model', 'R3_E1_fgsea_top15_per_model.csv', None)]),
 ('S28', 'Table S28. miRNA site-strength gradient: log2 fold change by predicted site class and context++ score (TargetScan 8.0).',
  ['Universe: 16,483 genes tested in the differential expression analysis that have a 3\'UTR annotation. Three seed families (let-7b-5p and let-7c-5p share the let-7 seed). '
   'Site class: strongest canonical site in the 3\'UTR (0 none, 1 6mer, 2 7mer-A1, 3 7mer-m8, 4 8mer). Models: log2FC ~ predictor + log 3\'UTR length + mean expression; '
   'one-sided P for a negative slope; Holm correction across the three families. lfc_A1: covariate-adjusted model A1; lfc_U: unadjusted.'],
  [('A. Slopes of log2 fold change on site class, context++ score and number of families with a >= 7mer site', 'R3_M1_site_gradient.csv', None),
   ('B. Mean log2 fold change by site class', 'R3_M1_site_class_means.csv', None),
   ('C. Genes with a >= 7mer site among the 60 down-regulated genes with a 3\'UTR annotation, by family', 'R3_M1_down65_site_presence.csv', None),
   ('D. Genome-wide shift of predicted targets (round-2 analysis) with Holm correction across the three families', 'R3_M1_round2_shift_with_holm.csv', None)]),
 ('S29', 'Table S29. Sample sets, denominators and additional miRWalk pairs.',
  ['A: the 65 genes were identified in 97 day-14 arrays (58 BPD+, 39 BPD-); the two arrays listed were then excluded and all later analyses used 95 arrays (57 BPD+, 38 BPD-). '
   'B: observations behind Figure 7B and Tables S14 and S22. C: genes of each set that are in the miRNA-target universe (denominators for Tables S3 and S15). '
   'D: pairs returned by the rebuilt miRWalk 3.0 export (3\'UTR, binding probability >= 0.95) that are not among the 25 miRWalk calls of Table S3.'],
  [('A. GSE32472 arrays in the 97-array differential expression but not in the 95-array analyses', 'R3_D1_GSE32472_two_excluded_arrays.csv', None),
   ('B. GSE220135 day-14 analysis sets', 'R3_D3_GSE220135_analysis_sets.csv', None),
   ('C. 3\'UTR denominators', 'R3_D4_3UTR_denominators.csv', None),
   ('D. miRWalk pairs not in Table S3', 'R3_D2_miRWalk_pairs_not_in_TableS3.csv', None)])]

wb = Workbook(); ws0 = wb.active; ws0.title = 'Contents'
ws0['A1'] = 'Supplementary Tables S23-S29 (added in revision of manuscript ijms-4745208)'; ws0['A1'].font = FT
for k, (name, title, notes, blocks) in enumerate(SPEC):
    ws0.cell(3 + k, 1, title).font = F0
ws0.cell(4 + len(SPEC), 1, 'Every block is an unchanged copy of the result file named above it (folder round3_ijms-4745208/tables of the analysis archive).').font = FI
ws0.column_dimensions['A'].width = 150
def cellval(v):
    if pd.isna(v): return None
    if hasattr(v, 'item'): v = v.item()
    return round(v, 6) if isinstance(v, float) else v
for name, title, notes, blocks in SPEC:
    ws = wb.create_sheet(name); r = 1
    ws.cell(r, 1, title).font = FT; r += 1
    for nte in notes:
        c = ws.cell(r, 1, nte); c.font = FI; c.alignment = Alignment(wrap_text=True, vertical='top'); ws.merge_cells(start_row=r, start_column=1, end_row=r, end_column=12)
        ws.row_dimensions[r].height = 15 * (1 + len(nte) // 170); r += 1
    width = {}
    for btitle, fname, fn in blocks:
        d = T(fname); d = fn(d) if fn else d
        d = d.rename(columns={c: 'cell_type' for c in d.columns if c.startswith('Unnamed')})
        r += 1; ws.cell(r, 1, btitle).font = FB; r += 1; ws.cell(r, 1, f'Source: tables/{fname}').font = FI; r += 1
        for j, col in enumerate(d.columns): ws.cell(r, j + 1, col).font = FB; width[j] = max(width.get(j, 8), len(str(col)) + 2)
        r += 1
        for row in d.itertuples(index=False):
            for j, v in enumerate(row):
                v = cellval(v); c = ws.cell(r, j + 1, v); c.font = F0
                if isinstance(v, float): c.number_format = '0.000' if abs(v) >= 0.001 or v == 0 else '0.00E+00'
                width[j] = max(width[j], min(len(str(v)) + 2, 60))
            r += 1
    for j, w_ in width.items(): ws.column_dimensions[get_column_letter(j + 1)].width = w_ if j else max(w_, 30)
os.makedirs(f'{R3}/supplement', exist_ok=True); out = f'{R3}/supplement/Supplementary_Tables_S23-S29.xlsx'; wb.save(out)
print('written', out, '| sheets:', wb.sheetnames)
