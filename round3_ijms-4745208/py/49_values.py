# -*- coding: utf-8 -*-
"""Round 3 (ijms-4745208): every number that the revised manuscript and the response letter quote, read from the result tables.
Nothing is typed by hand: each value is formatted here from tables/R3_*.csv (and three round-2 tables) and written to
tables/placeholders_R3.json. py/50_redline_manuscript.py and py/51_response_letter.py import V from this file.
Run:  BPD_REV=<revision_ijms> python py/49_values.py
"""
import os, json, re
import numpy as np, pandas as pd
from scipy.stats import spearmanr
REV = os.environ.get('BPD_REV', '.'); R2 = f'{REV}/round2'; R3 = f'{REV}/round3_ijms-4745208'
T = lambda f: pd.read_csv(f'{R3}/tables/{f}')
MIN = '−'                                                                # U+2212, as in the manuscript
def num(x, d=2):
    s = f'{abs(x):.{d}f}'; return (MIN if (x < 0 and float(s) != 0) else '') + s
def pv(p):                                                               # manuscript style: 0.005 / 0.018 / < 0.001
    return '< 0.001' if p < 0.0005 else f'{p:.3f}'
def P(p): return ('*p* ' + pv(p)) if p < 0.0005 else f'*p* = {pv(p)}'
def Q(p): return 'q < 0.001' if p < 0.0005 else f'q = {p:.3f}' if p < 0.0995 else f'q = {p:.2f}'
V = {}
# ------------------------------------------------------------------ composition models (py/41)
F = T('R3_C_firth_models.csv')
def row(setkey, model, term=None, method='Firth', table=None):
    d = F[F['set'].str.contains(setkey, regex=False) & (F.model == model) & (F.method == method)]
    if term is not None: d = d[d.term == term]
    if table is not None: d = d[d.table == table]
    assert len(d) == 1, (setkey, model, term, method, len(d)); return d.iloc[0]
def OR(r, sep='; '): return f'OR {r.OR:.2f}{sep}95% CI {r.lo:.2f}–{r.hi:.2f}'
def ci(r): return f'95% CI {r.lo:.2f}–{r.hi:.2f}'
S61, S93 = 'n = 61', 'n = 93'
names = {'T': 'T cells (CD4 + CD8) [primary]', 'CD4': 'CD4+ T cells', 'CD8': 'CD8+ T cells', 'Tnuc': 'T cells / nucleated leukocytes (nRBC removed)',
         'Tlym': 'T cells / lymphocytes (logit)', 'Tlymraw': 'T cells / lymphocytes (untransformed share)', 'lym': 'All lymphocytes (T + B + NK)',
         'nonT': 'Non-T lymphocytes (B + NK)', 'gran': 'Granulocytes', 'grannuc': 'Granulocytes / nucleated leukocytes', 'nrbc': 'Nucleated red cells'}
for k, m in names.items():
    for tag, s in (('61', S61), ('93', S93)):
        r = row(s, m, table='C1'); V[f'C1.{k}.{tag}'] = OR(r); V[f'C1.{k}.{tag}.or'] = f'{r.OR:.2f}'; V[f'C1.{k}.{tag}.ci'] = ci(r); V[f'C1.{k}.{tag}.p'] = P(r.P)
for k, m in {'T_gran': 'T cells + granulocytes (T term)', 'T_nrbc': 'T cells + nucleated red cells (T term)', 'T_nonT': 'T cells + non-T lymphocytes (T term)'}.items():
    for tag, s in (('61', S61), ('93', S93)): V[f'C1.{k}.{tag}'] = OR(row(s, m, term='z_T', table='C1'))
r = row('n = 91', 'T cells + infection at day 14 (T term)'); V['C2.T_inf'] = OR(r); V['C2.n'] = str(int(r.n)); V['C2.events'] = str(int(r.events))
V['C2.T_same'] = OR(row('n = 91', 'T cells, same infants, no infection term'))
r = row('n = 77', 'T cells, infants without infection'); V['C2.T_noninf'] = OR(r); V['C2.noninf_n'] = str(int(r.n)); V['C2.noninf_events'] = str(int(r.events))
A = T('R3_C_analysis_set_93.csv')
V['C2.n_infected'] = str(int((A.inf_day14 == 1).sum())); V['C2.n_infected_bpd'] = str(int(((A.inf_day14 == 1) & (A.y == 1)).sum()))
def med(x, d=1): return f'{np.median(x):.{d}f}%, IQR {np.percentile(x, 25):.{d}f}–{np.percentile(x, 75):.{d}f}'
for tag, D in (('93', A), ('61', A[A.rnaseq == 'yes'])):
    V[f'D.n.{tag}'] = str(len(D)); V[f'D.bpd.{tag}'] = str(int(D.y.sum())); V[f'D.nobpd.{tag}'] = str(int((D.y == 0).sum()))
    for g, lab in ((1, 'bpd'), (0, 'nobpd')):
        d = D[D.y == g]
        V[f'D.T.{lab}.{tag}'] = med(100 * d['T']); V[f'D.nrbc_med.{lab}.{tag}'] = f'{np.median(100 * d.nrbc):.1f}%'
        V[f'D.lym_med.{lab}.{tag}'] = f'{np.median(100 * d.lym):.1f}%'; V[f'D.gran_med.{lab}.{tag}'] = f'{np.median(100 * d.gran):.1f}%'
    V[f'D.rho_T_GA.{tag}'] = f'{spearmanr(D["T"], D.ga).statistic:.2f}'
V['D.cd8_floor.93'] = str(int((A.cd8t <= 0.001).sum()))
# module with / without composition (C3)
for meth in ('Firth', 'ML'):
    a = row('paired', 'Module + GA + BW + sex', method=meth, table='C3'); b = row('paired', 'Module + GA + BW + sex + T cells', term='module_68', method=meth)
    c = row('paired', 'Module + GA + BW + sex + T cells + granulocytes', method=meth); t = row('paired', 'Module + GA + BW + sex + T cells (T term)', method=meth)
    V[f'C3.{meth}.mod'] = OR(a); V[f'C3.{meth}.mod_T'] = OR(b); V[f'C3.{meth}.mod_Tgran'] = OR(c); V[f'C3.{meth}.T_joint'] = OR(t)
    for k, r_ in (('mod', a), ('mod_T', b), ('mod_Tgran', c)): V[f'C3.{meth}.{k}.or'] = f'{r_.OR:.2f}'; V[f'C3.{meth}.{k}.ci'] = ci(r_)
    if meth == 'Firth':
        ba, bb = np.log(a.OR), np.log(b.OR); V['C3.change'] = f'+{bb - ba:.2f}'; V['C3.change_pct'] = f'{100 * (bb - ba) / -ba:.0f}%'
r = row('n = 67', 'Module + GA + BW + sex', method='ML'); V['C3.ML.mod67'] = OR(r) + '; ' + P(r.P)
r = row('n = 68', 'Module, unadjusted', method='ML'); V['C3.ML.mod68'] = OR(r)
B = T('R3_C3_bootstrap_module_logOR.csv'); dlt = B.beta_module_with_T - B.beta_module_without_T
V['C3.boot_lo'] = num(np.percentile(dlt, 2.5)); V['C3.boot_hi'] = '+' + num(np.percentile(dlt, 97.5)); V['C3.boot_n'] = f'{len(B):,}'
V['C3.boot_toward_null'] = f'{100 * np.mean(dlt > 0):.0f}%'
# RNA scores vs methylation (C4) and their ORs
C4 = T('R3_C4_rna_vs_methylation_spearman.csv').set_index(['methylation_estimate', 'rna_score'])
def rho(a, b): r = C4.loc[(a, b)]; return f'{r.spearman_rho:.2f}'
def rhoci(a, b): r = C4.loc[(a, b)]; return f'ρ = {r.spearman_rho:.2f}; 95% CI {r.ci_lo:.2f}–{r.ci_hi:.2f}'
same = [rho('T', 'MCP-counter T cells'), rho('cd8t', 'MCP-counter CD8 T cells'), rho('cd8t', 'xCell CD8+ T-cells'), rho('cd4t', 'xCell CD4+ T-cells')]
V['C4.rho_same_range'] = f'{min(same)}–{max(same)}'; V['C4.rho_cross_cd4_xcd8'] = rho('cd4t', 'xCell CD8+ T-cells (cross)'); V['C4.rho_cross_cd8_xcd4'] = rho('cd8t', 'xCell CD4+ T-cells (cross)')
V['C4.rho_T_mcp'] = rhoci('T', 'MCP-counter T cells'); V['C4.rho_cd4_xcell'] = rhoci('cd4t', 'xCell CD4+ T-cells'); V['C4.rho_cd8_xcell'] = rhoci('cd8t', 'xCell CD8+ T-cells'); V['C4.rho_cd8_mcp'] = rhoci('cd8t', 'MCP-counter CD8 T cells')
for k, m in {'mcpT': 'MCP-counter T cells', 'mcpCD8': 'MCP-counter CD8 T cells', 'xCD4': 'xCell CD4+ T-cells', 'xCD8': 'xCell CD8+ T-cells', 'panT': 'pan-T marker score'}.items():
    for tag, s in (('61', 'n = 61'), ('67', 'n = 67')): V[f'C4.{k}.{tag}'] = OR(row(s, m, table='C4'))
# bulk expression with composition as a covariate (C5, S3)
C5 = T('R3_C5_bulk_expression_adjusted.csv').set_index(['gene', 'model']); S3 = T('R3_S3_GSE32472_bulk_expression_adjusted.csv').set_index(['gene', 'model'])
def diff(tab, g, m): r = tab.loc[(g, m)]; return f'{num(r.diff_SD)} SD; 95% CI {num(r.ci_lo)} to {num(r.ci_hi)}'
M0, M1 = 'GA + BW + sex', '+ methylation T-cell proportion'
for g in ('CD28', 'PRKCH', 'KLF12', 'CD96', 'ICOS', 'module'):
    V[f'C5.{g}.adj'] = diff(C5, g, M0); V[f'C5.{g}.adjT'] = diff(C5, g, M1)
    if g != 'module': V[f'C5.{g}.adjT.q'] = Q(C5.loc[(g, M1)].q_BH_9)
genes9 = [g for g in C5.index.get_level_values(0).unique() if g != 'module']
V['C5.n_q05_adjT'] = str(int(sum(C5.loc[(g, M1)].q_BH_9 < 0.05 for g in genes9))); V['C5.genes_q05_adjT'] = ', '.join(g for g in genes9 if C5.loc[(g, M1)].q_BH_9 < 0.05)
V['S3.max_abs_panT'] = f'{max(abs(S3.loc[(g, "+ pan-T marker score")].diff_SD) for g in genes9):.2f}'
V['S3.ICOS.panT'] = diff(S3, 'ICOS', '+ pan-T marker score'); V['S3.module.panT'] = diff(S3, 'module', '+ pan-T marker score'); V['S3.module.A1'] = diff(S3, 'module', 'GA spline + BW + sex + day')
# GSE32472 scores (S2)
S2 = T('R3_S2_GSE32472_score_OR.csv'); s2 = S2[(S2.outcome == 'y') & S2.score.isin(['mcp_T', 'mcp_CD8', 'xcell_CD4', 'xcell_CD8'])]
u = s2[s2.model == 'unadjusted']; a = s2[s2.model != 'unadjusted']
V['S2.unadj_range'] = f'{u.OR.min():.2f}–{u.OR.max():.2f}'; V['S2.adj_range'] = f'{a.OR.min():.2f}–{a.OR.max():.2f}'; V['S2.adj_all_ci_include_1'] = str(bool(((a.lo < 1) & (a.hi > 1)).all()))
# enrichment before / after adjustment (R/44)
TC = T('R3_E1_Tcell_sets_count.csv').set_index(['cohort', 'model'])
for k, (c, m) in {'32U': ('GSE32472', 'U'), '32A1': ('GSE32472', 'A1'), '32A2': ('GSE32472', 'A2-markers'), '22U': ('GSE220135', 'U'), '22A': ('GSE220135', 'A'),
                  '22A61': ('GSE220135', 'A (n with methylation)'), '22AC': ('GSE220135', 'A+composition')}.items():
    V[f'E1.neg.{k}'] = str(int(TC.loc[(c, m)].n_Tcell_q05_negative)); V[f'E1.tot.{k[:2]}'] = str(int(TC.loc[(c, m)].n_Tcell_sets))
E = T('R3_E1_figure4_sets_by_model.csv')
def nes(c, m, s): r = E[(E.cohort == c) & (E.model == m) & (E.set == s)].iloc[0]; return f'{num(r.fgsea_NES)} ({Q(r.fgsea_padj)})'
K = 'KEGG_T_CELL_RECEPTOR_SIGNALING_PATHWAY'; Gs = 'GOBP_T_CELL_RECEPTOR_SIGNALING_PATHWAY'; CD = 'REACTOME_REGULATION_OF_T_CELL_ACTIVATION_BY_CD28_FAMILY'
V['E1.KEGG_TCR.32U'] = nes('GSE32472', 'U', K); V['E1.KEGG_TCR.32A1'] = nes('GSE32472', 'A1', K)
V['E1.GO_TCR.22U'] = nes('GSE220135', 'U', Gs); V['E1.GO_TCR.22A'] = nes('GSE220135', 'A', Gs); V['E1.GO_TCR.22AC'] = nes('GSE220135', 'A+composition', Gs)
V['E1.CD28.22A'] = nes('GSE220135', 'A', CD); V['E1.CD28.n'] = str(int(E[(E.cohort == 'GSE220135') & (E.set == CD)].n_genes.iloc[0]))
adj = E[E.model != 'U']; V['E1.camera_min_q_adjusted'] = f'{adj.camera_q_within_model.min():.2f}'
# miRNA site-strength gradient (R/43) and round-2 shift
Mg = T('R3_M1_site_gradient.csv'); a1 = Mg[(Mg.response == 'lfc_A1') & Mg.family.isin(['let7', 'miR27', 'miR182'])]
full = a1[a1.predictor.str.contains('per class') | a1.predictor.str.contains('per unit')]
V['M1.min_holm'] = f'{full.P_holm_3_families.min():.2f}'; V['M1.min_p_one_sided'] = f'{full.P_one_sided_negative.min():.3f}'
V['M1.site_only_min_p'] = f'{a1[a1.predictor.str.contains("only")].P_one_sided_negative.min():.2f}'
r = Mg[(Mg.response == 'lfc_A1') & (Mg.family == 'all three')].iloc[0]; V['M1.nfam'] = f'β = {num(r.beta, 4)} per family; one-sided *p* = {r.P_one_sided_negative:.3f}'
Sp = T('R3_M1_down65_site_presence.csv').set_index('family')
series = lambda xs: ', '.join(xs[:-1]) + ' and ' + xs[-1]
V['M1.down_pct'] = series([f'{100 * Sp.loc[f].down_with_7mer / Sp.loc[f].down_total:.0f}%' for f in ('let7', 'miR27', 'miR182')])
V['M1.univ_pct'] = series([f'{Sp.loc[f].univ_with_7mer_pct:.0f}%' for f in ('let7', 'miR27', 'miR182')]); V['M1.down_total'] = str(int(Sp.down_total.iloc[0]))
Sh = T('R3_M1_round2_shift_with_holm.csv').set_index('family'); V['M1.shift182_p'] = f'{Sh.loc["miR182"].P_one_sided_lower:.3f}'; V['M1.shift_min_holm'] = f'{Sh.P_holm.min():.3f}'
# MuSiC and CD4 vs CD8 (R/46, py/46)
MV = T('R3_MU1_music_variants_summary.csv'); main = MV[MV.variant.str.contains('top 100')].iloc[0]; dflt = MV[MV.variant.str.contains('default')].iloc[0]
V['MU.rho_cd4'] = f'{main.rho_CD4:.2f}'; V['MU.rho_cd8'] = f'{main.rho_CD8:.2f}'; V['MU.default_zero_cd4'] = str(int(dflt.zero_CD4)); V['MU.default_zero_cd8'] = str(int(dflt.zero_CD8))
RC = T('R3_MU0_reference_cells_per_infant.csv'); tot = RC.drop(columns='infant').values.sum()
V['MU.ref_cells'] = f'{int(tot):,}'; V['MU.ref_infants'] = str(len(RC)); V['MU.ref_neut_pct'] = f'{100 * RC.Neutrophil.sum() / tot:.1f}%'; V['MU.ref_ery_pct'] = f'{100 * RC.Erythroid.sum() / tot:.1f}%'
hb = re.search(r'carry a median of (\d+)% \(range (\d+)-(\d+)%\)', open(f'{R3}/logs/46_music.log').read()); V['MU.hb_median'] = hb.group(1) + '%'; V['MU.hb_range'] = f'{hb.group(2)}–{hb.group(3)}%'
M3 = T('R3_MU3_cd4_cd8_by_method.csv')
def m3(method, setk): d = M3[(M3.method == method) & M3['set'].str.contains(setk, regex=False)]; assert len(d) == 1; return d.iloc[0]
for k, (meth, setk) in {'meth61': ('DNA methylation', 'n = 61'), 'xcell67': ('xCell', 'n = 67'), 'music67': ('MuSiC, neonatal reference', 'n = 67'), 'music61': ('MuSiC, neonatal reference', 'n = 61')}.items():
    r = m3(meth, setk); V[f'MU3.{k}.cd4'] = f'{r.OR_CD4:.2f}'; V[f'MU3.{k}.cd8'] = f'{r.OR_CD8:.2f}'
    V[f'MU3.{k}.cd4.full'] = f'OR {r.OR_CD4:.2f}; 95% CI {r.CD4_lo:.2f}–{r.CD4_hi:.2f}'; V[f'MU3.{k}.cd8.full'] = f'OR {r.OR_CD8:.2f}; 95% CI {r.CD8_lo:.2f}–{r.CD8_hi:.2f}'
    V[f'MU3.{k}.diff'] = f'{num(r.diff_logOR_CD4_minus_CD8)}; {num(r.diff_boot_lo)} to {num(r.diff_boot_hi)}'; V[f'MU3.{k}.rho'] = f'{r.spearman_CD4_CD8:.2f}'
M4 = T('R3_MU4_music_other_OR.csv').set_index('estimate')
for k, e in {'T': 'MuSiC T (CD4 + CD8)', 'lym': 'MuSiC lymphocytes (T + B + NK)', 'Tlym': 'MuSiC T / lymphocytes', 'neut': 'MuSiC neutrophils'}.items():
    r = M4.loc[e]; V[f'MU4.{k}'] = f'OR {r.OR:.2f}; 95% CI {r.lo:.2f}–{r.hi:.2f}'
# denominators (R/47) and round-2 lineage agreement (Table S20)
D1 = T('R3_D1_GSE32472_two_excluded_arrays.csv'); V['D1.gsm'] = ' and '.join(D1.gsm); V['D1.days'] = ', '.join(str(int(x)) for x in D1.day)
D2 = T('R3_D2_miRWalk_pairs_not_in_TableS3.csv'); V['D2.pairs'] = series([f'{m.replace("hsa-", "")}–*{g}*' for m, g in zip(D2.mirna, D2.gene)]); V['D2.n'] = str(len(D2))
D4 = T('R3_D4_3UTR_denominators.csv'); V['D4.down'] = str(int(D4.n_with_3UTR_in_universe.iloc[0])); V['D4.up'] = str(int(D4.n_with_3UTR_in_universe.iloc[1]))
L = pd.read_csv(f'{R2}/tables/R2_M2_lineage_agreement.csv').set_index('comparison').loc['minus65']
for k in L.index: V[f'S20.{k}'] = f'{L[k]:.2f}'
if __name__ == '__main__':
    json.dump(V, open(f'{R3}/tables/placeholders_R3.json', 'w'), ensure_ascii=False, indent=1)
    for k, v in V.items(): print(f'{k:28s} {v}')
    print(f'\n{len(V)} values written to tables/placeholders_R3.json')
