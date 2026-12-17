"""Round 2 / Phases 7 and 8 (Reviewer 3, M7 and M8) -- run with Python because R was not available
in the session that ran these steps. Same data objects and definitions as the R scripts 21-22.
Phase 7: LIS -> expression level of its genes, partial Spearman with composition, adjusted group difference.
Phase 8a: UMAP clusters (quantile-normalised probe matrix) and their drivers. Phase 8b: severity gradient.
Not done here (needs R/sva and the CEL files): SVA, scan dates -> Claude Code task.
Decision rules: R2_TASKS.md Phase 7 (written 2026-10-11, before this run)."""
import os, json, gzip, zlib, re, datetime
import numpy as np, pandas as pd, rdata
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
np.random.seed(20261011)
REV = os.environ.get('BPD_REV', '.'); BAL = os.environ.get('BPD_PROJECT_ROOT', '.'); R2 = f'{REV}/round2'
LOG = open(f'{R2}/logs/27_M7_M8_python.log', 'w')
def log(*a):
    s = ' '.join(str(x) for x in a); print(s); LOG.write(s + '\n')
log('Phase 7-8 (Python) run:', datetime.datetime.now().isoformat(timespec='seconds'))
PH = f'{R2}/tables/placeholders_R2.json'; PHL = json.load(open(PH, encoding='utf-8'))
def put(k, v): PHL[k] = v
def fmt_p(p): return f'{p:.1e}' if p < 0.001 else f'{p:.3f}'

d = rdata.read_rds(f'{REV}/revision_data.rds')
E = pd.DataFrame(np.asarray(d['expr']), index=[str(x) for x in d['expr'].coords['dim_0'].values], columns=[str(x) for x in d['gsm']])
P = pd.DataFrame(np.asarray(d['probes']), index=[str(x) for x in d['probes'].coords['dim_0'].values], columns=[str(x) for x in d['gsm']])
cl = d['clin'].copy(); cl.index = [str(x) for x in d['gsm']]; cl['y'] = np.asarray(d['y']).astype(int)
cl['bw100'] = cl['birthweight_g'] / 100
fr = pd.DataFrame(np.asarray(d['frac']), index=cl.index, columns=[str(x) for x in d['frac'].coords['dim_1'].values])
G9 = [str(x) for x in d['GENES9']]; LIS6 = [str(x) for x in d['LIS6']]
log(f'n = {len(cl)} (BPD {cl.y.sum()}, no BPD {(1-cl.y).sum()}); genes {E.shape[0]}; probes {P.shape[0]}')

def z(df): return (df - df.mean(axis=1).values[:, None]) / df.std(axis=1, ddof=1).values[:, None]
def score(genes): g = [x for x in genes if x in E.index]; return z(E.loc[g]).mean(axis=0)
def lineage(f):
    g = lambda pat: f[[c for c in f.columns if re.match(pat, c)]].sum(axis=1)
    return pd.DataFrame({'T': g(r'^T\.cells'), 'B': g(r'^B\.cells|^Plasma'), 'NK': g(r'^NK'), 'MonoMac': g(r'^Monocytes|^Macrophages'),
                         'DC': g(r'^Dendritic'), 'Gran': g(r'^Neutrophils|^Eosinophils'), 'Mast': g(r'^Mast')})
lin = lineage(fr); lg = lambda p: np.log(np.clip(p, .001, .999) / (1 - np.clip(p, .001, .999)))
MK = {'panT': ['CD3E','CD3D','CD3G','CD2','CD5','CD6','CD247','LCK'], 'B': ['MS4A1','CD79A','CD79B','CD19'],
      'NK': ['KLRD1','NKG7','GNLY','PRF1'], 'mono': ['CD14','FCN1','LYZ','CSF1R'], 'neut': ['FCGR3B','CSF3R','CXCR2','FPR1']}
mk = pd.DataFrame({k: score(v) for k, v in MK.items()})
LIS = z(E.loc[LIS6]).mean(axis=0)
log('LIS check: Spearman with published definition recomputed here vs itself n/a; LIS mean BPD/no BPD',
    round(LIS[cl.y == 1].mean(), 3), round(LIS[cl.y == 0].mean(), 3),
    '; Wilcoxon P', fmt_p(stats.mannwhitneyu(LIS[cl.y == 1], LIS[cl.y == 0]).pvalue), '(manuscript 0.0295)')

# ------------------------------------------------------------------ Phase 7
log('\n== Phase 7a. Expression level of the LIS genes (mean log2 RMA, percentile among all genes) ==')
mean_all = E.mean(axis=1); pct = mean_all.rank(pct=True) * 100
ref_genes = ['ALB', 'INS', 'SFTPC', 'CD3E', 'ACTB']
T7a = pd.DataFrame({'gene': LIS6 + ref_genes, 'role': ['LIS'] * 6 + ['reference (not expressed in blood)'] * 3 + ['reference (expressed)'] * 2})
T7a['mean_log2'] = [round(mean_all.get(g, np.nan), 2) for g in T7a.gene]; T7a['percentile'] = [round(pct.get(g, np.nan), 1) for g in T7a.gene]
log(T7a.to_string(index=False)); T7a.to_csv(f'{R2}/tables/R2_M7_LIS_gene_expression.csv', index=False)
put('M7.cytokine_percentiles', '; '.join(f'{g} {pct[g]:.0f}th' for g in ['IL6','TNF','IL1B','CXCL8']) +
    f' (S100A8 {pct["S100A8"]:.0f}th, S100A9 {pct["S100A9"]:.0f}th; for reference, ALB {pct["ALB"]:.0f}th and INS {pct["INS"]:.0f}th)')

def partial_spearman(x, y, Z):
    R = pd.concat([x.rename('x'), y.rename('y'), Z], axis=1).rank()
    Zc = sm.add_constant(R.iloc[:, 2:]); rx = sm.OLS(R.x, Zc).fit().resid; ry = sm.OLS(R.y, Zc).fit().resid
    r = np.corrcoef(rx, ry)[0, 1]; n = len(R); k = Z.shape[1]
    t = r * np.sqrt((n - 2 - k) / (1 - r ** 2)); p = 2 * stats.t.sf(abs(t), n - 2 - k)
    return r, p
covsets = {'GA + neutrophil + monocyte marker scores': pd.concat([cl.ga_weeks.rename('ga'), mk.neut, mk.mono], axis=1),
           'GA + CIBERSORT granulocyte + monocyte/macrophage (logit)': pd.DataFrame({'ga': cl.ga_weeks, 'lGran': lg(lin.Gran), 'lMM': lg(lin.MonoMac)}),
           'GA only': pd.DataFrame({'ga': cl.ga_weeks})}
rows = []
for cname, Z in covsets.items():
    for g in G9:
        r0 = stats.spearmanr(E.loc[g], LIS)
        r, p = partial_spearman(E.loc[g], LIS, Z)
        rows.append([cname, g, round(r0.correlation, 3), r, p])
T7b = pd.DataFrame(rows, columns=['adjustment', 'gene', 'rho_unadjusted', 'partial_rho', 'P'])
T7b['q_BH_9'] = T7b.groupby('adjustment').P.transform(lambda p: multipletests(p, method='fdr_bh')[1])
log('\n== Phase 7b. Partial Spearman, candidate gene vs LIS =='); log(T7b.round(4).to_string(index=False))
T7b.to_csv(f'{R2}/tables/R2_M7_partial_spearman.csv', index=False)
pm = T7b[T7b.adjustment.str.startswith('GA + neutrophil')]
pc = T7b[T7b.adjustment.str.startswith('GA + CIBERSORT')]
put('M7.partial_rho_range', f'ρ {pm.partial_rho.min():.2f} to {pm.partial_rho.max():.2f} with marker scores and {pc.partial_rho.min():.2f} to {pc.partial_rho.max():.2f} with CIBERSORT fractions (unadjusted ρ {pm.rho_unadjusted.min():.2f} to {pm.rho_unadjusted.max():.2f})')
put('M7.n_partial_sig', f'{int((pm.q_BH_9 < 0.05).sum())} (marker scores) and {int((pc.q_BH_9 < 0.05).sum())} (CIBERSORT fractions)')

X = sm.add_constant(pd.DataFrame({'bpd': cl.y, 'ga': cl.ga_weeks, 'bw100': cl.bw100, 'male': cl.male, 'day': cl.day}))
f = sm.OLS(LIS, X).fit(); b, lo, hi = f.params.bpd, *f.conf_int().loc['bpd']; pp = f.pvalues.bpd
f0 = sm.OLS(LIS, sm.add_constant(cl.y.rename('bpd'))).fit()
log(f'\n== Phase 7c. LIS ~ BPD + GA + BW + sex + day: β(BPD) = {b:.3f} (95% CI {lo:.3f} to {hi:.3f}; P = {fmt_p(pp)}); unadjusted β = {f0.params.bpd:.3f} (P = {fmt_p(f0.pvalues.bpd)})')
X2 = X.assign(neut=mk.neut, mono=mk.mono); f2 = sm.OLS(LIS, X2).fit()
log(f'   + neutrophil and monocyte scores: β(BPD) = {f2.params.bpd:.3f} (P = {fmt_p(f2.pvalues.bpd)}); R² LIS~neut+mono alone = {sm.OLS(LIS, sm.add_constant(mk[["neut","mono"]])).fit().rsquared:.2f}')
put('M7.LIS_adj', f'{b:.2f} SD-units (95% CI {lo:.2f} to {hi:.2f}; P = {fmt_p(pp)}), compared with {f0.params.bpd:.2f} (P = {fmt_p(f0.pvalues.bpd)}) unadjusted')
put('M7.LIS_myeloid_R2', f'{sm.OLS(LIS, sm.add_constant(mk[["neut","mono"]])).fit().rsquared:.2f}')
ok_corr = ((pm.partial_rho.abs() >= 0.3) & (pm.q_BH_9 < 0.05)).sum() >= 7
ok_expr = all(pct[g] > 50 for g in ['IL6', 'TNF', 'IL1B', 'CXCL8'])
verdict = 'keep' if (ok_corr and ok_expr) else 'MAES'
log(f'Phase 7 rule: partial |ρ| ≥ 0.3 & q < 0.05 in ≥ 7/9 genes: {ok_corr}; IL6/TNF/IL1B/CXCL8 above 50th percentile: {ok_expr} -> M7.verdict = {verdict}')
put('M7.verdict', verdict)

# ------------------------------------------------------------------ Phase 8b severity
raw = open(f'{BAL}/GSE32472_cibersort/data/GSE32472_series_matrix.txt.gz', 'rb').read()
txt = zlib.decompressobj(16 + zlib.MAX_WBITS).decompress(raw).decode('utf-8', 'replace')
L = [l for l in txt.split('\n') if l.startswith('!Sample_geo_accession') or 'bronchopulmonary dysplasia (bpd) group' in l]
gsm_all = [x.strip('"') for x in L[0].split('\t')[1:]]; grade_all = [x.strip('"') for x in L[1].split('\t')[1:]]
gmap = {g: (int(v.split(':')[1].strip()[0]) if v.split(':')[1].strip()[0].isdigit() else np.nan) for g, v in zip(gsm_all, grade_all)}
cl['grade'] = [gmap[g] for g in cl.index]
log('\n== Phase 8b. Severity gradient ==\nGrade counts:', cl.grade.value_counts().sort_index().to_dict())
put('M8.n_mild', str(int((cl.grade == 1).sum())))
mod = z(E.loc[G9]).mean(axis=0); mod = (mod - mod.mean()) / mod.std(ddof=1); cl['module'] = mod
def jt(x, g):  # Jonckheere-Terpstra, normal approximation with tie correction, increasing alternative tested two-sided
    lev = sorted(pd.unique(g)); grp = [x[g == l].values for l in lev]; Sj = 0.0
    for i in range(len(grp)):
        for j in range(i + 1, len(grp)):
            a, b_ = grp[i][:, None], grp[j][None, :]; Sj += (b_ > a).sum() + 0.5 * (b_ == a).sum()
    n = np.array([len(v) for v in grp]); N = n.sum(); mu = (N ** 2 - (n ** 2).sum()) / 4
    var = (N ** 2 * (2 * N + 3) - (n ** 2 * (2 * n + 3)).sum()) / 72
    zz = (Sj - mu) / np.sqrt(var); return Sj, zz, 2 * stats.norm.sf(abs(zz))
rows = []
for t in G9 + ['module']:
    x = cl['module'] if t == 'module' else E.loc[t]
    _, zz, pj = jt(x, cl.grade)
    Xg = sm.add_constant(pd.DataFrame({'grade': cl.grade, 'ga': cl.ga_weeks, 'bw100': cl.bw100, 'male': cl.male, 'day': cl.day}))
    xs = (x - x.mean()) / x.std(ddof=1); fg = sm.OLS(xs, Xg).fit()
    bpd_only = cl.grade > 0
    fb = sm.OLS(xs[bpd_only], Xg[bpd_only]).fit()
    rows.append([t, zz, pj, fg.params.grade, *fg.conf_int().loc['grade'], fg.pvalues.grade, fb.params.grade, fb.pvalues.grade] +
                [round(xs[cl.grade == k].mean(), 2) for k in range(4)])
T8b = pd.DataFrame(rows, columns=['term', 'JT_z', 'JT_P', 'beta_per_grade_adj', 'lo', 'hi', 'P_adj', 'beta_per_grade_BPDonly_adj', 'P_BPDonly_adj',
                                  'mean_none', 'mean_mild', 'mean_moderate', 'mean_severe'])
log(T8b.round(4).to_string(index=False)); T8b.to_csv(f'{R2}/tables/R2_M8_severity.csv', index=False)
ga_by = cl.groupby('grade').ga_weeks.agg(['median', 'min', 'max']); log('GA by grade:\n' + ga_by.to_string())
m = T8b[T8b.term == 'module'].iloc[0]
put('M8.JT_P_module', fmt_p(m.JT_P))
put('M8.grade_trend_adj', f'{m.beta_per_grade_adj:.2f} SD per grade (95% CI {m.lo:.2f} to {m.hi:.2f}; P = {fmt_p(m.P_adj)}) across all four grades and {m.beta_per_grade_BPDonly_adj:.2f} SD per grade (P = {fmt_p(m.P_BPDonly_adj)}) within BPD+ only, both adjusted for GA, BW, sex and day; unadjusted means by grade (none/mild/moderate/severe) {m.mean_none:.2f}/{m.mean_mild:.2f}/{m.mean_moderate:.2f}/{m.mean_severe:.2f} SD')

# ------------------------------------------------------------------ Phase 8a UMAP
import umap
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_score, roc_auc_score
from sklearn.decomposition import PCA
Q = P.dropna(); srt = np.sort(Q.values, axis=0).mean(axis=1); rk = Q.rank(axis=0, method='first').astype(int) - 1
QN = pd.DataFrame(srt[rk.values], index=Q.index, columns=Q.columns)    # quantile normalisation (limma-like, ties by order)
emb = umap.UMAP(n_neighbors=15, random_state=20261011).fit_transform(QN.T.values)
km = KMeans(n_clusters=2, n_init=50, random_state=20261011).fit(emb); clu = pd.Series(km.labels_, index=QN.columns)
sil = silhouette_score(emb, km.labels_)
pcs = PCA(n_components=5).fit(QN.T.values); pc = pd.DataFrame(pcs.transform(QN.T.values)[:, :2], index=QN.columns, columns=['PC1', 'PC2'])
log(f'\n== Phase 8a. UMAP (n_neighbors 15) + k-means k = 2: cluster sizes {clu.value_counts().to_dict()}, silhouette {sil:.2f}; PCA variance PC1 {pcs.explained_variance_ratio_[0]:.2f}, PC2 {pcs.explained_variance_ratio_[1]:.2f}')
sexgenes = {g: E.loc[g] for g in ['XIST', 'RPS4Y1'] if g in E.index}
V = pd.DataFrame({'BPD': cl.y, 'grade': cl.grade, 'male sex': cl.male, 'GA': cl.ga_weeks, 'birth weight': cl.birthweight_g, 'sampling day': cl.day,
                  'XIST': sexgenes.get('XIST'), 'RPS4Y1': sexgenes.get('RPS4Y1'),
                  'LM22 T': lin['T'], 'LM22 B': lin.B, 'LM22 NK': lin.NK, 'LM22 Mono/Mac': lin.MonoMac, 'LM22 granulocyte': lin.Gran,
                  'pan-T score': mk.panT, 'monocyte score': mk.mono, 'neutrophil score': mk.neut, 'B score': mk.B, 'NK score': mk.NK,
                  'RBC/reticulocyte score': score(['HBB', 'HBA1', 'HBA2', 'ALAS2', 'CA1']), 'platelet score': score(['PPBP', 'PF4']),
                  'interferon score': score(['IFI27', 'IFI44L', 'ISG15', 'RSAD2']),
                  'array median (series matrix)': P.median(axis=0), 'array IQR (series matrix)': P.quantile(.75) - P.quantile(.25),
                  'GSM order': pd.Series(np.arange(len(cl)), index=cl.index), 'nine-gene module': cl.module})
rows = []
for v in V.columns:
    x = V[v]
    if x.isna().all(): continue
    auc = roc_auc_score(clu, x); auc = max(auc, 1 - auc)
    if x.nunique() <= 4:
        ct = pd.crosstab(clu, x); chi = stats.chi2_contingency(ct); p = chi[1]
    else:
        p = stats.mannwhitneyu(x[clu == 0], x[clu == 1]).pvalue
    rows.append([v, round(auc, 3), p, round(stats.spearmanr(x, pc.PC1).correlation, 2), round(stats.spearmanr(x, pc.PC2).correlation, 2),
                 round(x[clu == 0].mean(), 3), round(x[clu == 1].mean(), 3)])
T8a = pd.DataFrame(rows, columns=['variable', 'AUC_cluster', 'P', 'rho_PC1', 'rho_PC2', 'mean_cluster0', 'mean_cluster1']).sort_values('AUC_cluster', ascending=False)
log(T8a.to_string(index=False)); T8a.to_csv(f'{R2}/tables/R2_M8_umap_cluster_drivers.csv', index=False)
top = T8a.iloc[0]; bpd = T8a[T8a.variable == 'BPD'].iloc[0]
put('M8.umap_driver', f'{top.variable} (AUC {top.AUC_cluster:.2f}); next {T8a.iloc[1].variable} (AUC {T8a.iloc[1].AUC_cluster:.2f}) and {T8a.iloc[2].variable} (AUC {T8a.iloc[2].AUC_cluster:.2f}); BPD status AUC {bpd.AUC_cluster:.2f} (P = {fmt_p(bpd.P)})')
pd.DataFrame({'gsm': cl.index, 'umap1': emb[:, 0], 'umap2': emb[:, 1], 'cluster': clu.values, 'bpd': cl.y.values}).to_csv(f'{R2}/tables/R2_M8_umap_coordinates.csv', index=False)

# ------------------------------------------------------------------ figures (Figure 2 replacement; severity)
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
C_B, C_C = '#1b7837', '#762a83'
fig, ax = plt.subplots(1, 3, figsize=(13, 4.2))
o = cl.sort_values(['y', 'ga_weeks']).index
med = P[o].median(); q1 = P[o].quantile(.25); q3 = P[o].quantile(.75); xs = np.arange(len(o)); col = [C_B if cl.y[i] else C_C for i in o]
ax[0].vlines(xs, q1, q3, color=col, lw=1.2); ax[0].scatter(xs, med, c=col, s=8, zorder=3)
ax[0].set_xlabel('Sample (sorted by group, then GA)'); ax[0].set_ylabel('log2 expression (median, IQR)'); ax[0].set_title('A  Per-sample expression distribution', loc='left', fontsize=10)
for k, lab, c in [(1, 'BPD', C_B), (0, 'no BPD', C_C)]:
    s = cl.y.values == k; ax[1].scatter(emb[s, 0], emb[s, 1], c=c, s=22, label=lab, marker='o', edgecolor='white', lw=.4)
ax[1].legend(frameon=False, fontsize=8); ax[1].set_title('B  UMAP by BPD status', loc='left', fontsize=10); ax[1].set_xlabel('UMAP 1'); ax[1].set_ylabel('UMAP 2')
drv = V[top.variable]; sc = ax[2].scatter(emb[:, 0], emb[:, 1], c=drv, cmap='viridis', s=22, edgecolor='white', lw=.4)
lab_c = 'GEO accession order (processing proxy)' if top.variable == 'GSM order' else top.variable
plt.colorbar(sc, ax=ax[2], fraction=.046, label=lab_c); ax[2].set_title(f'C  UMAP by {lab_c}', loc='left', fontsize=10); ax[2].set_xlabel('UMAP 1')
for a in ax: a.spines[['top', 'right']].set_visible(False)
plt.tight_layout(); plt.savefig(f'{R2}/figures/R2_Fig2_QC_UMAP.png', dpi=600); plt.savefig(f'{R2}/figures/R2_Fig2_QC_UMAP.tiff', dpi=600)
fig, ax = plt.subplots(figsize=(4.6, 3.8)); labs = ['none', 'mild', 'moderate', 'severe']
for k in range(4):
    v = cl.module[cl.grade == k]; jit = np.random.uniform(-.12, .12, len(v))
    ax.scatter(np.full(len(v), k) + jit, v, s=14, color='#4d4d4d', alpha=.7)
    mu, se = v.mean(), v.std(ddof=1) / np.sqrt(len(v)); ax.errorbar(k + .25, mu, yerr=1.96 * se, fmt='o', color='#b2182b', capsize=3)
ax.set_xticks(range(4)); ax.set_xticklabels([f'{l}\n(n={int((cl.grade==i).sum())})' for i, l in enumerate(labs)])
ax.set_ylabel('Nine-gene module score (SD)'); ax.set_title(f'Module score by BPD grade (JT P = {fmt_p(m.JT_P)})', fontsize=9)
ax.spines[['top', 'right']].set_visible(False); plt.tight_layout(); plt.savefig(f'{R2}/figures/R2_FigS_severity.png', dpi=600); plt.savefig(f'{R2}/figures/R2_FigS_severity.tiff', dpi=600)

# ------------------------------------------------------------------ final wording of placeholders (same numbers, readable text)
from statsmodels.stats.multitest import multipletests as _mt
g = T8b[T8b.term != 'module'].copy(); g['q_adj'] = _mt(g.P_adj, method='fdr_bh')[1]; g['q_bpdonly'] = _mt(g.P_BPDonly_adj, method='fdr_bh')[1]
T8b.merge(g[['term', 'q_adj', 'q_bpdonly']], on='term', how='left').to_csv(f'{R2}/tables/R2_M8_severity.csv', index=False)
r = lambda v: T8a[T8a.variable == v].iloc[0]
put('M7.cytokine_percentiles', f'IL6 {pct["IL6"]:.0f}th, TNF {pct["TNF"]:.0f}th, IL1B {pct["IL1B"]:.0f}th and CXCL8 {pct["CXCL8"]:.0f}st, against {pct["S100A9"]:.0f}th–{pct["S100A8"]:.0f}th for S100A9/S100A8 (for reference, ALB {pct["ALB"]:.0f}th and INS {pct["INS"]:.0f}th)')
put('M7.LIS_adj', f'{b:.2f} (95% CI {lo:.2f} to {hi:.2f}; P = {pp:.2f}), compared with +{f0.params.bpd:.2f} (P = {f0.pvalues.bpd:.3f}) without adjustment (units: mean z-score)')
put('M7.LIS_myeloid_R2', f'{sm.OLS(LIS, sm.add_constant(mk[["neut","mono"]])).fit().rsquared:.2f}')
put('M8.umap_driver', f"the order of the GEO sample accessions, a proxy for array processing batch (AUC {r('GSM order').AUC_cluster:.2f}; P = {r('GSM order').P:.1e}), and not BPD status (AUC {r('BPD').AUC_cluster:.2f}; {r('BPD').mean_cluster0*100:.0f}% vs {r('BPD').mean_cluster1*100:.0f}% BPD in the two clusters), GA (AUC {r('GA').AUC_cluster:.2f}) or sex (AUC {r('male sex').AUC_cluster:.2f})")
put('M8.pc_text', f"The first principal component ({pcs.explained_variance_ratio_[0]*100:.0f}% of variance) tracked accession order (ρ = {r('GSM order').rho_PC1:.2f}); the second ({pcs.explained_variance_ratio_[1]*100:.0f}%) tracked the balance of lymphocytes and granulocytes (pan-T score ρ = {r('pan-T score').rho_PC2:.2f}, neutrophil score ρ = {r('neutrophil score').rho_PC2:.2f}) and correlated with the nine-gene module (ρ = {r('nine-gene module').rho_PC2:.2f}) and GA (ρ = {r('GA').rho_PC2:.2f})")
put('M8.grade_trend_adj', f"{m.beta_per_grade_adj:.2f} SD per grade (95% CI {m.lo:.2f} to {m.hi:.2f}; P = {m.P_adj:.3f}) after adjustment for GA, BW, sex and day (within BPD+ only {m.beta_per_grade_BPDonly_adj:.2f}; P = {m.P_BPDonly_adj:.3f}); no single gene kept an adjusted trend after BH correction (smallest q = {g.q_adj.min():.2f}, {g.loc[g.q_adj.idxmin(), 'term']})")
med_ga = cl.groupby('grade').ga_weeks.median()
put('M8.grade_means', f"none {m.mean_none:.2f}, mild {m.mean_mild:.2f}, moderate {m.mean_moderate:.2f}, severe {m.mean_severe:.2f} SD; median GA {med_ga[0]:.0f}, {med_ga[1]:.0f}, {med_ga[2]:.0f} and {med_ga[3]:.0f} weeks")

json.dump(PHL, open(PH, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
log('\nPlaceholders written: M7.*, M8.* (except M8.n_sv, M8.n_overlap_SVA: need R/sva).'); LOG.close()
