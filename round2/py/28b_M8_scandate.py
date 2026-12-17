"""Round 2 / Phase 8 -- array scan dates of the 95 GSE32472 CEL files (Reviewer 3, M8).
Python version of the "scandate" mode of R/28_M8_sva_scandate.R, written because R/affyio is not available in this
session. Same pre-specified rule (logs/decisions_R2.md, "Pre-specified BEFORE Phase 8 SVA and scan dates"):
scan date as day (days since the first scan) and as batch (scan day); AUC for UMAP-cluster membership, Spearman with
PC1/PC2 and SV1; the driver is the variable with the highest AUC.
Scan dates are read from the Command Console (Calvin) header field 'affymetrix-scan-date' of each CEL file.
Outputs (suffix _py so the R run, if made, does not collide): tables/R2_M8_scandates_py.csv,
tables/R2_M8_scandate_summary_py.csv, logs/28b_M8_scandate_python.log; keys M8.scan_* in placeholders_R2.json.
Usage: python py/28b_M8_scandate.py"""
import os, gzip, glob, json, re, datetime
import numpy as np, pandas as pd, rdata
from scipy import stats
from sklearn.metrics import roc_auc_score
from sklearn.decomposition import PCA
np.random.seed(20261011)
REV = os.environ.get('BPD_REV', '.'); BAL = os.environ.get('BPD_PROJECT_ROOT', '.'); R2 = f'{REV}/round2'
LOG = open(f'{R2}/logs/28b_M8_scandate_python.log', 'w')
def log(*a):
    s = ' '.join(str(x) for x in a); print(s); LOG.write(s + '\n')
log('Phase 8 scan-date run (Python):', datetime.datetime.now().isoformat(timespec='seconds'))

# ---- scan dates from the CEL headers
KEY = 'affymetrix-scan-date'.encode('utf-16-be')
def scan_date(f):
    b = gzip.open(f).read(200000)
    i = b.find(KEY)
    if i < 0: raise ValueError('no scan date in ' + f)
    m = re.search(rb'((?:\x00[0-9TZ:\-]){19,20})', b[i + len(KEY): i + len(KEY) + 120])
    return datetime.datetime.strptime(m.group(1).decode('utf-16-be').rstrip('Z'), '%Y-%m-%dT%H:%M:%S')
fs = sorted(glob.glob(f'{R2}/data/cel/*.CEL.gz'))
SD = pd.Series({os.path.basename(f).split('_')[0]: scan_date(f) for f in fs})

# ---- clusters, clinical data and PCs exactly as in py/27_M7_M8_python.py
um = pd.read_csv(f'{R2}/tables/R2_M8_umap_coordinates.csv').set_index('gsm')
d = rdata.read_rds(f'{REV}/revision_data.rds')
gsm = [str(x) for x in d['gsm']]
assert set(SD.index) == set(gsm) == set(um.index), 'GSM sets differ'
SD = SD[gsm]; um = um.loc[gsm]
cl = d['clin'].copy(); cl.index = gsm; cl['y'] = np.asarray(d['y']).astype(int)
P = pd.DataFrame(np.asarray(d['probes']), index=[str(x) for x in d['probes'].coords['dim_0'].values], columns=gsm)
Q = P.dropna(); srt = np.sort(Q.values, axis=0).mean(axis=1); rk = Q.rank(axis=0, method='first').astype(int) - 1
QN = pd.DataFrame(srt[rk.values], index=Q.index, columns=Q.columns)
pcs = PCA(n_components=5).fit(QN.T.values); pc = pd.DataFrame(pcs.transform(QN.T.values)[:, :2], index=gsm, columns=['PC1', 'PC2'])
order = pd.Series(np.arange(len(gsm)), index=gsm)
if stats.spearmanr(pc.PC1, order).correlation < 0: pc['PC1'] *= -1
log(f'PCA check: PC1 {pcs.explained_variance_ratio_[0]*100:.0f}% of variance; rho(PC1, GSM order) = {stats.spearmanr(pc.PC1, order).correlation:.2f}')

day = SD.dt.normalize(); days = (day - day.min()).dt.days.astype(float)
batch = day.dt.strftime('%Y-%m-%d')
clu = um.cluster.astype(int)
log(f'95 CEL headers read; scans on {batch.nunique()} different days, {batch.min()} to {batch.max()}')
log('\nScan day x UMAP cluster x BPD (n):')
log(pd.crosstab([batch], [clu.rename('cluster'), cl.y.rename('BPD')]).to_string())

def auc2(x):
    a = roc_auc_score(clu, x); return max(a, 1 - a)
def eta2(f):
    g = pd.get_dummies(f).astype(float).values
    beta, *_ = np.linalg.lstsq(g, clu.values.astype(float), rcond=None)
    res = clu.values - g @ beta; return 1 - (res ** 2).sum() / ((clu.values - clu.mean()) ** 2).sum()
try:
    sv1 = pd.Series(np.asarray(rdata.read_rds(f'{R2}/data/phase8_sva.rds')['A']['sv'])[:, 0], index=gsm)
except Exception as e:
    sv1 = None; log('SV1 not read:', e)
rows = []
for name, x in [('scan date (days since first scan)', days), ('GSM order', order.astype(float))]:
    rows.append({'variable': name, 'AUC_cluster': round(auc2(x), 3),
                 'P_cluster': stats.mannwhitneyu(x[clu == 0], x[clu == 1]).pvalue,
                 'rho_PC1': round(stats.spearmanr(x, pc.PC1).correlation, 2), 'rho_PC2': round(stats.spearmanr(x, pc.PC2).correlation, 2),
                 'rho_SV1': round(stats.spearmanr(x, sv1).correlation, 2) if sv1 is not None else np.nan,
                 'rho_with_GSM_order': round(stats.spearmanr(x, order).correlation, 2)})
tab = pd.DataFrame(rows); tab['eta2_scan_day_batches'] = [round(eta2(batch), 3), np.nan]

# scan-day batches vs BPD: Monte Carlo chi-square test (B = 1e5), analogous to fisher.test(simulate.p.value = TRUE)
ct = pd.crosstab(batch, cl.y); chi_obs = stats.chi2_contingency(ct, correction=False)[0]
rng = np.random.default_rng(20261011); yv = cl.y.values; bv = batch.values; B = 100000; ge = 0
codes = pd.factorize(bv)[0]; k = codes.max() + 1
exp = np.outer(np.bincount(codes, minlength=k), [len(yv) - yv.sum(), yv.sum()]) / len(yv)
for _ in range(B // 1000):
    perm = np.array([rng.permutation(yv) for _ in range(1000)])
    ones = np.stack([np.bincount(codes, weights=p, minlength=k) for p in perm])
    obs = np.stack([np.bincount(codes, minlength=k) - ones, ones], axis=2)
    chi = (((obs - exp) ** 2) / exp).sum(axis=(1, 2)); ge += (chi >= chi_obs - 1e-9).sum()
p_bpd = (ge + 1) / (B + 1)
p_ga = stats.kruskal(*[cl.ga_weeks[batch == b] for b in sorted(batch.unique())]).pvalue
log('\n' + tab.to_string(index=False))
log(f'scan-day batches vs BPD: Monte Carlo chi-square P = {p_bpd:.3f} (B = {B}); vs GA: Kruskal P = {p_ga:.3f}; '
    f'scan-day batches explain {100 * eta2(batch):.0f}% of cluster membership (eta^2)')
driver = tab.sort_values('AUC_cluster', ascending=False).iloc[0].variable
log(f'Driver by the pre-specified rule (highest AUC among scan date and GSM order; GSM order had the highest AUC of all earlier variables): {driver}')

pd.DataFrame({'gsm': gsm, 'scan_datetime': SD.dt.strftime('%Y-%m-%d %H:%M').values, 'scan_day': batch.values,
              'cluster': clu.values, 'bpd': cl.y.values}).to_csv(f'{R2}/tables/R2_M8_scandates_py.csv', index=False)
summ = tab.assign(scan_days=batch.nunique(), first_scan=batch.min(), last_scan=batch.max(), P_scanday_vs_BPD=p_bpd, P_scanday_vs_GA=p_ga)
summ.to_csv(f'{R2}/tables/R2_M8_scandate_summary_py.csv', index=False)

# ---- keys
PH = f'{R2}/tables/placeholders_R2.json'; PHL = json.load(open(PH, encoding='utf-8'))
fmt_p = lambda p: f'{p:.1e}' if p < 0.001 else f'{p:.3f}'
s = tab.set_index('variable').loc['scan date (days since first scan)']
PHL['M8.scan_n_days'] = str(batch.nunique())
fd = lambda t: f'{t.day} {t:%B %Y}'
PHL['M8.scan_range'] = f'{fd(pd.Timestamp(batch.min()))} to {fd(pd.Timestamp(batch.max()))}'
PHL['M8.scan_AUC'] = f'{s.AUC_cluster:.2f}'
PHL['M8.scan_eta2_pct'] = f'{100 * eta2(batch):.0f}%'
PHL['M8.scan_rho_order'] = f'{s.rho_with_GSM_order:.2f}'
PHL['M8.scan_vs_BPD_P'] = fmt_p(p_bpd); PHL['M8.scan_vs_GA_P'] = fmt_p(p_ga)
PHL['M8.scan_driver'] = driver
json.dump(PHL, open(PH, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
for k in sorted(x for x in PHL if x.startswith('M8.scan')): log(f'{k} = {PHL[k]}')
