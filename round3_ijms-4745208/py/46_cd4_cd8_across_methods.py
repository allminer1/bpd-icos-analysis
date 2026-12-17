"""Round 3 (ijms-4745208) -- Reviewer 2, comment 2: is the association specific to CD4+ T cells?
GSE220135, day 14. Three independent kinds of estimate are compared:
  DNA methylation (Cho et al. 2023; IDOL, cord-blood reference), xCell (RNA signatures), MuSiC (RNA, neonatal single-cell reference GSE271413; primary variant = 6 leukocyte types, top 100 reference markers per type).
For each: Spearman rho with the methylation estimate (BCa 95% CI), OR per SD for CD4 and for CD8 (Firth; GA + BW + sex),
a joint model with both terms, and the difference between the CD4 and CD8 log-ORs with a stratified bootstrap interval.
A difference whose interval includes 0 means the data do not separate a CD4 from a CD8 effect.
Run: BPD_REV=... python py/46_cd4_cd8_across_methods.py
"""
import os, sys, warnings
import numpy as np, pandas as pd
from scipy import stats
warnings.filterwarnings('ignore')
REV = os.environ.get('BPD_REV', '.'); R3 = f'{REV}/round3_ijms-4745208'
sys.path.insert(0, f'{R3}/py')
from firth import firth, _fit
SEED = 20261217; B = 5000; NB = 2000; COV = ['ga', 'bw100', 'male']
LOG = open(f'{R3}/logs/46_cd4_cd8.log', 'w')
def log(*a):
    s = ' '.join(str(x) for x in a); print(s); LOG.write(s + '\n')
clip = lambda p: np.clip(p, 0.001, 0.999); lgt = lambda p: np.log(clip(p) / (1 - clip(p))); zs = lambda s: (s - s.mean()) / s.std(ddof=1)
T = pd.read_csv(f'{R3}/data/R3_GSE220135_table.csv'); MU = pd.read_csv(f'{R3}/tables/R3_MU1_music_fractions_GSE220135.csv')
T = T.merge(MU.drop(columns=['y']), on='gsm')
T['music_CD4'] = T['CD4 T']; T['music_CD8'] = T['CD8 T']; T['music_T'] = T['CD4 T'] + T['CD8 T']
T['music_lym'] = T[['CD4 T', 'CD8 T', 'B', 'NK']].sum(axis=1)
T['music_T_of_lym'] = T['music_T'] / T['music_lym'].replace(0, np.nan)
for c in ['cd4t', 'cd8t']: T[c] = T[c] / 100
T['meth_T'] = T.cd4t + T.cd8t
P = T.dropna(subset=['cd4t', 'cd8t'] + COV).copy(); A = T.dropna(subset=COV).copy()
log(f'paired n = {len(P)} (BPD {int(P.y.sum())}); RNA-seq with covariates n = {len(A)} (BPD {int(A.y.sum())})')
log('MuSiC estimated fractions, median (IQR) in the 68 libraries: ' + '; '.join(f'{k} {T[k].median():.3f} ({T[k].quantile(.25):.3f}-{T[k].quantile(.75):.3f})'
    for k in ['CD4 T', 'CD8 T', 'B', 'NK', 'Monocyte', 'Neutrophil'] if k in T))
def rho(x, y):
    r = stats.spearmanr(x, y).correlation
    bs = stats.bootstrap((x, y), lambda a, b: stats.spearmanr(a, b).correlation, paired=True, vectorized=False, n_resamples=B, method='BCa', random_state=np.random.default_rng(SEED))
    return r, bs.confidence_interval.low, bs.confidence_interval.high
corr = []
for m, r_, lab in [('cd4t', 'music_CD4', 'MuSiC CD4 T'), ('cd8t', 'music_CD8', 'MuSiC CD8 T'), ('meth_T', 'music_T', 'MuSiC T (CD4 + CD8)'), ('cd4t', 'music_CD8', 'MuSiC CD8 T (cross)'),
                  ('cd8t', 'music_CD4', 'MuSiC CD4 T (cross)'),
                  ('cd4t', 'xcell_CD4', 'xCell CD4+ T-cells'), ('cd8t', 'xcell_CD8', 'xCell CD8+ T-cells')]:
    r, lo, hi = rho(P[m].values, P[r_].values); corr.append(dict(methylation_estimate=m, rna_estimate=lab, n=len(P), spearman_rho=r, ci_lo=lo, ci_hi=hi))
C = pd.DataFrame(corr); log('\nAgreement with the methylation estimates (61 paired infants):'); log(C.round(2).to_string(index=False))
C.to_csv(f'{R3}/tables/R3_MU2_music_vs_methylation.csv', index=False)

def beta2(D, a, b):
    X0 = D[[a, b] + COV].astype(float).values; sd = X0.std(0, ddof=1); X = np.column_stack([np.ones(len(D)), (X0 - X0.mean(0)) / sd])
    bb = _fit(X, D.y.values.astype(float))[0]; return bb[1] / sd[0], bb[2] / sd[1]
def beta1(D, a):
    X0 = D[[a] + COV].astype(float).values; sd = X0.std(0, ddof=1); X = np.column_stack([np.ones(len(D)), (X0 - X0.mean(0)) / sd])
    return _fit(X, D.y.values.astype(float))[0][1] / sd[0]
rows = []
METH = [('DNA methylation', 'cd4t', 'cd8t', True, P, 'paired (n = 61)'), ('xCell', 'xcell_CD4', 'xcell_CD8', False, P, 'paired (n = 61)'), ('xCell', 'xcell_CD4', 'xcell_CD8', False, A, 'RNA-seq (n = 67)'),
        ('MuSiC, neonatal reference', 'music_CD4', 'music_CD8', True, P, 'paired (n = 61)'), ('MuSiC, neonatal reference', 'music_CD4', 'music_CD8', True, A, 'RNA-seq (n = 67)'),
        ('MuSiC, top 25 markers', 'm25: CD4 T', 'm25: CD8 T', True, A, 'RNA-seq (n = 67)'), ('MuSiC, top 50 markers', 'm50: CD4 T', 'm50: CD8 T', True, A, 'RNA-seq (n = 67)'),
        ('MuSiC, top 200 markers', 'm200: CD4 T', 'm200: CD8 T', True, A, 'RNA-seq (n = 67)')]
rng = np.random.default_rng(SEED)
for meth, c4, c8, logit, D, setn in METH:
    D = D.copy(); tr = (lambda v: zs(lgt(v))) if logit else zs
    D['z4'] = tr(D[c4]); D['z8'] = tr(D[c8])
    r4 = firth(D, 'y', ['z4'] + COV)[0].loc['z4']; r8 = firth(D, 'y', ['z8'] + COV)[0].loc['z8']; rj, n, ev, _ = firth(D, 'y', ['z4', 'z8'] + COV)
    i1 = np.where(D.y.values == 1)[0]; i0 = np.where(D.y.values == 0)[0]; ds = []; dj = []
    for _ in range(NB):
        Db = D.iloc[np.r_[rng.choice(i1, len(i1)), rng.choice(i0, len(i0))]].copy(); Db['z4'] = tr(Db[c4]); Db['z8'] = tr(Db[c8])
        try:
            v = beta1(Db, 'z4') - beta1(Db, 'z8'); w = np.subtract(*beta2(Db, 'z4', 'z8'))
            if np.isfinite(v) and abs(v) < 15: ds.append(v)
            if np.isfinite(w) and abs(w) < 15: dj.append(w)
        except Exception: pass
    obs = r4.beta - r8.beta
    rows.append(dict(method=meth, set=setn, n=n, events=ev, zero_or_floor_CD4=int((D[c4] <= 0.001).sum()), zero_or_floor_CD8=int((D[c8] <= 0.001).sum()),
                     OR_CD4=r4.OR, CD4_lo=r4.lo, CD4_hi=r4.hi, P_CD4=r4.P, OR_CD8=r8.OR, CD8_lo=r8.lo, CD8_hi=r8.hi, P_CD8=r8.P,
                     joint_OR_CD4=rj.loc['z4', 'OR'], joint_CD4_lo=rj.loc['z4', 'lo'], joint_CD4_hi=rj.loc['z4', 'hi'], joint_OR_CD8=rj.loc['z8', 'OR'], joint_CD8_lo=rj.loc['z8', 'lo'], joint_CD8_hi=rj.loc['z8', 'hi'],
                     diff_logOR_CD4_minus_CD8=obs, diff_boot_lo=np.percentile(ds, 2.5), diff_boot_hi=np.percentile(ds, 97.5), boot_valid=len(ds),
                     spearman_CD4_CD8=stats.spearmanr(D[c4], D[c8]).correlation))
R = pd.DataFrame(rows); R.to_csv(f'{R3}/tables/R3_MU3_cd4_cd8_by_method.csv', index=False)
log('\nCD4 and CD8 estimates and severe BPD, by method (OR per SD; Firth; GA + BW + sex):')
for _, r in R.iterrows():
    log(f'  {r.method} [{r.set}]: CD4 {r.OR_CD4:.2f} ({r.CD4_lo:.2f}-{r.CD4_hi:.2f}); CD8 {r.OR_CD8:.2f} ({r.CD8_lo:.2f}-{r.CD8_hi:.2f}); joint CD4 {r.joint_OR_CD4:.2f} ({r.joint_CD4_lo:.2f}-{r.joint_CD4_hi:.2f}), '
        f'CD8 {r.joint_OR_CD8:.2f} ({r.joint_CD8_lo:.2f}-{r.joint_CD8_hi:.2f}); log-OR difference CD4 - CD8 {r.diff_logOR_CD4_minus_CD8:+.2f} (bootstrap 95% {r.diff_boot_lo:+.2f} to {r.diff_boot_hi:+.2f}); '
        f'rho(CD4, CD8) {r.spearman_CD4_CD8:.2f}; estimates at zero/floor: CD4 {r.zero_or_floor_CD4}, CD8 {r.zero_or_floor_CD8}')
more = []
for lab, col, logit in [('MuSiC T (CD4 + CD8)', 'music_T', True), ('MuSiC lymphocytes (T + B + NK)', 'music_lym', True), ('MuSiC T / lymphocytes', 'music_T_of_lym', False),
                        ('MuSiC neutrophils', 'Neutrophil', True)]:
    if col not in A: continue
    D = A.dropna(subset=[col]).copy(); D['zz'] = zs(lgt(D[col])) if logit else zs(D[col]); r, n, ev, _ = firth(D, 'y', ['zz'] + COV)
    more.append(dict(estimate=lab, n=n, events=ev, OR=r.loc['zz', 'OR'], lo=r.loc['zz', 'lo'], hi=r.loc['zz', 'hi'], P=r.loc['zz', 'P']))
Mo = pd.DataFrame(more); Mo.to_csv(f'{R3}/tables/R3_MU4_music_other_OR.csv', index=False); log('\nOther MuSiC-based estimates (n = 67):'); log(Mo.round(3).to_string(index=False))
LOG.close()
