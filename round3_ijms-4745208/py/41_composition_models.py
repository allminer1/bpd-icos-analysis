"""Round 3 (ijms-4745208) -- Reviewer 2, comments 1-3; Reviewer 1, comment 2; Reviewer 3, comment 2.
GSE220135, postnatal day 14. All models: Firth logistic regression, profile penalised-likelihood 95% CI and LR P,
covariates GA (weeks), birth weight (per 100 g) and sex, unless stated. Exposures: logit of the proportion
(truncated to [0.001, 0.999], as in round 2), standardised within the analysed infants.

 C1  cell-proportion models in (a) the 61 infants with paired RNA-seq (GEO values, as in the submitted manuscript) and
     (b) all 93 infants with a day-14 methylation array (Cho et al. 2023, Additional file 1, Table S1)
 C2  infection at day 14 (available for 91 of the 93) as an added covariate
 C3  module score with and without composition covariates, ordinary and Firth logistic, same 61 infants
 C4  RNA-based scores (MCP-counter, xCell, pan-T marker score) vs methylation estimates: Spearman rho with BCa 95% CI
     (infants resampled, B = 5000) and adjusted OR per SD
 C5  bulk expression of the nine genes and module: difference BPD vs no BPD in SD units, adjusted for GA + BW + sex and,
     in turn, for methylation T-cell proportion (one-step model, with 95% CI and BH q across the nine genes)
Inputs: data/Cho2023_SciRep_MOESM1_TableS1-S13.xlsx, data/R3_GSE220135_table.csv (from R/40).
Run: BPD_REV=/path/to/revision_ijms python py/41_composition_models.py
"""
import os, sys, warnings
import numpy as np, pandas as pd
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
warnings.filterwarnings('ignore')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)) if '__file__' in globals() else '.')
REV = os.environ.get('BPD_REV', '.'); R3 = f'{REV}/round3_ijms-4745208'
sys.path.insert(0, f'{R3}/py')
from firth import firth, ml_logit
SEED = 20261217; B = 5000
LOG = open(f'{R3}/logs/41_composition_models.log', 'w')
def log(*a):
    s = ' '.join(str(x) for x in a); print(s); LOG.write(s + '\n')
clip = lambda p: np.clip(p, 0.001, 0.999)
lgt = lambda p: np.log(clip(p) / (1 - clip(p)))
zs = lambda s: (s - s.mean()) / s.std(ddof=1)
COV = ['ga', 'bw100', 'male']
G9 = ['HOOK1', 'KLF12', 'PRKCH', 'RASGRP1', 'GCNT4', 'TOX', 'CD28', 'ICOS', 'CD96']

# ------------------------------------------------------------------ data: paired set (GEO) and all methylation arrays (Cho Table S1)
T = pd.read_csv(f'{R3}/data/R3_GSE220135_table.csv')
P = T.dropna(subset=['cd4t', 'cd8t'] + COV).copy()
for c in ['b', 'cd4t', 'cd8t', 'nk', 'gran', 'mono', 'nrbc']: P[c] = P[c] / 100
raw = pd.read_excel(f'{R3}/data/Cho2023_SciRep_MOESM1_TableS1-S13.xlsx', sheet_name='Table S1-Demographics', header=None)
s1 = raw.iloc[2:, [0, 1, 2, 3, 4, 5, 6, 27, 28, 29, 30, 31, 32, 33, 34, 35, 41]].copy()
s1.columns = ['patient', 'disease', 'time', 'sample_id', 'sex', 'ga', 'bw', 'b', 'cd4t', 'cd8t', 'nk', 'gran', 'mono', 'nrbc', 'meth', 'rnaseq', 'inf_day14']
s1[['patient', 'disease']] = s1[['patient', 'disease']].ffill()          # merged cells: patient ID and disease are given once per infant
C = s1[s1.time.astype(str).str.strip() == 'Day 14'].copy()
for c in ['ga', 'bw', 'b', 'cd4t', 'cd8t', 'nk', 'gran', 'mono', 'nrbc', 'inf_day14']: C[c] = pd.to_numeric(C[c], errors='coerce')
C['y'] = (C.disease.astype(str).str.strip() == 'BPD').astype(int); C['male'] = (C.sex == 'M').astype(float); C['bw100'] = C.bw / 100
bad = C[C.apply(lambda r: str(r['patient']) not in str(r['sample_id']), axis=1)]
log(f'Cho Table S1, day 14: {len(C)} records; methylation array: {(C.meth=="yes").sum()}; RNA-seq: {(C.rnaseq=="yes").sum()}')
log(f'  NOTE: the "Sample ID" column of Table S1 does not match the patient ID in {len(bad)} day-14 rows '
    f'({", ".join(bad.patient + " listed as " + bad.sample_id)}); patient ID + Disease columns are used (they agree with GEO).')
M = C[(C.meth == 'yes') & C.cd4t.notna()].dropna(subset=COV).copy()
log(f'  analysis set (b): n = {len(M)}, BPD {int(M.y.sum())}; of these with RNA-seq {int((M.rnaseq=="yes").sum())} (BPD {int(M.y[M.rnaseq=="yes"].sum())}); '
    f'without RNA-seq {int((M.rnaseq!="yes").sum())} (BPD {int(M.y[M.rnaseq!="yes"].sum())})')
# agreement GEO vs Table S1 in the paired infants
chk = P.merge(M[['patient', 'cd4t', 'cd8t', 'gran', 'ga', 'y']], on='patient', suffixes=('', '_cho'))
dd = (chk[['cd4t', 'cd8t', 'gran']].values - chk[['cd4t_cho', 'cd8t_cho', 'gran_cho']].values)
log(f'  paired infants matched by patient ID: {len(chk)}; |GEO - Table S1| > 0.001 (proportion) in '
    f'{int((np.abs(dd) > 0.001).any(axis=1).sum())} infant(s): {", ".join(chk.patient[(np.abs(dd) > 0.001).any(axis=1)])}; outcome agrees in {int((chk.y == chk.y_cho).sum())}/{len(chk)}')

def derive(D):
    D = D.copy()
    D['T'] = D.cd4t + D.cd8t; D['lym'] = D.cd4t + D.cd8t + D.b + D.nk; D['nuc'] = 1 - D.nrbc
    D['T_of_nuc'] = D['T'] / D.nuc; D['T_of_lym'] = D['T'] / D.lym; D['lym_of_nuc'] = D.lym / D.nuc; D['gran_of_nuc'] = D.gran / D.nuc
    D['nonT_lym'] = D.b + D.nk
    for k in ['T', 'cd4t', 'cd8t', 'T_of_nuc', 'T_of_lym', 'lym', 'lym_of_nuc', 'nonT_lym', 'gran', 'gran_of_nuc', 'nrbc', 'mono']:
        D['z_' + k] = zs(lgt(D[k]))
    D['zraw_T_of_lym'] = zs(D.T_of_lym)                                  # untransformed share, per SD (Reviewer 2's scale)
    D['z_lr_T_gran'] = zs(np.log(clip(D['T']) / clip(D.gran)))           # log ratio T : granulocytes
    D['z_lr_lym_gran'] = zs(np.log(clip(D.lym) / clip(D.gran)))
    return D
P = derive(P); M = derive(M)
LAB = {'z_T': 'T cells (CD4 + CD8) [primary]', 'z_cd4t': 'CD4+ T cells', 'z_cd8t': 'CD8+ T cells', 'z_T_of_nuc': 'T cells / nucleated leukocytes (nRBC removed)',
       'z_T_of_lym': 'T cells / lymphocytes (logit)', 'zraw_T_of_lym': 'T cells / lymphocytes (untransformed share)', 'z_lym': 'All lymphocytes (T + B + NK)',
       'z_lym_of_nuc': 'Lymphocytes / nucleated leukocytes', 'z_nonT_lym': 'Non-T lymphocytes (B + NK)', 'z_gran': 'Granulocytes',
       'z_gran_of_nuc': 'Granulocytes / nucleated leukocytes', 'z_nrbc': 'Nucleated red cells', 'z_mono': 'Monocytes',
       'z_lr_T_gran': 'log(T cells / granulocytes)', 'z_lr_lym_gran': 'log(lymphocytes / granulocytes)'}
rows = []
def add(table, setname, D, model, terms, term, method='Firth'):
    if method == 'Firth': r, n, ev, _ = firth(D, 'y', terms)
    else: r, n, ev = ml_logit(D, 'y', terms)
    x = r.loc[term]; rows.append(dict(table=table, set=setname, model=model, term=term, method=method, n=n, events=ev, OR=x.OR, lo=x.lo, hi=x.hi, P=x.P)); return x

log('\n== C1. Cell proportions and severe BPD (OR per SD, adjusted for GA + BW + sex) ==')
for setname, D in [('paired RNA-seq + methylation (n = 61)', P), ('all with methylation array (n = 93)', M)]:
    for k, lab in LAB.items(): add('C1', setname, D, lab, [k] + COV, k)
    add('C1', setname, D, 'T cells, unadjusted', ['z_T'], 'z_T')
    add('C1', setname, D, 'T cells + granulocytes (T term)', ['z_T', 'z_gran'] + COV, 'z_T')
    add('C1', setname, D, 'T cells + nucleated red cells (T term)', ['z_T', 'z_nrbc'] + COV, 'z_T')
    add('C1', setname, D, 'T cells + non-T lymphocytes (T term)', ['z_T', 'z_nonT_lym'] + COV, 'z_T')
    add('C1', setname, D, 'T cells + non-T lymphocytes (non-T term)', ['z_T', 'z_nonT_lym'] + COV, 'z_nonT_lym')
    q = lambda s: f'{100*s.median():.1f} ({100*s.quantile(.25):.1f}-{100*s.quantile(.75):.1f})'
    for g, lab in [(1, 'BPD'), (0, 'no BPD')]:
        s = D[D.y == g]
        log(f'  [{setname}] {lab} n = {len(s)}: T % {q(s["T"])}; lymphocytes % {q(s.lym)}; T share of lymphocytes % {q(s.T_of_lym)}; '
            f'granulocytes % {q(s.gran)}; nRBC % {q(s.nrbc)}; nRBC > 10% in {int((s.nrbc > 0.10).sum())}')
    log(f'  [{setname}] CD8 estimate at or below the truncation bound (0.1%) in {int((D.cd8t <= 0.001).sum())} infants; CD4 in {int((D.cd4t <= 0.001).sum())}')

log('\n== C2. Infection at day 14 (Cho Table S1) ==')
I = derive(M.dropna(subset=['inf_day14']))
log(f'  infection status available: n = {len(I)} (BPD {int(I.y.sum())}); infected {int(I.inf_day14.sum())} (BPD among infected {int(I.y[I.inf_day14==1].sum())})')
add('C2', f'infection status available (n = {len(I)})', I, 'T cells, same infants, no infection term', ['z_T'] + COV, 'z_T')
add('C2', f'infection status available (n = {len(I)})', I, 'T cells + infection at day 14 (T term)', ['z_T', 'inf_day14'] + COV, 'z_T')
add('C2', f'infection status available (n = {len(I)})', I, 'T cells + infection at day 14 (infection term)', ['z_T', 'inf_day14'] + COV, 'inf_day14')
N = derive(I[I.inf_day14 == 0]); add('C2', f'not infected at day 14 (n = {len(N)})', N, 'T cells, infants without infection', ['z_T'] + COV, 'z_T')

log('\n== C3. Module score with and without composition, same 61 infants ==')
P['module_z'] = zs(P.module); P['module_68'] = P.module                 # module as defined (SD 1 in the 68); module_z re-standardised in the 61
P['lT'] = lgt(P['T']); P['lGran'] = lgt(P.gran)
for meth in ['ML', 'Firth']:
    add('C3', 'paired (n = 61)', P, 'Module + GA + BW + sex', ['module_68'] + COV, 'module_68', meth)
    add('C3', 'paired (n = 61)', P, 'Module + GA + BW + sex + T cells', ['module_68', 'z_T'] + COV, 'module_68', meth)
    add('C3', 'paired (n = 61)', P, 'Module + GA + BW + sex + T cells (T term)', ['module_68', 'z_T'] + COV, 'z_T', meth)
    add('C3', 'paired (n = 61)', P, 'Module + GA + BW + sex + T cells + granulocytes', ['module_68', 'lT', 'lGran'] + COV, 'module_68', meth)
A67 = T.dropna(subset=COV).copy(); A67['module_68'] = A67.module
for meth in ['ML', 'Firth']:
    add('C3', 'all RNA-seq (n = 68)', T.assign(module_68=T.module), 'Module, unadjusted', ['module_68'], 'module_68', meth)
    add('C3', 'RNA-seq with covariates (n = 67)', A67, 'Module + GA + BW + sex', ['module_68'] + COV, 'module_68', meth)
r = stats.spearmanr(P.module, P['T']); log(f'  Spearman module vs T-cell proportion: rho = {r.correlation:.2f}')
X = sm.add_constant(P[['module_68', 'z_T'] + COV].astype(float))
vif = {c: 1 / (1 - sm.OLS(X[c], X.drop(columns=c)).fit().rsquared) for c in ['module_68', 'z_T']}
log(f'  variance inflation factors in the joint model: module {vif["module_68"]:.2f}, T-cell proportion {vif["z_T"]:.2f}')
# bootstrap of the change in the module log-OR when the T-cell proportion is added (description of its uncertainty, not a mediation estimate)
rng = np.random.default_rng(SEED); ch = []
idx1 = np.where(P.y.values == 1)[0]; idx0 = np.where(P.y.values == 0)[0]
from firth import _fit
def beta_module(Db, terms):                                             # point estimate only (no profile CI): fast enough for resampling
    X0 = Db[terms].astype(float).values; sd_ = X0.std(0, ddof=1)
    X = np.column_stack([np.ones(len(Db)), (X0 - X0.mean(0)) / sd_]); return _fit(X, Db.y.values.astype(float))[0][1] / sd_[0]
b_obs0 = beta_module(P, ['module_68'] + COV); b_obs1 = beta_module(P, ['module_68', 'z_T'] + COV)
for _ in range(2000):
    bi = np.r_[rng.choice(idx1, len(idx1)), rng.choice(idx0, len(idx0))]; Db = P.iloc[bi].copy(); Db['z_T'] = zs(lgt(Db['T']))
    try: ch.append((beta_module(Db, ['module_68'] + COV), beta_module(Db, ['module_68', 'z_T'] + COV)))
    except Exception: pass
ch = np.array(ch); ch = ch[np.isfinite(ch).all(axis=1) & (np.abs(ch) < 15).all(axis=1)]; d = ch[:, 1] - ch[:, 0]
log(f'  module log-OR without / with T-cell proportion: {b_obs0:+.3f} / {b_obs1:+.3f} (change {b_obs1 - b_obs0:+.3f}; {100 * (1 - b_obs1 / b_obs0):.0f}% of the log-OR)')
log(f'  stratified bootstrap of that change ({len(ch)} valid of 2000 resamples): median {np.median(d):+.2f}, 2.5-97.5 percentiles {np.percentile(d, 2.5):+.2f} to {np.percentile(d, 97.5):+.2f}; '
    f'attenuation toward the null in {100 * np.mean(d > 0):.0f}% of resamples. This describes the uncertainty of the attenuation; it is not a mediation estimate.')
pd.DataFrame(ch, columns=['beta_module_without_T', 'beta_module_with_T']).to_csv(f'{R3}/tables/R3_C3_bootstrap_module_logOR.csv', index=False)

log('\n== C4. RNA-based scores vs methylation estimates (61 paired infants) ==')
pairs = [('T', 'mcp_T', 'MCP-counter T cells'), ('T', 'panT_rna', 'pan-T marker score'), ('T', 'module', 'nine-gene module'),
         ('cd8t', 'mcp_CD8', 'MCP-counter CD8 T cells'), ('cd8t', 'xcell_CD8', 'xCell CD8+ T-cells'), ('cd8t', 'xcell_CD8naive', 'xCell CD8+ naive T-cells'),
         ('cd4t', 'xcell_CD4', 'xCell CD4+ T-cells'), ('cd4t', 'xcell_CD4naive', 'xCell CD4+ naive T-cells'),
         ('cd4t', 'xcell_CD8', 'xCell CD8+ T-cells (cross)'), ('cd8t', 'xcell_CD4', 'xCell CD4+ T-cells (cross)'), ('cd4t', 'mcp_CD8', 'MCP-counter CD8 T cells (cross)'),
         ('gran', 'mcp_neut', 'MCP-counter neutrophils'), ('gran', 'xcell_neut', 'xCell neutrophils'), ('b', 'mcp_B', 'MCP-counter B lineage'),
         ('nk', 'mcp_NK', 'MCP-counter NK cells'), ('mono', 'mcp_mono', 'MCP-counter monocytic lineage'), ('nrbc', 'xcell_ery', 'xCell erythrocytes')]
c4 = []
for mcol, rcol, lab in pairs:
    x = P[mcol].values; yv = P[rcol].values
    rho = stats.spearmanr(x, yv).correlation
    bs = stats.bootstrap((x, yv), lambda a, b: stats.spearmanr(a, b).correlation, paired=True, vectorized=False, n_resamples=B, method='BCa',
                         random_state=np.random.default_rng(SEED))
    c4.append(dict(methylation_estimate=mcol, rna_score=lab, n=len(P), spearman_rho=rho, ci_lo=bs.confidence_interval.low, ci_hi=bs.confidence_interval.high))
C4 = pd.DataFrame(c4); log(C4.round(2).to_string(index=False))
log('\n   adjusted OR per SD of each RNA score (Firth; GA + BW + sex):')
for rcol, lab in [('mcp_T', 'MCP-counter T cells'), ('mcp_CD8', 'MCP-counter CD8 T cells'), ('xcell_CD4', 'xCell CD4+ T-cells'), ('xcell_CD4naive', 'xCell CD4+ naive T-cells'),
                  ('xcell_CD8', 'xCell CD8+ T-cells'), ('xcell_CD8naive', 'xCell CD8+ naive T-cells'), ('panT_rna', 'pan-T marker score'), ('module', 'nine-gene module'),
                  ('mcp_neut', 'MCP-counter neutrophils'), ('xcell_neut', 'xCell neutrophils')]:
    for setname, D in [('paired (n = 61)', P), ('RNA-seq with covariates (n = 67)', A67)]:
        D = D.copy(); D['zs'] = zs(D[rcol]); add('C4', setname, D, lab, ['zs'] + COV, 'zs')
for k, lab in [('z_T', 'methylation T cells'), ('z_cd4t', 'methylation CD4+ T cells'), ('z_cd8t', 'methylation CD8+ T cells')]:
    add('C4', 'paired (n = 61)', P, lab, [k] + COV, k)

log('\n== C5. Bulk expression of the nine genes, BPD vs no BPD (SD units), 61 paired infants ==')
c5 = []
for g in G9 + ['module']:
    P['gz'] = zs(P[g])
    for lab, extra in [('GA + BW + sex', []), ('+ methylation T-cell proportion', ['lT']), ('+ methylation T-cell and granulocyte proportions', ['lT', 'lGran'])]:
        f = sm.OLS(P.gz, sm.add_constant(P[['y'] + COV + extra].astype(float))).fit(); ci = f.conf_int().loc['y']
        c5.append(dict(gene=g, model=lab, n=len(P), diff_SD=f.params['y'], ci_lo=ci[0], ci_hi=ci[1], P=f.pvalues['y']))
C5 = pd.DataFrame(c5)
C5['q_BH_9'] = np.nan
for lab in C5.model.unique():
    k = (C5.model == lab) & (C5.gene != 'module'); C5.loc[k, 'q_BH_9'] = multipletests(C5.loc[k, 'P'], method='fdr_bh')[1]
log(C5.round(3).to_string(index=False))

R = pd.DataFrame(rows)
R.to_csv(f'{R3}/tables/R3_C_firth_models.csv', index=False); C4.to_csv(f'{R3}/tables/R3_C4_rna_vs_methylation_spearman.csv', index=False)
C5.to_csv(f'{R3}/tables/R3_C5_bulk_expression_adjusted.csv', index=False)
M[['patient', 'y', 'ga', 'bw100', 'male', 'rnaseq', 'inf_day14', 'b', 'cd4t', 'cd8t', 'nk', 'gran', 'mono', 'nrbc', 'T', 'lym', 'T_of_lym']].to_csv(f'{R3}/tables/R3_C_analysis_set_93.csv', index=False)
log('\nAll models:\n' + R.assign(OR=R.OR.round(3), lo=R.lo.round(3), hi=R.hi.round(3), P=R.P.map(lambda v: f'{v:.4f}')).to_string(index=False))
LOG.close()
