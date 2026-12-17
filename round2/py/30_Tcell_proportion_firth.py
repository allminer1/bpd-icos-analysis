"""T-cell proportion and BPD in GSE220135 (day 14) -- co-author's specification, Nov 2026.
Pre-specified (by the co-author, before running):
 1. T = (CD4T% + CD8T%)/100 per infant (DNA-methylation-derived, IDOL / FlowSorted.CordBloodCombined, Cho et al. 2023).
 2. zT = scale(qlogis(T)).
 3. Firth logistic regression: BPD ~ zT + GA + birth weight + sex.
 4. Rule: OR(zT) < 1 with 95% CI excluding 1 -> lower T-cell proportion in BPD after adjustment.
 5. Nine-gene module: BPD ~ module + GA + BW + sex vs the same + zT; change in the module log-OR.
CIs and P values are profile penalized likelihood (as in R logistf). Implementation validated against logistf output
from R/22_M2_composition.R (tables/R2_M2_genes_module_composition.csv).
Usage: python py/30_Tcell_proportion_firth.py"""
import gzip, os, json, warnings
import numpy as np, pandas as pd, rdata
from scipy import optimize, stats
warnings.filterwarnings('ignore')
REV = os.environ.get('BPD_REV', '.'); R2 = f'{REV}/round2'; OUT = f'{R2}/R3_Tcell'
SM = f'{REV}/validation/gse220135/sm.txt.gz'
LOG = open(f'{OUT}/30_Tcell_firth.log', 'w')
def log(*a):
    s = ' '.join(str(x) for x in a); print(s); LOG.write(s + '\n')

# ------------------------------------------------------------ Firth logistic regression
def _fit(X, y, fixed=None, b0=None, maxit=200, tol=1e-9):
    n, k = X.shape; b = np.zeros(k) if b0 is None else b0.copy()
    free = np.ones(k, bool)
    if fixed is not None: j, v = fixed; b[j] = v; free[j] = False
    def pll(b):
        eta = X @ b; p = 1 / (1 + np.exp(-eta)); W = p * (1 - p)
        sign, ld = np.linalg.slogdet((X * W[:, None]).T @ X)
        return np.sum(y * eta - np.logaddexp(0, eta)) + 0.5 * ld
    cur = pll(b)
    for _ in range(maxit):
        eta = X @ b; p = 1 / (1 + np.exp(-eta)); W = p * (1 - p)
        I = (X * W[:, None]).T @ X; Ii = np.linalg.inv(I)
        h = W * np.einsum('ij,jk,ik->i', X, Ii, X)
        U = X.T @ (y - p + h * (0.5 - p))
        Iff = I[np.ix_(free, free)]; d = np.zeros(k); d[free] = np.linalg.solve(Iff, U[free])
        mx = np.abs(d).max()
        if mx > 5: d *= 5 / mx
        step = 1.0
        while True:
            nb = b + step * d; new = pll(nb)
            if new >= cur - 1e-12 or step < 1e-8: break
            step /= 2
        b, old, cur = nb, cur, new
        if np.abs(step * d).max() < tol: break
    return b, cur, Ii
def firth(D, yname, terms):
    d = D.dropna(subset=[yname] + terms)
    X = np.column_stack([np.ones(len(d))] + [d[t].values.astype(float) for t in terms]); y = d[yname].values.astype(float)
    b, pl, Ii = _fit(X, y); se = np.sqrt(np.diag(Ii)); crit = stats.chi2.ppf(0.95, 1)
    res = {}
    for j, t in enumerate(terms, 1):
        prof = lambda v: 2 * (pl - _fit(X, y, fixed=(j, v), b0=b)[1]) - crit
        def edge(sgn):
            k = 1.0
            while prof(b[j] + sgn * k * se[j]) < 0 and k < 12: k *= 1.5
            return b[j] + sgn * k * se[j]
        lo = optimize.brentq(prof, edge(-1), b[j]); hi = optimize.brentq(prof, b[j], edge(1))
        chi = 2 * (pl - _fit(X, y, fixed=(j, 0.0), b0=b)[1])
        res[t] = dict(beta=b[j], OR=np.exp(b[j]), lo=np.exp(lo), hi=np.exp(hi), P=stats.chi2.sf(chi, 1))
    return res, len(d), int(y.sum()), pl
def ml(D, yname, terms):
    import statsmodels.api as sm
    d = D.dropna(subset=[yname] + terms); X = sm.add_constant(d[terms].astype(float))
    f = sm.Logit(d[yname].astype(float), X).fit(disp=0); ci = f.conf_int()
    return {t: dict(beta=f.params[t], OR=np.exp(f.params[t]), lo=np.exp(ci.loc[t, 0]), hi=np.exp(ci.loc[t, 1]), P=f.pvalues[t]) for t in terms}, f

# ------------------------------------------------------------ data
L = gzip.open(SM, 'rt').read().split('\n')
row = lambda tag: [x.strip('"') for x in next(l for l in L if l.startswith(tag)).split('\t')[1:]]
gsm = row('!Sample_geo_accession'); ch = [[x.strip('"') for x in l.split('\t')[1:]] for l in L if l.startswith('!Sample_characteristics_ch1')]
recs = []
for i, g in enumerate(gsm):
    kv = {}
    for c in ch:
        x = c[i]
        if x: kv[x.rsplit(':', 1)[0].strip().lower()] = x.rsplit(':', 1)[1].strip()
    recs.append(dict(gsm=g, time=kv.get('variable-time'), bpd=kv.get('variable-disease'),
                     **{k: float(kv[f].rstrip('%')) if kv.get(f) not in (None, '', 'NA') and kv[f].rstrip('%').replace('.', '', 1).isdigit() else np.nan
                        for k, f in [('cd4t', 'covariate: cd4t_%'), ('cd8t', 'covariate: cd8t_%'), ('b', 'covariate-b cell%'), ('nk', 'covariate: nk_%'),
                                     ('gran', 'covariate: granulocyte_%'), ('mono', 'covariate: monocyte_%'), ('nrbc', 'covariate: nrbc_%')]}))
M = pd.DataFrame(recs)
for c in ['cd4t', 'cd8t', 'b', 'nk', 'gran', 'mono', 'nrbc']:
    M[c] = pd.to_numeric(M[c], errors='coerce')
M = M[M.time == 'Day14'].set_index('gsm')
D = rdata.read_rds(f'{R2}/data/phase1_results.rds')['D22'].copy(); D.index = D.index.astype(str)
D = D.join(M, how='left'); assert ((D.bpd == 'BPD').astype(int) == D.y).all()
D['T'] = (D.cd4t + D.cd8t) / 100
log(f'GSE220135 day 14: n = {len(D)} (BPD {int(D.y.sum())}); methylation proportions available for {D["T"].notna().sum()} '
    f'(BPD {int(D.y[D["T"].notna()].sum())}); complete for the primary model: {D.dropna(subset=["T","ga","bw100","male"]).shape[0]}')
log(f'T-cell proportion (CD4T + CD8T): range {100*D["T"].min():.2f}-{100*D["T"].max():.2f}%; CD8T = 0 in {(D.cd8t==0).sum()} infants; '
    f'T = 0 in {(D["T"]==0).sum()}')
clip = lambda p: np.clip(p, 0.001, 0.999)
lz = lambda s: (np.log(clip(s) / (1 - clip(s))) - np.log(clip(s) / (1 - clip(s))).mean()) / np.log(clip(s) / (1 - clip(s))).std(ddof=1)
A = D.dropna(subset=['T', 'ga', 'bw100', 'male']).copy()        # analysis set: scale() within the analysed infants
A['zT'] = lz(A['T']); A['zCD4'] = lz(A.cd4t / 100); A['zCD8'] = lz(A.cd8t / 100)
A['zT_leuk'] = lz(A['T'] / (1 - A.nrbc / 100)); A['zGran'] = lz(A.gran / 100)
A['T10'] = A['T'] * 10    # per 10 percentage points
A['zLymph'] = lz((A.cd4t + A.cd8t + A.b + A.nk) / 100)
cov = ['ga', 'bw100', 'male']
q = lambda s: f'{s.median():.1f} ({s.quantile(.25):.1f}-{s.quantile(.75):.1f})'
log('\nDescriptives in the analysis set (median, IQR):')
for g, lab in [(1, 'BPD'), (0, 'no BPD')]:
    s = A[A.y == g]; log(f'  {lab} (n = {len(s)}): T-cell % {q(100*s["T"])}; CD4T % {q(s.cd4t)}; CD8T % {q(s.cd8t)}; granulocyte % {q(s.gran)}; GA {q(s.ga)} wk')
log(f'  Mann-Whitney T-cell %, BPD vs no BPD: P = {stats.mannwhitneyu(A["T"][A.y==1], A["T"][A.y==0]).pvalue:.4f}')
r = stats.spearmanr(A.ga, A['T']); log(f'  Spearman T-cell % vs GA: rho = {r.correlation:.2f} (P = {r.pvalue:.2g}); vs birth weight: rho = {stats.spearmanr(A.bw100, A["T"]).correlation:.2f}')

# ------------------------------------------------------------ validation of the Firth implementation against R logistf
ref = pd.read_csv(f'{R2}/tables/R2_M2_genes_module_composition.csv')
D['lT'] = np.log(clip(D['T']) / (1 - clip(D['T']))); D['lGran'] = np.log(clip(D.gran / 100) / (1 - clip(D.gran / 100)))
chk = [('GA + BW + sex', D, ['module'] + cov), ('GA + BW + sex (n with methylation data)', D.dropna(subset=['lT', 'lGran']), ['module'] + cov),
       ('+ methylation T and granulocyte % (logit)', D, ['module'] + cov + ['lT', 'lGran'])]
log('\nValidation against R logistf (module term):')
for lab, dd, tt in chk:
    rr = firth(dd, 'y', tt)[0]['module']; rf = ref[(ref.cohort == 'GSE220135') & (ref.model == lab) & (ref.term == 'module')].iloc[0]
    log(f'  {lab}: Python OR {rr["OR"]:.4f}, P {rr["P"]:.4f} | R OR {rf.Firth_OR:.4f}, P {rf.Firth_P:.4f}')

# ------------------------------------------------------------ steps 3-4: primary model
rows = []
def add(model, terms, term, data=A, method='Firth'):
    if method == 'Firth': rr, n, ev, _ = firth(data, 'y', terms); r = rr[term]
    else: r = ml(data, 'y', terms)[0][term]; n = len(data.dropna(subset=terms)); ev = int(data.dropna(subset=terms).y.sum())
    rows.append(dict(model=model, term=term, method=method, n=n, events=ev, OR=r['OR'], lo=r['lo'], hi=r['hi'], P=r['P'])); return r
p = add('Primary: zT + GA + BW + sex', ['zT'] + cov, 'zT')
log(f'\nPRIMARY (Firth): OR per SD of logit T-cell proportion = {p["OR"]:.2f} (95% CI {p["lo"]:.2f}-{p["hi"]:.2f}); P = {p["P"]:.4f}; '
    f'n = {rows[-1]["n"]}, events = {rows[-1]["events"]}, events per parameter = {rows[-1]["events"]/4:.1f}')
rule = p['OR'] < 1 and p['hi'] < 1
log(f'Pre-specified rule (OR < 1 and CI excluding 1): {"MET" if rule else "NOT MET"}')
add('Unadjusted: zT only', ['zT'], 'zT')
add('zT + GA only', ['zT', 'ga'], 'zT')
add('Primary model, ordinary ML logistic', ['zT'] + cov, 'zT', method='ML')
add('Untransformed T-cell % (per 10 percentage points)', ['T10'] + cov, 'T10')
add('CD4T only (logit, z)', ['zCD4'] + cov, 'zCD4')
add('CD8T only (logit, z)', ['zCD8'] + cov, 'zCD8')
add('T-cell share of leukocytes (nRBC removed)', ['zT_leuk'] + cov, 'zT_leuk')
add('All lymphocytes (CD4T+CD8T+B+NK)', ['zLymph'] + cov, 'zLymph')
add('Granulocyte proportion (logit, z)', ['zGran'] + cov, 'zGran')
add('zT + granulocyte proportion', ['zT', 'zGran'] + cov, 'zT')
# influence: leave one infant out
loo = [firth(A.drop(i), 'y', ['zT'] + cov)[0]['zT'] for i in A.index]
lo_or = min(r['OR'] for r in loo); hi_or = max(r['OR'] for r in loo); n_sig = sum(r['hi'] < 1 for r in loo)
log(f'Leave-one-out (n = {len(A)} refits): OR range {lo_or:.2f}-{hi_or:.2f}; CI excludes 1 in {n_sig} of {len(A)} refits')

# ------------------------------------------------------------ step 5: module with and without T-cell proportion
m0 = add('Module + GA + BW + sex (same infants)', ['module'] + cov, 'module')
m1 = add('Module + GA + BW + sex + zT', ['module', 'zT'] + cov, 'module')
t1 = add('zT in the model with the module', ['module', 'zT'] + cov, 'zT')
_, _, _, pl0 = firth(A, 'y', ['module'] + cov); _, _, _, pl1 = firth(A, 'y', ['module', 'zT'] + cov)
att = 100 * (1 - np.log(m1['OR']) / np.log(m0['OR']))
log(f'\nSTEP 5: module OR per SD {m0["OR"]:.2f} ({m0["lo"]:.2f}-{m0["hi"]:.2f}; P = {m0["P"]:.4f}) -> {m1["OR"]:.2f} '
    f'({m1["lo"]:.2f}-{m1["hi"]:.2f}; P = {m1["P"]:.4f}) after adding zT; log-OR reduced by {att:.0f}%. '
    f'zT in the joint model: OR {t1["OR"]:.2f} ({t1["lo"]:.2f}-{t1["hi"]:.2f}; P = {t1["P"]:.3f})')
lr = stats.chi2.sf(2 * (pl1 - pl0), 1)
log(f'Penalized LR test for adding zT to the module model: chi2 = {2*(pl1-pl0):.2f}, P = {lr:.3f}')
rm = stats.spearmanr(A.module, A['T']); log(f'Spearman module vs T-cell %: rho = {rm.correlation:.2f} (P = {rm.pvalue:.2g})')
import statsmodels.api as sm
f0 = sm.OLS(A.module, sm.add_constant(A[cov].astype(float))).fit(); f1 = sm.OLS(A.module, sm.add_constant(A[['zT'] + cov].astype(float))).fit()
log(f'Module variance explained by GA + BW + sex: R2 = {f0.rsquared:.2f}; adding zT: R2 = {f1.rsquared:.2f} (partial R2 of zT = {(f1.rsquared-f0.rsquared)/(1-f0.rsquared):.2f})')

T = pd.DataFrame(rows)
T.to_csv(f'{OUT}/R3_Tcell_firth_results.csv', index=False)
log('\nAll models:\n' + T.assign(OR=T.OR.round(2), lo=T.lo.round(2), hi=T.hi.round(2), P=T.P.map(lambda v: f'{v:.4f}')).to_string(index=False))
A[['y', 'ga', 'bw100', 'male', 'cd4t', 'cd8t', 'gran', 'nrbc', 'T', 'zT', 'module']].to_csv(f'{OUT}/R3_Tcell_analysis_set.csv')

# ------------------------------------------------------------ added checks (not in the co-author's specification)
log('\nAdditional checks (post hoc, not pre-specified):')
lo_ga, hi_ga = A.ga[A.y == 0].min(), A.ga[A.y == 1].max()
C = A[(A.ga >= lo_ga) & (A.ga <= hi_ga)].copy(); C['zT'] = lz(C['T'])
log(f'  GA range BPD {A.ga[A.y==1].min():.1f}-{A.ga[A.y==1].max():.1f}, no BPD {A.ga[A.y==0].min():.1f}-{A.ga[A.y==0].max():.1f} weeks')
add(f'GA common-support subset ({lo_ga:.1f}-{hi_ga:.1f} wk)', ['zT'] + cov, 'zT', data=C)
A['ga2'] = (A.ga - A.ga.mean()) ** 2
add('Quadratic GA', ['zT', 'ga', 'ga2', 'bw100', 'male'], 'zT')
for k in ['Quadratic GA', f'GA common-support subset ({lo_ga:.1f}-{hi_ga:.1f} wk)']:
    r = [x for x in rows if x['model'] == k][0]; log(f'  {k}: OR {r["OR"]:.2f} ({r["lo"]:.2f}-{r["hi"]:.2f}); P = {r["P"]:.4f}; n = {r["n"]}, events = {r["events"]}')
miss = D[D['T'].isna()]; log(f'  Infants without methylation proportions: {len(miss)} (BPD {int(miss.y.sum())})')
pd.DataFrame(rows).to_csv(f'{OUT}/R3_Tcell_firth_results.csv', index=False)
