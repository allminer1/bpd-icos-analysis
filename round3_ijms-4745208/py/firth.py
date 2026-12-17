"""Firth penalised logistic regression with profile penalised-likelihood CIs and LR P values.
Same algorithm as round2/py/30_Tcell_proportion_firth.py (validated there against R logistf to 4 decimals);
here the design is standardised internally so that covariates on very different scales (grams, weeks) converge.
"""
import numpy as np, pandas as pd
from scipy import optimize, stats


def _pll(X, y, b):
    eta = X @ b
    p = 1 / (1 + np.exp(-eta)); W = p * (1 - p)
    _, ld = np.linalg.slogdet((X * W[:, None]).T @ X)
    return np.sum(y * eta - np.logaddexp(0, eta)) + 0.5 * ld


def _fit(X, y, fixed=None, b0=None, maxit=300, tol=1e-10):
    n, k = X.shape
    b = np.zeros(k) if b0 is None else b0.copy()
    free = np.ones(k, bool)
    if fixed is not None:
        j, v = fixed; b[j] = v; free[j] = False
    cur = _pll(X, y, b)
    for _ in range(maxit):
        eta = X @ b; p = 1 / (1 + np.exp(-eta)); W = p * (1 - p)
        I = (X * W[:, None]).T @ X; Ii = np.linalg.inv(I)
        h = W * np.einsum('ij,jk,ik->i', X, Ii, X)
        U = X.T @ (y - p + h * (0.5 - p))
        d = np.zeros(k); d[free] = np.linalg.solve(I[np.ix_(free, free)], U[free])
        mx = np.abs(d).max()
        if mx > 5: d *= 5 / mx
        step = 1.0
        while True:
            nb = b + step * d; new = _pll(X, y, nb)
            if new >= cur - 1e-12 or step < 1e-8: break
            step /= 2
        b, cur = nb, new
        if np.abs(step * d).max() < tol: break
    eta = X @ b; p = 1 / (1 + np.exp(-eta)); W = p * (1 - p)
    return b, cur, np.linalg.inv((X * W[:, None]).T @ X)


def firth(D, yname, terms, alpha=0.05):
    """Returns (DataFrame indexed by term: beta, OR, lo, hi, P on the ORIGINAL scale of each term), n, events, penalised logLik."""
    d = D.dropna(subset=[yname] + terms)
    X0 = d[terms].astype(float).values; mu = X0.mean(0); sd = X0.std(0, ddof=1)
    X = np.column_stack([np.ones(len(d)), (X0 - mu) / sd]); y = d[yname].values.astype(float)
    b, pl, Ii = _fit(X, y); se = np.sqrt(np.diag(Ii)); crit = stats.chi2.ppf(1 - alpha, 1)
    rows = {}
    for j, t in enumerate(terms, 1):
        prof = lambda v: 2 * (pl - _fit(X, y, fixed=(j, v), b0=b)[1]) - crit
        def edge(sgn):
            k = 1.0
            while prof(b[j] + sgn * k * se[j]) < 0 and k < 60: k *= 1.5
            return b[j] + sgn * k * se[j]
        lo = optimize.brentq(prof, edge(-1), b[j]); hi = optimize.brentq(prof, b[j], edge(1))
        chi = 2 * (pl - _fit(X, y, fixed=(j, 0.0), b0=b)[1])
        s = sd[j - 1]
        rows[t] = dict(beta=b[j] / s, OR=np.exp(b[j] / s), lo=np.exp(lo / s), hi=np.exp(hi / s), P=stats.chi2.sf(max(chi, 0), 1))
    return pd.DataFrame(rows).T, len(d), int(y.sum()), pl


def ml_logit(D, yname, terms):
    import statsmodels.api as sm
    d = D.dropna(subset=[yname] + terms); X = sm.add_constant(d[terms].astype(float))
    f = sm.Logit(d[yname].astype(float), X).fit(disp=0); ci = f.conf_int()
    return pd.DataFrame({t: dict(beta=f.params[t], OR=np.exp(f.params[t]), lo=np.exp(ci.loc[t, 0]), hi=np.exp(ci.loc[t, 1]), P=f.pvalues[t])
                         for t in terms}).T, len(d), int(d[yname].sum())
