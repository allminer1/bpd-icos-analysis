"""Figure 8: T-cell proportion and BPD in GSE220135 (day 14). Data: R3_Tcell_analysis_set.csv, R3_Tcell_firth_results.csv
(written by py/30_Tcell_proportion_firth.py). Style matches Figures 7 and 9 (theme_bw-like, Okabe-Ito orange for GSE220135)."""
import sys, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
import matplotlib.transforms as mtrans
from matplotlib.ticker import FixedLocator, NullLocator
from scipy import stats
D = pd.read_csv(sys.argv[1], index_col=0); R = pd.read_csv(sys.argv[2]); out = sys.argv[3]
plt.rcParams.update({'font.family': 'Liberation Sans', 'font.size': 8, 'axes.titlesize': 9, 'axes.labelsize': 8.5,
                     'xtick.labelsize': 7.5, 'ytick.labelsize': 7.5, 'axes.linewidth': 0.6, 'xtick.major.width': 0.6,
                     'ytick.major.width': 0.6, 'xtick.color': '#333333', 'ytick.color': '#333333'})
C0, C1, ORG, INK, GRID = '#a569bd', '#52be80', '#e69f00', '#222222', '#ebebeb'
def bw(ax):
    ax.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)
    for s in ax.spines.values(): s.set_color('#333333')
plt.rcParams.update({'mathtext.fontset': 'custom', 'mathtext.rm': 'Liberation Sans', 'mathtext.it': 'Liberation Sans:italic',
                     'mathtext.bf': 'Liberation Sans:bold'})
fig = plt.figure(figsize=(7.2, 6.9))
n0, n1 = (D.y == 0).sum(), (D.y == 1).sum()
# ---- A: T-cell % by BPD
ax = fig.add_axes([0.095, 0.665, 0.30, 0.29]); bw(ax)
rng = np.random.default_rng(1)
for k, (g, col, mk) in enumerate([(0, C0, 'o'), (1, C1, '^')]):
    v = 100 * D['T'][D.y == g]
    ax.boxplot(v, positions=[k], widths=0.55, showfliers=False, patch_artist=True,
               boxprops=dict(facecolor=col, edgecolor=INK, lw=0.8), medianprops=dict(color=INK, lw=1.4),
               whiskerprops=dict(color=INK, lw=0.8), capprops=dict(color=INK, lw=0.8))
    ax.scatter(k + rng.uniform(-0.13, 0.13, len(v)), v, s=11, marker=mk, color='#333333', alpha=0.75, lw=0, zorder=3)
ax.set_xticks([0, 1], [f'BPD−\n(n = {n0})', f'BPD+\n(n = {n1})']); ax.set_xlim(-0.6, 1.6)
ax.set_ylabel(r'T-cell proportion, CD4$^{+}$ + CD8$^{+}$ (%)'); ax.set_ylim(0, 75)
p = stats.mannwhitneyu(D['T'][D.y == 1], D['T'][D.y == 0]).pvalue; m, e = f'{p:.1e}'.split('e')
ax.set_title('T-cell proportion at day 14', loc='left')
ax.text(0.5, 72, rf'Mann–Whitney P = {m} $\times$ 10$^{{{int(e)}}}$', ha='center', va='top', fontsize=7.5)
# ---- B: T-cell % vs GA
ax = fig.add_axes([0.52, 0.665, 0.46, 0.29]); bw(ax)
for g, col, mk, lab in [(0, C0, 'o', 'BPD−'), (1, C1, '^', 'BPD+')]:
    s = D[D.y == g]; ax.scatter(s.ga, 100 * s['T'], s=22, marker=mk, color=col, edgecolor=INK, lw=0.4, label=lab, zorder=3)
r = stats.spearmanr(D.ga, D['T'])
ax.set_xlabel('Gestational age (weeks)'); ax.set_ylabel('T-cell proportion (%)'); ax.set_ylim(0, 75)
ax.set_title('T-cell proportion and gestational age', loc='left')
ax.text(0.03, 0.95, f'Spearman ρ = {r.correlation:.2f}', transform=ax.transAxes, va='top', fontsize=7.5)
ax.legend(loc='lower right', frameon=False, fontsize=7.5, handletextpad=0.3)
# ---- C and D: forest table
Ri = R.set_index('model')
rows = [('Primary: T-cell proportion + GA + BW + sex', 'Primary: zT + GA + BW + sex', 'prim'),
        ('Unadjusted', 'Unadjusted: zT only', ''),
        ('Adjusted for GA only', 'zT + GA only', ''),
        ('Ordinary (non-Firth) logistic regression', 'Primary model, ordinary ML logistic', ''),
        ('Untransformed proportion, per 10 percentage points', 'Untransformed T-cell % (per 10 percentage points)', ''),
        (r'CD4$^{+}$ T cells only', 'CD4T only (logit, z)', ''),
        (r'CD8$^{+}$ T cells only', 'CD8T only (logit, z)', ''),
        ('Nucleated red cells removed from denominator', 'T-cell share of leukocytes (nRBC removed)', ''),
        ('All lymphocytes (T, B and NK cells)', 'All lymphocytes (CD4T+CD8T+B+NK)', ''),
        ('Granulocyte proportion instead of T cells', 'Granulocyte proportion (logit, z)', ''),
        ('T-cell proportion, granulocytes also in model', 'zT + granulocyte proportion', ''),
        ('Quadratic gestational age †', 'Quadratic GA', ''),
        ('Shared GA range 25–32 weeks (n = 57, 11 BPD) †', 'GA common-support subset (25.0-32.0 wk)', '')]
d_rows = [('Module, adjusted for GA, BW and sex', 'Module + GA + BW + sex (same infants)', ''),
          ('Module, also adjusted for T-cell proportion', 'Module + GA + BW + sex + zT', ''),
          ('T-cell proportion in the same joint model', 'zT in the model with the module', 'grey')]
def forest(ax, rr, xlab=None):
    bw(ax)
    for i, (lab, key, kind) in enumerate(rr):
        r = Ri.loc[key]; y = -i; col = '#7f7f7f' if kind == 'grey' else ORG
        ax.plot([r.lo, r.hi], [y, y], color=col, lw=1.1, zorder=2)
        for x in (r.lo, r.hi): ax.plot([x, x], [y - 0.2, y + 0.2], color=col, lw=1.1)
        ax.scatter(r.OR, y, s=36 if kind == 'prim' else 20, marker='D' if kind == 'prim' else ('s' if kind == 'grey' else 'o'),
                   color=INK if kind == 'prim' else col, edgecolor='white', lw=0.6, zorder=3)
        txt = f'{r.OR:.2f} ({r.lo:.2f}–{r.hi:.2f})'
        ax.text(0.785, y, txt, transform=mtrans.blended_transform_factory(fig.transFigure, ax.transData), va='center', fontsize=7.2,
                fontweight='bold' if kind == 'prim' else 'normal')
        ax.text(0.985, y, (f'{r.P:.3f}' if r.P >= 0.001 else '<0.001'), transform=mtrans.blended_transform_factory(fig.transFigure, ax.transData), va='center', ha='right', fontsize=7.2,
                fontweight='bold' if kind == 'prim' else 'normal')
    ax.axvline(1, color='#666666', ls=(0, (4, 3)), lw=0.8)
    ax.set_xscale('log'); ax.set_xlim(0.03, 5)
    ax.xaxis.set_major_locator(FixedLocator([0.05, 0.1, 0.2, 0.5, 1, 2, 5])); ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xticklabels(['0.05', '0.1', '0.2', '0.5', '1.0', '2.0', '5.0'])
    ax.set_yticks([-i for i in range(len(rr))], [r[0] for r in rr], fontsize=7.3)
    for t, r in zip(ax.get_yticklabels(), rr): t.set_fontweight('bold' if r[2] == 'prim' else 'normal')
    ax.set_ylim(-len(rr) + 0.45, 0.55)
    if xlab: ax.set_xlabel(xlab)
axC = fig.add_axes([0.445, 0.245, 0.325, 0.33]); forest(axC, rows)
axD = fig.add_axes([0.445, 0.07, 0.325, 0.09]); forest(axD, d_rows, 'Odds ratio for BPD per 1 SD (log scale)')
for ax, ttl in [(axC, 'Cell proportions and BPD (Firth regression, adjusted for GA, birth weight and sex)'),
                (axD, 'Nine-gene module score with and without T-cell proportion (Firth, same 61 infants)')]:
    pos = ax.get_position(); fig.text(0.035, pos.y1 + 0.012, ttl, fontsize=9)
    fig.text(0.785, pos.y1 + 0.003, 'OR (95% CI)', fontsize=7.2, fontweight='bold'); fig.text(0.985, pos.y1 + 0.003, 'P', fontsize=7.2, fontweight='bold', ha='right')
for lab, (x, y) in zip('ABCD', [(0.005, 0.99), (0.445, 0.99), (0.005, 0.615), (0.005, 0.19)]):
    fig.text(x, y, lab, fontsize=11, fontweight='bold', va='top')
fig.savefig(out + '.png', dpi=600); fig.savefig(out + '.tiff', dpi=600, pil_kwargs={'compression': 'tiff_lzw'})
fig.savefig(out + '_preview.png', dpi=130)
print('written', out)
