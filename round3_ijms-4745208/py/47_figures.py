"""Round 3 (ijms-4745208) -- main figures 4, 7, 8 and 10, version 2 (common theme and colour system).
Reviewer 1, comment 3; Reviewer 2, minor comments 2-3; Reviewer 3, comment 3.
All figures are drawn at the width they have in the MDPI template (5.3 in), no text below 7 pt.
Colour system (kept the same in every figure, and matched to Figures 2 and 5 of the manuscript):
  BPD status ........ no BPD = purple, BPD = green (as in Figures 2 and 5)
  adjustment stage .. unadjusted = grey, adjusted for clinical covariates = blue, + cell composition = amber
  filled symbol = BH q < 0.05 (Figure 4D) or the larger sample (Figure 8C); shapes repeat every colour distinction.
Run: BPD_REV=... python py/47_figures.py   -> figures/Figure4.png, Figure7.png, Figure8.png, Figure10.png (600 dpi) + .tiff copies
     R3_FIGS=4,8 limits the run to some figures.
"""
import os, warnings
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
warnings.filterwarnings('ignore')
try:  # Claude Science figure helpers (style + layout check); the script also runs without them
    exec(open(os.environ["CS_PLUGINS"] + "/claude-science/skills/sci-core-figure-style/kernel.py", "rb").read())
except (KeyError, OSError):
    apply_figure_style = set_frame = panel_letter = goodness_arrow = check_figure = render_check = panel_crops = lambda *a, **k: {}
REV = os.environ.get('BPD_REV', '.'); R2 = f'{REV}/round2'; R3 = f'{REV}/round3_ijms-4745208'
FIG = f'{R3}/figures'; os.makedirs(FIG, exist_ok=True); W = 5.3
# ---------------------------------------------------------------- theme
apply_figure_style(sizes=(8.5, 7.5, 7))
INK, AXIS, GRID, BAND = '#1A1A1A', '#4D4D4D', '#E6E6E6', '#F5F5F3'
plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Helvetica', 'Liberation Sans', 'DejaVu Sans'],
                     'font.size': 8.5, 'axes.titlesize': 8.5, 'axes.labelsize': 8.5, 'legend.fontsize': 7.5, 'xtick.labelsize': 7, 'ytick.labelsize': 7,
                     'text.color': INK, 'axes.labelcolor': INK, 'axes.edgecolor': AXIS, 'xtick.color': AXIS, 'ytick.color': AXIS, 'xtick.labelcolor': INK, 'ytick.labelcolor': INK,
                     'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'xtick.major.size': 2.5, 'ytick.major.size': 2.5,
                     'axes.spines.top': False, 'axes.spines.right': False, 'axes.axisbelow': True, 'legend.frameon': False,
                     'savefig.dpi': 600, 'savefig.bbox': 'standard', 'axes.titlelocation': 'left', 'axes.titlepad': 5, 'mathtext.default': 'regular'})
NO_BPD, BPD = '#7B3294', '#1B7837'                     # purple / green, as in Figures 2 and 5
STAGE = {'U': '#7A7A7A', 'A': '#2B6C99', 'C': '#D98A1F'}   # unadjusted / clinical covariates / + cell composition
STAGE_MK = {'U': 'o', 'A': 's', 'C': 'D'}
NAVY = '#1F3B57'
def grid(ax, axis='both'): ax.grid(True, axis=axis, color=GRID, lw=0.5, zorder=0)
def letter(ax, s, dx=-0.02, dy=1.04):
    ax.text(dx, dy, s.upper(), transform=ax.transAxes, fontsize=10.5, fontweight='bold', va='bottom', ha='right')
def bands(ax, n, x0=0, x1=1):
    for j in range(0, n, 2): ax.add_patch(Rectangle((x0, j - 0.5), x1 - x0, 1, transform=ax.get_yaxis_transform(), color=BAND, lw=0, zorder=0, clip_on=False))
def strip(ax, text):
    """facet strip above an axes (as ggplot's facet labels)"""
    ax.add_patch(Rectangle((0, 1.0), 1, 0.105, transform=ax.transAxes, facecolor='#E3E3E0', edgecolor='none', clip_on=False, zorder=2))
    ax.text(0.5, 1.052, text, transform=ax.transAxes, ha='center', va='center', fontsize=7.5)
def save(fig, name):
    p = f'{FIG}/{name}.png'; fig.savefig(p)
    try: check_figure(fig, p, final_width_in=W, min_pt=7)
    except Exception as e: print('check skipped:', e)
    from PIL import Image
    Image.open(p).convert('RGB').save(f'{FIG}/{name}.tiff', compression='tiff_lzw', dpi=(600, 600)); plt.close(fig); print('saved', p)
def forest_x(ax, ci_min, ci_max, label_in, text_in, ticks):
    """log x-axis with a text column of label_in inches left of the CI region and text_in inches right of it; returns (x_label, x_text, inches per decade)."""
    width_in = ax.get_position().width * ax.figure.get_figwidth(); k = (width_in - label_in - text_in) / np.log10(ci_max / ci_min)
    xmin = ci_min / 10 ** (label_in / k); xmax = ci_max * 10 ** (text_in / k)
    ax.set_xscale('log'); ax.set_xlim(xmin, xmax); ax.set_yticks([]); ax.spines['left'].set_visible(False); ax.minorticks_off(); ax.spines['bottom'].set_bounds(ci_min, ci_max)
    ax.set_xticks(ticks); ax.set_xticklabels([f'{t:g}' for t in ticks]); ax.minorticks_off()
    lo, hi = ax.get_ylim(); top = (hi - 1.05 - lo) / (hi - lo)              # lines stop below the header row
    for t in ticks: ax.axvline(t, ymin=0, ymax=top, color=GRID if t != 1 else '#555555', lw=0.5 if t != 1 else 0.7, ls='-' if t != 1 else (0, (3, 2)), zorder=1)
    return xmin * 1.02, ci_max * 10 ** (0.12 / k), k

# =============================================================== Figure 4
# Shows: Figure 4: lollipop dot plots of over-represented gene sets among the 65 genes lower in BPD before adjustment (A Gene Ontology, B KEGG,
#   C Reactome; x fold enrichment, dot size genes, colour FDR) and (D) two facets (GSE32472, GSE220135) with the normalised enrichment score
#   of seven T-cell gene sets unadjusted, covariate-adjusted and composition-adjusted. In GSE32472 no set stays below zero with q < 0.05 after adjustment.
# Methods: Figure4.png
# 1. Panels A-C: over-representation of the 65 down-regulated genes against all tested genes (clusterProfiler, ReactomePA; R/45), BH FDR < 0.05;
#    the most significant terms of each database are shown, ordered by fold enrichment.
# 2. Panel D: all genes ranked by the moderated t statistic of each limma model; preranked GSEA (fgsea, MSigDB 2026.1.Hs; R/44).
# 3. Models in D: unadjusted; gestational age, birth weight, sex (and sampling day in GSE32472); the same plus cell composition
#    (marker scores in GSE32472, methylation-derived T-cell and granulocyte proportions in GSE220135).
# 4. Filled symbols: Benjamini-Hochberg q < 0.05 within model and collection; negative score = lower in BPD.
def fig4():
    go = pd.read_csv(f'{R3}/tables/R3_F4_ORA_GO.csv'); ke = pd.read_csv(f'{R3}/tables/R3_F4_ORA_KEGG.csv'); re_ = pd.read_csv(f'{R3}/tables/R3_F4_ORA_Reactome.csv')
    sets = pd.read_csv(f'{R3}/tables/R3_E1_figure4_sets_by_model.csv')
    SHORT = {'positive regulation of leukocyte cell-cell adhesion': 'pos. regulation of leukocyte cell–cell adhesion', 'PD-L1 expression and PD-1 checkpoint pathway in cancer': 'PD-L1 expression and PD-1 checkpoint pathway',
             'Immunoregulatory interactions between a Lymphoid and a non-Lymphoid cell': 'Immunoregulatory interactions, lymphoid/non-lymphoid',
             'Translocation of ZAP-70 to Immunological synapse': 'Translocation of ZAP-70 to immunological synapse', 'leukocyte cell-cell adhesion': 'leukocyte cell–cell adhesion'}
    srt = lambda d: d.sort_values('fold_enrichment', ascending=False)
    blocks = [('a', 'Gene Ontology', [('BP', srt(go[go.ontology == 'BP'].nsmallest(6, 'p.adjust'))), ('CC', srt(go[go.ontology == 'CC'].nsmallest(3, 'p.adjust')))]),
              ('b', 'KEGG', [('', srt(ke.nsmallest(7, 'p.adjust')))]), ('c', 'Reactome', [('', srt(re_.nsmallest(7, 'p.adjust')))])]
    H = 8.3; rowh = 0.150; gap = 0.36; top = 0.30; L, R = 0.515, 0.835
    fig = plt.figure(figsize=(W, H)); cmap = plt.get_cmap('viridis_r'); size = lambda c: 12 + 7.5 * np.asarray(c)
    allq = np.concatenate([-np.log10(d['p.adjust'].values) for b in blocks for _, d in b[2]]); vmin, vmax = 1.3, float(np.ceil(allq.max()))
    y0 = H - top; sc = None
    for i, (lt, title, groups) in enumerate(blocks):
        nrow = sum(len(d) for _, d in groups) + 0.6 * (len(groups) - 1); h = nrow * rowh + 0.08
        ax = fig.add_axes([L, (y0 - h) / H, R - L, h / H]); y0 -= h + gap
        y = nrow - 0.5; ticks, labs = [], []
        for gname, d in groups:
            ys = y - np.arange(len(d)); y -= len(d) + 0.6
            for yy, fe in zip(ys, d.fold_enrichment): ax.plot([3.6, fe], [yy, yy], color='#C9C9C9', lw=0.9, zorder=2, solid_capstyle='butt')
            sc = ax.scatter(d.fold_enrichment, ys, s=size(d.Count), c=-np.log10(d['p.adjust']), cmap=cmap, vmin=vmin, vmax=vmax, edgecolor='#2A2A2A', linewidth=0.45, zorder=3)
            ticks += list(ys); labs += [SHORT.get(t, t) for t in d.Description]
            if gname:
                ax.add_patch(Rectangle((1.012, ys.min() - 0.45), 0.075, len(d) - 0.1, transform=ax.get_yaxis_transform(), facecolor='#E3E3E0', edgecolor='none', clip_on=False))
                ax.text(1.05, ys.mean(), gname, transform=ax.get_yaxis_transform(), rotation=270, ha='center', va='center', fontsize=7)
        ax.set_yticks(ticks); ax.set_yticklabels(labs); ax.set_ylim(-0.25, nrow + 0.1); ax.tick_params(axis='y', length=0, pad=4)
        ax.set_xscale('log'); ax.set_xlim(3.6, 170); ax.set_xticks([5, 10, 20, 50, 100]); ax.set_xticklabels(['5', '10', '20', '50', '100'] if i == 2 else []); ax.minorticks_off()
        grid(ax, 'x'); ax.spines['left'].set_visible(False)
        fig.text(0.048, ax.get_position().y1 + 0.007, title, fontsize=8.5, va='bottom'); fig.text(0.012, ax.get_position().y1 + 0.005, lt.upper(), fontsize=10.5, fontweight='bold', va='bottom')
        if i == 2: ax.set_xlabel('Fold enrichment')
        if i == 0: p0 = ax.get_position()
    cax = fig.add_axes([0.878, p0.y1 - 0.082, 0.018, 0.078]); cb = fig.colorbar(sc, cax=cax); cb.set_ticks([2, 6, 10, 14]); cb.ax.tick_params(labelsize=7, length=2); cb.outline.set_linewidth(0.4)
    fig.text(0.872, p0.y1 + 0.004, '−log$_{10}$ FDR', fontsize=7, va='bottom', ha='left')
    h_ = [plt.scatter([], [], s=size(c), color='#C8C8C8', edgecolor='#2A2A2A', linewidth=0.45) for c in (3, 6, 12)]
    fig.legend(h_, ['3', '6', '12'], title='Genes', loc='upper left', bbox_to_anchor=(0.862, p0.y1 - 0.098), fontsize=7, title_fontsize=7, labelspacing=0.75, handletextpad=0.6, alignment='left')
    # ---- panel D: two facets
    order = ['GOBP_T_CELL_RECEPTOR_SIGNALING_PATHWAY', 'GOBP_REGULATION_OF_T_CELL_ACTIVATION', 'KEGG_T_CELL_RECEPTOR_SIGNALING_PATHWAY', 'KEGG_PRIMARY_IMMUNODEFICIENCY',
             'REACTOME_IMMUNOREGULATORY_INTERACTIONS_BETWEEN_A_LYMPHOID_AND_A_NON_LYMPHOID_CELL', 'REACTOME_TCR_SIGNALING', 'REACTOME_REGULATION_OF_T_CELL_ACTIVATION_BY_CD28_FAMILY']
    nice = ['GO: T cell receptor signaling pathway', 'GO: regulation of T cell activation', 'KEGG: T cell receptor signaling pathway', 'KEGG: primary immunodeficiency',
            'Reactome: immunoregulatory interactions', 'Reactome: TCR signaling', 'Reactome: T cell activation by CD28 family']
    MODELS = {'GSE32472': [('U', 'U'), ('A1', 'A'), ('A2-markers', 'C')], 'GSE220135': [('U', 'U'), ('A', 'A'), ('A+composition', 'C')]}
    dh = 1.72; yb = (y0 - 0.50 - dh) / H; n = len(order); Ld, Rd, wsp = 0.455, 0.985, 0.022; fw = (Rd - Ld - wsp) / 2
    for j, co in enumerate(['GSE32472', 'GSE220135']):
        ax = fig.add_axes([Ld + j * (fw + wsp), yb, fw, dh / H]); bands(ax, n)
        for i, s in enumerate(order):
            yy = n - 1 - i; pts = []
            for (mo, st), off in zip(MODELS[co], (0.24, 0.0, -0.24)):
                r = sets[(sets.cohort == co) & (sets.model == mo) & (sets.set == s)].iloc[0]; pts.append((r.fgsea_NES, yy + off, st, r.fgsea_padj < 0.05))
            ax.plot([p[0] for p in pts], [p[1] for p in pts], color='#BDBDBD', lw=0.7, zorder=2)
            for x, yv, st, sig in pts:
                ax.scatter(x, yv, s=19, marker=STAGE_MK[st], facecolor=STAGE[st] if sig else 'white', edgecolor=STAGE[st], linewidth=0.9, zorder=3)
        ax.axvline(0, color='#555555', lw=0.7, ls=(0, (3, 2)), zorder=1); grid(ax, 'x'); ax.set_xlim(-2.75, 2.75); ax.set_xticks([-2, -1, 0, 1, 2]); ax.set_ylim(-0.5, n - 0.5)
        ax.set_yticks(range(n)); ax.set_yticklabels(nice[::-1] if j == 0 else []); ax.tick_params(axis='y', length=0, pad=4); ax.spines['left'].set_visible(False)
        strip(ax, co + (' (any BPD)' if j == 0 else ' (severe BPD)'))
        if j == 0: axd = ax
    fig.text((Ld + Rd) / 2, yb - 0.027, 'Normalised enrichment score (negative: lower in BPD)', ha='center', va='top', fontsize=8.5)
    ytitle = axd.get_position().y1 + 0.105 * dh / H + 0.008
    fig.text(0.048, ytitle, 'T-cell gene sets in the ranked analysis, before and after adjustment', fontsize=8.5, va='bottom'); fig.text(0.012, ytitle - 0.002, 'D', fontsize=10.5, fontweight='bold', va='bottom')
    hs = [Line2D([], [], marker=STAGE_MK[k], color=STAGE[k], lw=0, markersize=4.6, label=lab) for k, lab in
          (('U', 'unadjusted'), ('A', 'adjusted: GA, birth weight, sex (day)'), ('C', '+ cell composition'))]
    h2 = [Line2D([], [], marker='o', color='#555555', lw=0, markersize=4.6, label='filled: BH q < 0.05'), Line2D([], [], marker='o', color='#555555', markerfacecolor='white', lw=0, markersize=4.6, label='open: q ≥ 0.05')]
    l1 = fig.legend(handles=hs, loc='lower center', bbox_to_anchor=(0.5, 0.030), fontsize=7, ncol=3, columnspacing=1.6, handletextpad=0.3)
    fig.legend(handles=h2, loc='lower center', bbox_to_anchor=(0.5, 0.004), fontsize=7, ncol=2, columnspacing=1.6, handletextpad=0.3)
    save(fig, 'Figure4')

# =============================================================== Figure 7
# Shows: Figure 7: (A) left, scatter of log2 fold changes of the 65 genes, unadjusted (x) against adjusted (y), every point above the identity
#   line; right, the nine candidate genes by name with their unadjusted and adjusted log2 fold change joined by a line. (B) forest plot of odds
#   ratios per SD of the nine-gene module score by model in each cohort, with the number of infants and events of every row.
# Methods: Figure7.png
# 1. Panel A: limma log2 fold changes in the 95 GSE32472 arrays without covariates and with GA (spline), birth weight, sex and sampling day
#    (round-2 tables); the stated median shrinkage of the absolute fold change is read from round2/tables/R2_M1_DE_summary.csv.
# 2. Panel B: ordinary (maximum-likelihood) logistic regression, Wald 95% CI; each row states the infants and events it rests on.
# 3. Colour and shape give the adjustment stage: unadjusted (grey circle), clinical covariates (blue square), plus cell composition (amber diamond).
def fig7():
    g = pd.read_csv(f'{R2}/tables/R2_M1M2_65genes_by_model.csv'); a = pd.read_csv(f'{R2}/tables/R2_M1_genes_module_adjusted.csv'); c = pd.read_csv(f'{R2}/tables/R2_M2_genes_module_composition.csv')
    de = pd.read_csv(f'{R2}/tables/R2_M1_DE_summary.csv'); shrink = float(de[(de.model == 'A1') & (de.weights == 'none')].median_attenuation_pct.iloc[0])
    a = a[a.term == 'module']; c = c[c.term == 'module']
    def row(df, cohort, key, val): r = df[(df.cohort == cohort) & (df[key] == val)].iloc[0]; return r.OR, r.lo, r.hi, int(r.n), int(r.events)
    rows = [('GSE32472 (any BPD)', None, None), ('Unadjusted', row(a, 'GSE32472', 'adjusted', False), 'U'), ('GA (spline) + BW + sex + day', row(a, 'GSE32472', 'adjusted', True), 'A'),
            ('+ LM22 T + monocyte/macrophage', row(c, 'GSE32472', 'model', '+ LM22 T and Mono/Mac (logit)'), 'C'), ('+ marker scores (T, monocyte, neutrophil)', row(c, 'GSE32472', 'model', '+ marker scores (T, monocyte, neutrophil)'), 'C'),
            ('GSE220135 (severe BPD)', None, None), ('Unadjusted', row(a, 'GSE220135', 'adjusted', False), 'U'), ('GA + BW + sex', row(a, 'GSE220135', 'adjusted', True), 'A'),
            ('GA + BW + sex, methylation subset', row(c, 'GSE220135', 'model', 'GA + BW + sex (n with methylation data)'), 'A'),
            ('+ methylation T-cell + granulocyte %', row(c, 'GSE220135', 'model', '+ methylation T and granulocyte % (logit)'), 'C'), ('+ RNA pan-T marker score', row(c, 'GSE220135', 'model', '+ RNA pan-T marker score'), 'C')]
    fig = plt.figure(figsize=(W, 6.7)); gs = fig.add_gridspec(2, 1, height_ratios=[1, 1.22], hspace=0.42, left=0.115, right=0.985, top=0.915, bottom=0.105)
    gsa = gs[0].subgridspec(1, 2, width_ratios=[1, 0.95], wspace=0.62); ax = fig.add_subplot(gsa[0])
    lim = (-1.02, 0.14); ax.plot(lim, lim, ls=(0, (3, 2)), color='#555555', lw=0.7, zorder=1); ax.axhline(0, color='#9A9A9A', lw=0.6, zorder=1); grid(ax)
    o = g[~g.candidate]; k = g[g.candidate]
    ax.scatter(o.log2FC_U, o.log2FC_A1, s=15, color='#9C9C9C', alpha=0.9, linewidth=0, zorder=2, label='other genes')
    ax.scatter(k.log2FC_U, k.log2FC_A1, s=24, color=NAVY, marker='D', edgecolor='white', linewidth=0.4, zorder=3, label='nine candidates')
    ax.set_xlim(lim); ax.set_ylim(lim); ax.set_aspect('equal'); ax.set_anchor('N'); ax.set_xticks([-1, -0.5, 0]); ax.set_yticks([-1, -0.5, 0])
    ax.set_xlabel('log$_2$ fold change, unadjusted'); ax.set_ylabel('log$_2$ fold change, adjusted')
    ax.text(-0.97, -0.90, 'no change', fontsize=7, color='#555555', rotation=45, rotation_mode='anchor', ha='left', va='bottom')
    ax.text(0.97, 0.05, f'median |log$_2$FC|\n{shrink:.0f}% smaller', transform=ax.transAxes, fontsize=7, ha='right', va='bottom', color='#333333')
    ax.legend(loc='lower left', bbox_to_anchor=(0.0, 1.0), ncol=2, fontsize=7, handletextpad=0.1, columnspacing=0.9, borderaxespad=0.2)
    ax.set_title('65 down-regulated genes (GSE32472)', y=1.105); letter(ax, 'a', dx=-0.22, dy=1.115)
    # dumbbell of the nine genes
    ax = fig.add_subplot(gsa[1]); kk = k.sort_values('log2FC_U').reset_index(drop=True); n9 = len(kk); bands(ax, n9); grid(ax, 'x')
    for i, r in kk.iterrows():
        y = n9 - 1 - i; ax.plot([r.log2FC_U, r.log2FC_A1], [y, y], color='#BDBDBD', lw=1.2, zorder=2)
        ax.scatter(r.log2FC_U, y, s=22, marker='o', color=STAGE['U'], zorder=3); ax.scatter(r.log2FC_A1, y, s=22, marker='s', color=STAGE['A'], zorder=3)
    ax.axvline(0, color='#555555', lw=0.7, ls=(0, (3, 2)), zorder=1); ax.set_yticks(range(n9)); ax.set_yticklabels(kk.gene[::-1], style='italic'); ax.tick_params(axis='y', length=0, pad=3)
    ax.set_ylim(-0.6, n9 - 0.4); ax.set_xlim(-0.82, 0.12); ax.set_xticks([-0.75, -0.5, -0.25, 0]); ax.set_xticklabels(['−0.75', '−0.5', '−0.25', '0']); ax.spines['left'].set_visible(False)
    ax.set_xlabel('log$_2$ fold change, BPD vs no BPD')
    ax.legend(handles=[Line2D([], [], marker='o', color=STAGE['U'], lw=0, markersize=4.6, label='unadjusted'), Line2D([], [], marker='s', color=STAGE['A'], lw=0, markersize=4.6, label='adjusted')],
              loc='lower left', bbox_to_anchor=(0.0, 1.0), ncol=2, fontsize=7, handletextpad=0.1, columnspacing=0.9, borderaxespad=0.2)
    ax.set_title('Nine candidate genes', y=1.085)
    # ---- B
    ax = fig.add_subplot(gs[1]); n = len(rows); ax.set_ylim(-0.7, n + 0.55); xl, xt, kq = forest_x(ax, 0.08, 4.5, 2.05, 1.55, [0.1, 0.3, 1, 3])
    for i, (lab, v, st) in enumerate(rows):
        y = n - 1 - i
        if v is None: ax.text(xl, y, lab, fontsize=8, fontweight='bold', va='center'); continue
        if i % 2 == 0: ax.add_patch(Rectangle((0, y - 0.5), 1, 1, transform=ax.get_yaxis_transform(), color=BAND, lw=0, zorder=0))
        orr, lo, hi, nn, ev = v
        ax.plot([lo, hi], [y, y], color=STAGE[st], lw=1.3, zorder=3, solid_capstyle='butt'); ax.scatter(orr, y, s=26, marker=STAGE_MK[st], color=STAGE[st], zorder=4)
        ax.text(xl * 1.22, y, lab, fontsize=7, va='center'); ax.text(xt, y, f'{orr:.2f} ({lo:.2f}–{hi:.2f})', fontsize=7, va='center'); ax.text(xt * 10 ** (1.24 / kq), y, f'{nn} / {ev}', fontsize=7, va='center', ha='center')
    ax.text(xt, n - 0.05, 'OR (95% CI)', fontsize=7, fontweight='bold', va='center'); ax.text(xt * 10 ** (1.24 / kq), n - 0.05, 'n / events', fontsize=7, fontweight='bold', va='center', ha='center')
    ax.set_xlabel('Odds ratio per 1 SD higher module score', x=0.56)
    ax.set_title('Nine-gene module score and BPD (ordinary logistic regression)'); letter(ax, 'b', dx=-0.03)
    ax.legend(handles=[Line2D([], [], marker=STAGE_MK[s_], color=STAGE[s_], lw=1.2, markersize=4.6, label=l_) for s_, l_ in (('U', 'unadjusted'), ('A', 'clinical covariates'), ('C', '+ cell composition'))],
              loc='upper center', bbox_to_anchor=(0.5, -0.185), ncol=3, fontsize=7, handletextpad=0.4, columnspacing=1.8, borderaxespad=0)
    save(fig, 'Figure7')

# =============================================================== Figure 8
# Shows: Figure 8: (A) box plot with points of the methylation-derived T-cell proportion without and with severe BPD (93 infants),
#   (B) the same against gestational age, (C) forest plot of adjusted odds ratios per SD for each cell-proportion measure, grouped as T cells,
#   lymphocytes and other cells, in 93 infants (filled) and in the 61 with RNA-seq (open), (D) module odds ratios without and with the T-cell
#   proportion, Firth and ordinary logistic regression under separate headings.
# Methods: Figure8.png
# 1. Proportions: DNA-methylation estimates of Cho et al. 2023 (Additional file 1, Table S1), day 14; T cells = CD4 + CD8.
# 2. Panels C-D: logistic regression adjusted for gestational age, birth weight and sex; exposure = standardised logit of the proportion
#    (untransformed share for T cells / lymphocytes); py/41. Firth: profile penalised-likelihood 95% CI; ordinary: Wald 95% CI.
# 3. Filled markers: all 93 infants with a methylation array (12 severe BPD); open: the 61 with paired RNA-seq (12 severe BPD).
# 4. Boxes: median and quartiles, whiskers to the most extreme value within 1.5 IQR; every infant is drawn as a point.
def fig8():
    S = pd.read_csv(f'{R3}/tables/R3_C_analysis_set_93.csv'); F = pd.read_csv(f'{R3}/tables/R3_C_firth_models.csv')
    fig = plt.figure(figsize=(W, 7.8)); gs = fig.add_gridspec(3, 2, height_ratios=[1, 2.05, 1.05], hspace=0.50, wspace=0.40, left=0.115, right=0.985, top=0.965, bottom=0.058)
    rng = np.random.default_rng(1); ax = fig.add_subplot(gs[0, 0]); grid(ax, 'y')
    for j, (yv, col, mk) in enumerate([(0, NO_BPD, 'o'), (1, BPD, 'D')]):
        d = S[S.y == yv]; v = 100 * d['T'].values; x = j + rng.uniform(-0.17, 0.17, len(d)); pr = (d.rnaseq == 'yes').values
        bp = ax.boxplot([v], positions=[j], widths=0.52, patch_artist=True, showfliers=False, zorder=2, medianprops=dict(color=INK, lw=1.4), whiskerprops=dict(color=AXIS, lw=0.7), capprops=dict(color=AXIS, lw=0.7), boxprops=dict(facecolor=col, alpha=0.22, edgecolor=col, lw=0.8))
        ax.scatter(x[pr], v[pr], s=11, marker=mk, color=col, alpha=0.9, linewidth=0, zorder=3); ax.scatter(x[~pr], v[~pr], s=11, marker=mk, facecolor='white', edgecolor=col, linewidth=0.7, zorder=3)
    ax.set_xticks([0, 1]); ax.set_xticklabels([f'No severe BPD\n(n = {(S.y == 0).sum()})', f'Severe BPD\n(n = {(S.y == 1).sum()})']); ax.set_xlim(-0.55, 1.55); ax.set_ylabel('T cells, % of cells'); ax.set_ylim(-3, 86); ax.set_yticks([0, 20, 40, 60, 80])
    ax.set_title('T-cell proportion at day 14'); letter(ax, 'a', dx=-0.22); ax.text(1.5, 84, 'open symbols:\nno RNA-seq', fontsize=7, ha='right', va='top', color='#444444')
    ax = fig.add_subplot(gs[0, 1]); grid(ax)
    for yv, col, mk, lab in [(0, NO_BPD, 'o', 'No severe BPD'), (1, BPD, 'D', 'Severe BPD')]:
        d = S[S.y == yv]; ax.scatter(d.ga, 100 * d['T'], s=12, marker=mk, color=col, alpha=0.9, linewidth=0, label=lab, zorder=3)
    ax.set_xlabel('Gestational age, weeks'); ax.set_ylabel('T cells, % of cells'); ax.set_ylim(-3, 86); ax.set_yticks([0, 20, 40, 60, 80]); ax.set_xticks([24, 26, 28, 30, 32, 34]); ax.set_title('T cells by gestational age')
    ax.legend(loc='upper left', fontsize=7, handletextpad=0.1, borderaxespad=0.2, labelspacing=0.25); letter(ax, 'b', dx=-0.22)
    # ---- C
    ax = fig.add_subplot(gs[1, :]); s93 = 'all with methylation array (n = 93)'; s61 = 'paired RNA-seq + methylation (n = 61)'
    items = [('T cells', None, None), ('CD4$^+$ + CD8$^+$ T cells (pre-specified)', 'T cells (CD4 + CD8) [primary]', 'z_T'), ('CD4$^+$ T cells', 'CD4+ T cells', 'z_cd4t'), ('CD8$^+$ T cells', 'CD8+ T cells', 'z_cd8t'),
             ('T cells / nucleated leukocytes', 'T cells / nucleated leukocytes (nRBC removed)', 'z_T_of_nuc'), ('T cells, + infection covariate (n = 91)', 'T cells + infection at day 14 (T term)', 'z_T'),
             ('Lymphocytes', None, None), ('All lymphocytes (T + B + NK)', 'All lymphocytes (T + B + NK)', 'z_lym'), ('Non-T lymphocytes (B + NK)', 'Non-T lymphocytes (B + NK)', 'z_nonT_lym'),
             ('T cells / lymphocytes', 'T cells / lymphocytes (untransformed share)', 'zraw_T_of_lym'),
             ('Other cells', None, None), ('Granulocytes', 'Granulocytes', 'z_gran'), ('Granulocytes / nucleated leukocytes', 'Granulocytes / nucleated leukocytes', 'z_gran_of_nuc'), ('Nucleated red cells', 'Nucleated red cells', 'z_nrbc')]
    n = len(items); ax.set_ylim(-0.7, n + 0.5); xl, xt, kq = forest_x(ax, 0.035, 13, 2.02, 1.02, [0.05, 0.2, 1, 5])
    for i, (lab, model, term) in enumerate(items):
        y = n - 1 - i
        if model is None: ax.text(xl, y - 0.08, lab, fontsize=7.5, fontweight='bold', va='center'); continue
        if i % 2 == 0: ax.add_patch(Rectangle((0, y - 0.5), 1, 1, transform=ax.get_yaxis_transform(), color=BAND, lw=0, zorder=0))
        for setn, dy, fill in [(s93, 0.17, True), (s61, -0.17, False)]:
            r = F[(F.model == model) & (F.term == term) & ((F['set'] == setn) | (F.table == 'C2'))]
            r = r[r['set'] == setn] if (r['set'] == setn).any() else (r if fill else r.iloc[0:0])
            if not len(r): continue
            r = r.iloc[0]; ax.plot([r.lo, r.hi], [y + dy] * 2, color=INK if fill else '#6E6E6E', lw=1.1, zorder=3, solid_capstyle='butt')
            ax.scatter(r.OR, y + dy, s=22, marker='o', facecolor=INK if fill else 'white', edgecolor=INK if fill else '#6E6E6E', linewidth=0.9, zorder=4)
            if fill: ax.text(xt, y, f'{r.OR:.2f} ({r.lo:.2f}–{r.hi:.2f})', fontsize=7, va='center')
        ax.text(xl * 1.3, y, lab, fontsize=7, va='center')
    ax.text(xt, n - 0.1, 'OR (95% CI)', fontsize=7, fontweight='bold', va='center')
    ax.set_xlabel('Odds ratio per 1 SD higher proportion', x=0.66)
    ax.set_title('Cell proportions and severe BPD (Firth; GA + BW + sex)'); letter(ax, 'c', dx=-0.03)
    ax.legend(handles=[Line2D([], [], marker='o', color=INK, lw=1.1, markersize=4.6, label='93 infants (values at right)'),
                       Line2D([], [], marker='o', color='#6E6E6E', markerfacecolor='white', lw=1.1, markersize=4.6, label='61 with paired RNA-seq')], loc='upper left', bbox_to_anchor=(-0.005, -0.045), fontsize=7, handletextpad=0.4, labelspacing=0.25, borderaxespad=0)
    # ---- D
    ax = fig.add_subplot(gs[2, :]); C3 = F[F.table == 'C3']
    it = [('Firth penalised likelihood', None, None), ('Module score', ('Module + GA + BW + sex', 'module_68', 'Firth'), 'A'), ('Module score, + T-cell proportion', ('Module + GA + BW + sex + T cells', 'module_68', 'Firth'), 'C'),
          ('T-cell proportion, + module score', ('Module + GA + BW + sex + T cells (T term)', 'z_T', 'Firth'), 'C'),
          ('Ordinary logistic regression', None, None), ('Module score', ('Module + GA + BW + sex', 'module_68', 'ML'), 'A'), ('Module score, + T-cell proportion', ('Module + GA + BW + sex + T cells', 'module_68', 'ML'), 'C'),
          ('Module score, + T-cell + granulocyte %', ('Module + GA + BW + sex + T cells + granulocytes', 'module_68', 'ML'), 'C')]
    n = len(it); ax.set_ylim(-0.7, n - 0.3); xl, xt, kq = forest_x(ax, 0.035, 13, 2.02, 1.02, [0.05, 0.2, 1, 5])
    for i, (lab, key, st) in enumerate(it):
        y = n - 1 - i
        if key is None: ax.text(xl, y - 0.08, lab, fontsize=7.5, fontweight='bold', va='center'); continue
        if i % 2 == 0: ax.add_patch(Rectangle((0, y - 0.5), 1, 1, transform=ax.get_yaxis_transform(), color=BAND, lw=0, zorder=0))
        r = C3[(C3.model == key[0]) & (C3.term == key[1]) & (C3.method == key[2]) & (C3['set'] == 'paired (n = 61)')].iloc[0]
        ax.plot([r.lo, r.hi], [y, y], color=STAGE[st], lw=1.3, zorder=3, solid_capstyle='butt'); ax.scatter(r.OR, y, s=26, marker=STAGE_MK[st], color=STAGE[st], zorder=4)
        ax.text(xl * 1.3, y, lab, fontsize=7, va='center'); ax.text(xt, y, f'{r.OR:.2f} ({r.lo:.2f}–{r.hi:.2f})', fontsize=7, va='center')
    ax.set_xlabel('Odds ratio per 1 SD', x=0.66)
    ax.set_title('Module score without and with the T-cell proportion (61 paired infants)'); letter(ax, 'd', dx=-0.03)
    ax.legend(handles=[Line2D([], [], marker='s', color=STAGE['A'], lw=1.2, markersize=4.6, label='GA + BW + sex'), Line2D([], [], marker='D', color=STAGE['C'], lw=1.2, markersize=4.6, label='+ cell composition')],
              loc='upper left', bbox_to_anchor=(-0.005, -0.10), fontsize=7, handletextpad=0.4, labelspacing=0.25, borderaxespad=0)
    save(fig, 'Figure8')

# =============================================================== Figure 10
# Shows: Figure 10: (A) ROC curves of three locked models in GSE220135 (ICOS only, nine-gene ridge, unweighted nine-gene score) with their AUC;
#   (B) within-cohort standardised expression of the nine genes without and with severe BPD, one point per infant, ordered by AUC.
# Methods: Figure10.png
# 1. Scores of the models fixed in GSE32472, applied to the 68 day-14 libraries of GSE220135 without refitting (round-1 validation object).
# 2. Panel B: DESeq2 variance-stabilised counts, each gene standardised to mean 0 and SD 1 within the cohort (the values the models use).
# 3. AUC per gene with the direction fixed beforehand (lower in BPD); bar = group median.
def fig10():
    from sklearn.metrics import roc_curve, roc_auc_score
    Sc = pd.read_csv(f'{R3}/data/R3_F10_locked_model_scores.csv'); T = pd.read_csv(f'{R3}/data/R3_GSE220135_table.csv')
    G9 = ['HOOK1', 'KLF12', 'PRKCH', 'RASGRP1', 'GCNT4', 'TOX', 'CD28', 'ICOS', 'CD96']
    fig = plt.figure(figsize=(W, 5.7)); gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.05], width_ratios=[1, 1.25], hspace=0.44, wspace=0.05, left=0.125, right=0.985, top=0.955, bottom=0.10)
    ax = fig.add_subplot(gs[0, 0]); grid(ax); ax.plot([0, 1], [0, 1], ls=(0, (3, 2)), color='#777777', lw=0.7)
    ser = [('lasso_ICOS', '$\\it{ICOS}$ only (locked LASSO)', STAGE['U'], '-'), ('ridge', 'Nine genes, locked ridge', STAGE['A'], (0, (4, 1.5))), ('nine_gene_score', 'Nine-gene mean score', STAGE['C'], '-')]
    hs = []
    for col, lab, c, ls in ser:
        s = Sc[col].values; auc = roc_auc_score(Sc.y, s)
        if auc < 0.5: s = -s; auc = 1 - auc
        f, t, _ = roc_curve(Sc.y, s); ax.plot(f, t, color=c, lw=1.6, ls=ls, zorder=3); hs.append(Line2D([], [], color=c, lw=1.6, ls=ls, label=f'{lab}\nAUC {auc:.2f}'))
    ax.set_xlabel('1 − specificity'); ax.set_ylabel('Sensitivity'); ax.set_aspect('equal'); ax.set_xlim(-0.02, 1.02); ax.set_ylim(-0.02, 1.02); ax.set_xticks([0, 0.5, 1]); ax.set_yticks([0, 0.5, 1])
    ax.set_title(f'Locked models in GSE220135 ({int(Sc.y.sum())} severe BPD, {int((Sc.y == 0).sum())} without)'); letter(ax, 'a', dx=-0.2)
    axl = fig.add_subplot(gs[0, 1]); axl.axis('off'); axl.legend(handles=hs, loc='center left', bbox_to_anchor=(0.04, 0.5), fontsize=7.5, borderaxespad=0, handlelength=2.4, labelspacing=1.0)
    ax = fig.add_subplot(gs[1, :]); Z = (T[G9] - T[G9].mean()) / T[G9].std(ddof=1); y = T.y.values
    auc = {g: roc_auc_score(y, -Z[g]) for g in G9}; order = sorted(G9, key=lambda g: -auc[g]); rng = np.random.default_rng(2)
    ylo = float(Z.values.min()) - 0.4; grid(ax, 'y')
    for i, g in enumerate(order):
        if i % 2 == 0: ax.add_patch(Rectangle((i - 0.5, 0), 1, 1, transform=ax.get_xaxis_transform(), color=BAND, lw=0, zorder=0))
        for yv, dx, col, mk in [(0, -0.2, NO_BPD, 'o'), (1, 0.2, BPD, 'D')]:
            v = Z[g][y == yv].values; ax.scatter(i + dx + rng.uniform(-0.12, 0.12, len(v)), v, s=7.5, marker=mk, color=col, alpha=0.8, linewidth=0, zorder=3)
            ax.plot([i + dx - 0.17, i + dx + 0.17], [np.median(v)] * 2, color=INK, lw=1.6, zorder=4, solid_capstyle='butt')
        ax.text(i, 2.72, f'{auc[g]:.2f}', fontsize=7, ha='center', va='bottom')
    ax.text(-0.72, 2.72, 'AUC', fontsize=7, ha='right', va='bottom', fontweight='bold')
    ax.set_xticks(range(9)); ax.set_xticklabels(order, style='italic'); ax.tick_params(axis='x', length=0, pad=4); ax.set_xlim(-0.6, 8.6); ax.set_ylim(ylo, 3.3); ax.set_yticks([-6, -4, -2, 0, 2])
    ax.set_ylabel('Expression, within-cohort\nz-score of VST counts'); ax.set_title('Nine candidate genes in GSE220135, ordered by AUC', y=1.0)
    ax.legend(handles=[Line2D([], [], marker='o', color=NO_BPD, lw=0, markersize=4.4, label='No severe BPD'), Line2D([], [], marker='D', color=BPD, lw=0, markersize=4.4, label='Severe BPD'),
                       Line2D([], [], color=INK, lw=1.6, label='median')], loc='upper center', bbox_to_anchor=(0.5, -0.10), ncol=3, fontsize=7, handletextpad=0.3, columnspacing=1.6, borderaxespad=0.0)
    letter(ax, 'b', dx=-0.085, dy=1.02)
    save(fig, 'Figure10')

if __name__ == '__main__':
    which = [s.strip() for s in os.environ.get('R3_FIGS', '4,7,8,10').split(',')]
    for k, f in (('4', fig4), ('7', fig7), ('8', fig8), ('10', fig10)):
        if k in which: f()
