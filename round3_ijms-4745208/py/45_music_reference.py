"""Round 3 (ijms-4745208) -- Reviewer 2, comment 2: neonatal single-cell reference for MuSiC.
Source: GSE271413 (Olaloye et al., Sci Transl Med 2025; circulating immune cells of extremely premature infants, 10x 5' GEX).
Libraries used: postnatal samples at 1 week and 1 month (12 libraries), which bracket the day-14 bulk samples.
GEO holds count matrices only (no cell labels), so cells are annotated here:
  QC -> normalise -> 3,000 HVG -> PCA -> neighbours -> Leiden; clusters are labelled from fixed marker panels (lineage level),
  T-cell clusters are re-clustered and called CD4 or CD8 from the fraction of cells with CD8A/CD8B vs CD4 transcripts.
Output for MuSiC (R/46): per subject x cell type pseudobulk count sums and cell numbers, i.e. exactly the summary statistics
that MuSiC::music_basis computes from the cell-level matrix (relative abundance per subject, cross-subject variance, library size).
Coverage of granulocytes and nucleated red cells in the reference is reported, as the reviewer asked.
Run: BPD_REV=... GSE271413_DIR=/path/to/downloaded/files python py/45_music_reference.py
"""
import os, json, re, warnings, gzip, gc
import numpy as np, pandas as pd, scipy.sparse as sp, scipy.io
import scanpy as sc
warnings.filterwarnings('ignore'); sc.settings.verbosity = 0
REV = os.environ.get('BPD_REV', '.'); R3 = f'{REV}/round3_ijms-4745208'
SRC = os.environ.get('GSE271413_DIR', f'{R3}/data/GSE271413'); SEED = 20261217; MAXC = int(os.environ.get('R3_MAX_CELLS_PER_LIBRARY', 4000))
LOG = open(f'{R3}/logs/45_music_reference.log', 'w')
def log(*a):
    s = ' '.join(str(x) for x in a); print(s); LOG.write(s + '\n')
libs = json.load(open(f'{R3}/data/GSE271413_reference_libraries.json'))
ads = []
for L in libs:
    f = {k: next(x for x in L['files'] if k in x) for k in ('barcodes', 'features', 'matrix')}
    X = scipy.io.mmread(gzip.open(f'{SRC}/{f["matrix"]}')).T.tocsr().astype(np.int32)
    feat = pd.read_csv(f'{SRC}/{f["features"]}', sep='\t', header=None); bc = pd.read_csv(f'{SRC}/{f["barcodes"]}', sep='\t', header=None)[0]
    keep = (feat[2] == 'Gene Expression').values if feat.shape[1] > 2 else np.ones(len(feat), bool)
    a = sc.AnnData(X[:, keep], obs=pd.DataFrame(index=L['gsm'] + '_' + bc.values), var=pd.DataFrame(index=feat[1][keep].values))
    a.var_names_make_unique(); infant = re.search(r'GSM\d+_(\d+)_', f['matrix']).group(1)
    a.obs['library'] = L['gsm']; a.obs['infant'] = infant; a.obs['stage'] = L['stage']; nb = a.n_obs
    a.obs['total_counts'] = np.asarray(a.X.sum(axis=1)).ravel(); a.obs['n_genes_by_counts'] = np.asarray((a.X > 0).sum(axis=1)).ravel()
    a.obs['pct_counts_mt'] = 100 * np.asarray(a.X[:, a.var_names.str.startswith('MT-')].sum(axis=1)).ravel() / np.maximum(a.obs.total_counts.values, 1)
    # QC per library; haemoglobin-rich cells have few genes, so the gene floor is low (the reviewer asks about erythroid coverage)
    a = a[(a.obs.n_genes_by_counts >= 200) & (a.obs.total_counts >= 500) & (a.obs.pct_counts_mt < 15)].copy(); nq = a.n_obs
    if a.n_obs > MAXC: a = a[np.sort(np.random.default_rng(SEED).choice(a.n_obs, MAXC, replace=False))].copy()   # memory bound; random, seeded
    ads.append(a); log(f'{L["gsm"]} infant {infant} {L["stage"]}: {nb} barcodes, {nq} after QC, {a.n_obs} used')
A = sc.concat(ads, join='inner'); del ads; gc.collect()
keepg = np.asarray((A.X > 0).sum(axis=0)).ravel() >= 10; A = A[:, keepg].copy(); gc.collect()
log(f'cells used: {A.n_obs} (QC: >= 200 genes, >= 500 UMI, < 15% mitochondrial; at most {MAXC} cells per library); genes detected in >= 10 cells: {A.n_vars}; '
    f'infants: {A.obs.infant.nunique()}; libraries: {A.obs.library.nunique()}')
A.layers['counts'] = A.X.copy(); A.X = A.X.astype(np.float32)
sc.pp.normalize_total(A, target_sum=1e4); sc.pp.log1p(A)
sc.pp.highly_variable_genes(A, n_top_genes=3000, batch_key='library')
sc.tl.pca(A, n_comps=30, mask_var='highly_variable', random_state=SEED)
sc.pp.neighbors(A, n_neighbors=15, n_pcs=30, random_state=SEED); sc.tl.leiden(A, resolution=1.0, random_state=SEED, flavor='igraph', n_iterations=2, key_added='leiden')
MK = {'T': ['CD3D', 'CD3E', 'CD3G', 'TRAC', 'CD2'], 'NK': ['KLRF1', 'NCAM1', 'GNLY', 'NKG7', 'KLRD1'], 'B': ['MS4A1', 'CD79A', 'CD79B', 'CD19'],
      'Plasma': ['JCHAIN', 'MZB1', 'XBP1'], 'Monocyte': ['CD14', 'LYZ', 'FCN1', 'CSF1R', 'VCAN'], 'DC': ['FCER1A', 'CLEC10A', 'CD1C'],
      'pDC': ['LILRA4', 'CLEC4C', 'IL3RA'], 'Neutrophil': ['FCGR3B', 'CSF3R', 'CXCR2', 'CMTM2'], 'Erythroid': ['HBB', 'HBG1', 'HBG2', 'GYPA', 'ALAS2'],
      'Platelet': ['PPBP', 'PF4', 'GP9'], 'HSPC': ['CD34', 'SPINK2', 'CRHBP']}
for k, g in MK.items(): sc.tl.score_genes(A, [x for x in g if x in A.var_names], score_name='s_' + k, random_state=SEED)
cl = A.obs.groupby('leiden')[['s_' + k for k in MK]].mean(); cl.columns = list(MK)
# rule (fixed before looking at the bulk data): lineage = marker panel with the highest mean score, if that score is >= 0.25;
# a cluster whose top panel is erythroid or platelet but which also scores >= 0.25 on a leukocyte panel is a doublet and is dropped
top = cl.idxmax(axis=1); lab = top.where(cl.max(axis=1) >= 0.25, 'Unassigned')
second = cl.drop(columns=['Erythroid', 'Platelet']).max(axis=1)
lab[top.isin(['Erythroid', 'Platelet']) & (second >= 0.25)] = 'Doublet'
A.obs['lineage'] = A.obs.leiden.map(lab).astype(str)
log('\nLeiden clusters (resolution 1.0): mean marker scores and assigned lineage'); log(cl.round(2).assign(lineage=lab, n=A.obs.leiden.value_counts()).to_string())
# CD4 / CD8 within T cells
Tc = A[A.obs.lineage == 'T'].copy()
sc.tl.pca(Tc, n_comps=20, mask_var='highly_variable', random_state=SEED); sc.pp.neighbors(Tc, n_neighbors=15, n_pcs=20, random_state=SEED)
sc.tl.leiden(Tc, resolution=1.5, random_state=SEED, flavor='igraph', n_iterations=2, key_added='tsub')
cnt = Tc.layers['counts']; gi = lambda g: Tc.var_names.get_loc(g)
Tc.obs['cd8pos'] = np.asarray((cnt[:, gi('CD8A')] + cnt[:, gi('CD8B')]).todense()).ravel() > 0
Tc.obs['cd4pos'] = np.asarray(cnt[:, gi('CD4')].todense()).ravel() > 0
Tc.obs['gdpos'] = np.asarray((cnt[:, gi('TRDC')] + cnt[:, gi('TRGC1')]).todense()).ravel() > 0
ts = Tc.obs.groupby('tsub')[['cd8pos', 'cd4pos', 'gdpos']].mean(); ts['n'] = Tc.obs.tsub.value_counts()
ts['call'] = np.where((ts.cd8pos >= 0.30) & (ts.cd8pos > 2 * ts.cd4pos), 'CD8 T', np.where(ts.cd8pos < 0.15, 'CD4 T', 'T mixed'))
log('\nT-cell sub-clusters (resolution 1.5): fraction of cells with CD8A/CD8B, CD4 or TRDC/TRGC1 transcripts, and call'); log(ts.round(2).to_string())
A.obs['celltype'] = A.obs.lineage; A.obs.loc[Tc.obs_names, 'celltype'] = Tc.obs.tsub.map(ts.call).astype(str).values
ct = pd.crosstab(A.obs.infant, A.obs.celltype); log('\nCells per infant and cell type:'); log(ct.to_string())
tot = A.obs.celltype.value_counts(); log('\nCell-type totals: ' + ', '.join(f'{k} {v} ({100*v/A.n_obs:.1f}%)' for k, v in tot.items()))
log(f'COVERAGE: neutrophils {int(tot.get("Neutrophil", 0))} cells ({100*tot.get("Neutrophil", 0)/A.n_obs:.2f}%), erythroid / nucleated red cells {int(tot.get("Erythroid", 0))} cells '
    f'({100*tot.get("Erythroid", 0)/A.n_obs:.2f}%). Whole-blood fractions are estimable only for cell types with enough reference cells.')
# pseudobulk per infant x cell type (>= 20 cells), for the MuSiC basis
C = A.layers['counts'].tocsr(); grp = (A.obs.infant.astype(str) + '|' + A.obs.celltype.astype(str)).values
keys = [k for k, v in pd.Series(grp).value_counts().items() if v >= 20 and not k.endswith(('Unassigned', 'T mixed', 'Doublet'))]
PB = np.column_stack([np.asarray(C[grp == k].sum(axis=0)).ravel() for k in keys])
pd.DataFrame(PB, index=A.var_names, columns=keys).to_csv(f'{R3}/data/R3_music_pseudobulk_counts.csv.gz')
pd.DataFrame({'key': keys, 'infant': [k.split('|')[0] for k in keys], 'celltype': [k.split('|')[1] for k in keys], 'n_cells': [int((grp == k).sum()) for k in keys],
              'sum_counts': PB.sum(axis=0)}).to_csv(f'{R3}/data/R3_music_pseudobulk_groups.csv', index=False)
A.obs[['library', 'infant', 'stage', 'leiden', 'lineage', 'celltype', 'n_genes_by_counts', 'total_counts', 'pct_counts_mt']].to_csv(f'{R3}/data/R3_music_reference_cell_labels.csv.gz')
# marker check of the final labels (mean normalised expression)
chk = ['CD3E', 'CD4', 'CD8A', 'CD8B', 'IL7R', 'CCR7', 'NKG7', 'KLRF1', 'MS4A1', 'CD14', 'FCGR3B', 'HBB', 'PPBP']
mm = pd.DataFrame(np.asarray(A[:, chk].X.todense()), columns=chk).groupby(A.obs.celltype.values).mean()
log('\nMean log-normalised expression of check markers by final label:'); log(mm.round(2).to_string())
mm.to_csv(f'{R3}/tables/R3_MU0_reference_marker_check.csv'); ct.to_csv(f'{R3}/tables/R3_MU0_reference_cells_per_infant.csv')
LOG.close()
