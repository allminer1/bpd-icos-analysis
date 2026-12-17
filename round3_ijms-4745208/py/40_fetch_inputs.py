# -*- coding: utf-8 -*-
"""Round 3 (ijms-4745208): public inputs of the new analyses. The small derived files are already in data/ (checksums in data/SHA256SUMS.txt),
so the R and Python scripts run without this step. Run it only to re-create them from the sources, or to fetch the single-cell libraries that
py/45_music_reference.py needs (not kept in data/: about 12 x 3 files).
  python py/40_fetch_inputs.py check            verify data/ against data/SHA256SUMS.txt (no network)
  python py/40_fetch_inputs.py gse271413 DIR    download the 12 reference libraries of GSE271413 into DIR (then: GSE271413_DIR=DIR)
  python py/40_fetch_inputs.py lengths          rebuild data/GSE220135_gene_relative_length_from_NCBI_counts_TPM.csv
  python py/40_fetch_inputs.py targetscan       rebuild data/TargetScan80_human_3families_summary_counts.tsv
Sources (retrieved 17 December 2026 in the cloud session; check an address before relying on it):
  * Cho et al., Sci. Rep. 2023, 13, 12262, Supplementary Information file 1 (Tables S1-S13) -> data/Cho2023_SciRep_MOESM1_TableS1-S13.xlsx
    (downloaded from the article page; day-14 infant records with methylation-derived cell proportions and infection status are in Table S1)
  * GSE220135, NCBI-generated RNA-seq matrices (GEO "RNA-seq raw counts matrix" and "TPM normalized counts matrix", GRCh38.p13)
  * TargetScan 8.0, Summary_Counts.all_predictions.txt (human rows, species 9606; families let-7-5p/98-5p, miR-27-3p, miR-182-5p)
  * GSE271413 (Olaloye et al., Sci. Transl. Med. 2025): 10x 5' gene-expression libraries listed in data/GSE271413_reference_libraries.json
"""
import os, sys, json, gzip, hashlib, io, zipfile, urllib.request
import numpy as np, pandas as pd
REV = os.environ.get('BPD_REV', '.'); R3 = f'{REV}/round3_ijms-4745208'; D = f'{R3}/data'
GEO_COUNTS = 'https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=GSE220135&format=file&file=GSE220135_{}_GRCh38.p13_NCBI.tsv.gz'
TS_URL = 'https://www.targetscan.org/vert_80/vert_80_data_download/Summary_Counts.all_predictions.txt.zip'
def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''): h.update(b)
    return h.hexdigest()
def get(url, dest):
    print('GET', url); urllib.request.urlretrieve(url, dest); print('   ->', dest, os.path.getsize(dest), 'bytes')
cmd = sys.argv[1] if len(sys.argv) > 1 else 'check'
if cmd == 'check':
    bad = 0
    for line in open(f'{D}/SHA256SUMS.txt'):
        h, name = line.split(); p = f'{D}/{name}'
        ok = os.path.exists(p) and sha(p) == h; bad += not ok; print('ok  ' if ok else 'DIFF', name)
    sys.exit(1 if bad else 0)
elif cmd == 'gse271413':
    dest = sys.argv[2]; os.makedirs(dest, exist_ok=True)
    for lib in json.load(open(f'{D}/GSE271413_reference_libraries.json')):
        g = lib['gsm']
        for f in lib['files']:
            if not os.path.exists(f'{dest}/{f}'): get(f'https://ftp.ncbi.nlm.nih.gov/geo/samples/{g[:-3]}nnn/{g}/suppl/{f}', f'{dest}/{f}')
elif cmd == 'lengths':
    # TPM = (count / L) / sum(count / L) * 1e6, so count / TPM = L x (a constant of the sample): the per-gene median of that ratio, scaled to
    # median 1 over genes, is a relative gene length. Used by R/40 to compute TPM for the 68 day-14 libraries from the depositors' counts.
    raw, tpm = f'{D}/GSE220135_raw_counts_GRCh38.p13_NCBI.tsv.gz', f'{D}/GSE220135_norm_counts_TPM_GRCh38.p13_NCBI.tsv.gz'
    if not os.path.exists(raw): get(GEO_COUNTS.format('raw_counts'), raw)
    if not os.path.exists(tpm): get(GEO_COUNTS.replace('rnaseq_counts', 'rnaseq_counts').format('norm_counts_TPM'), tpm)
    C = pd.read_csv(raw, sep='\t', index_col=0); T = pd.read_csv(tpm, sep='\t', index_col=0); T = T.loc[C.index, C.columns]
    ratio = (C / T).where((C >= 10) & (T > 0)); ratio = ratio / ratio.median(axis=0)             # remove the sample constant
    rel = ratio.median(axis=1).dropna(); rel = rel / rel.median()
    old = pd.read_csv(f'{D}/GSE220135_gene_relative_length_from_NCBI_counts_TPM.csv')
    out = pd.DataFrame({'entrez': rel.index, 'rel_length': rel.values}).merge(old[['entrez', 'gene_symbol']], on='entrez', how='left')
    print('genes:', len(out), '| Spearman with the stored table:', out.merge(old, on='entrez')[['rel_length_x', 'rel_length_y']].corr(method='spearman').iloc[0, 1])
    out.to_csv(f'{D}/GSE220135_gene_relative_length_from_NCBI_counts_TPM.rebuilt.csv', index=False)
elif cmd == 'targetscan':
    z = f'{D}/Summary_Counts.all_predictions.txt.zip'
    if not os.path.exists(z): get(TS_URL, z)
    t = pd.read_csv(zipfile.ZipFile(z).open('Summary_Counts.all_predictions.txt'), sep='\t')
    fam = {'GAGGUAG': 'let-7-5p/98-5p', 'UCACAGU': 'miR-27-3p', 'UUGGCAA': 'miR-182-5p'}
    t = t[(t['Species ID'] == 9606) & t['miRNA family'].isin(fam)].copy(); t['family'] = t['miRNA family'].map(fam)
    t.to_csv(f'{D}/TargetScan80_human_3families_summary_counts.rebuilt.tsv', sep='\t', index=False); print(len(t), 'rows')
