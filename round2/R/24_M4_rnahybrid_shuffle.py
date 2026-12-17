#!/usr/bin/env python3
"""
Round 2 / Phase 4 -- Reviewer 3 M4 (optional analysis): RNAhybrid MFE of the 15 consensus
miRNA-gene pairs versus 1,000 dinucleotide-shuffled versions of the same 3'UTR.
Settings as in the manuscript: -s 3utr_human -m 20000 -b 1.
3'UTR = Ensembl canonical transcript (32/33 lengths identical to Table S4).
"""
import json, random, subprocess, os, zipfile, statistics as st, csv, tempfile
from concurrent.futures import ThreadPoolExecutor

R2 = os.path.join(os.environ.get("BPD_REV", "."), "round2")
RH = f"{R2}/data/env_rnahybrid/bin/RNAhybrid"
OUT = f"{R2}/data/rnahybrid"
random.seed(20261011)
NSHUF = 1000

utr = json.load(open(f"{OUT}/ensembl_canonical_utr3.json"))
s4 = json.load(open(f"{OUT}/tableS4.json"))
s3 = json.load(open(f"{R2}/data/tableS3_pairs.json"))
cons = [(p['mirna'], p['gene']) for p in s3 if str(p['consensus']).lower().startswith('yes')]
assert len(cons) == 15, len(cons)

# mature miRNA sequences from TargetScan 8.0 miR_Family_Info (human rows)
mseq = {}
with zipfile.ZipFile(f"{R2}/data/targets/miR_Family_Info.txt.zip") as z:
    for line in z.read(z.namelist()[0]).decode().splitlines()[1:]:
        f = line.split('\t')
        if len(f) > 4 and f[2] == '9606': mseq[f[3]] = f[4]

def dinuc_shuffle(s, rng):
    """Altschul-Erickson dinucleotide-preserving shuffle (Eulerian walk)."""
    if len(s) < 3: return s
    edges = {}
    for a, b in zip(s, s[1:]): edges.setdefault(a, []).append(b)
    last = s[-1]
    while True:
        # random last-edge tree rooted at the final character
        last_edge = {}
        for v in edges:
            if v != last: last_edge[v] = rng.choice(edges[v])
        # check every vertex reaches `last` through last edges
        ok = True
        for v in last_edge:
            seen, u = set(), v
            while u != last:
                if u in seen or u not in last_edge: ok = False; break
                seen.add(u); u = last_edge[u]
            if not ok: break
        if ok: break
    lists = {}
    for v, outs in edges.items():
        rest = list(outs)
        if v in last_edge: rest.remove(last_edge[v])
        rng.shuffle(rest)
        if v in last_edge: rest.append(last_edge[v])
        lists[v] = rest
    res, u = [s[0]], s[0]
    for _ in range(len(s) - 1):
        u = lists[u].pop(0); res.append(u)
    return ''.join(res)

def run_rh(targets, mirna_seq):
    """targets: list of (name, seq). Returns list of (name, mfe, p) parsed from compact output."""
    with tempfile.TemporaryDirectory() as td:
        tf, qf = f"{td}/t.fa", f"{td}/q.fa"
        with open(tf, 'w') as fh:
            for n, sq in targets: fh.write(f">{n}\n{sq}\n")
        with open(qf, 'w') as fh: fh.write(f">mir\n{mirna_seq}\n")
        r = subprocess.run([RH, "-s", "3utr_human", "-m", "20000", "-b", "1", "-c", "-t", tf, "-q", qf],
                           capture_output=True, text=True, check=True)
    out = []
    for line in r.stdout.strip().splitlines():
        f = line.split(':')
        out.append((f[0], float(f[4]), float(f[5])))
    return out

def one_pair(pair):
    mir, gene = pair
    seq = utr[gene]['utr3']
    rng = random.Random(f"{mir}|{gene}|20261011")
    obs = run_rh([("obs", seq)], mseq[mir])[0]
    shuf = run_rh([(f"s{i}", dinuc_shuffle(seq, rng)) for i in range(NSHUF)], mseq[mir])
    null = [x[1] for x in shuf]
    pct = 100 * sum(n <= obs[1] for n in null) / len(null)          # % of shuffles at least as stable
    pub = next((x for x in s4 if x['mirna'] == mir and x['gene'] == gene), None)
    return dict(mirna=mir, gene=gene, utr_len=len(seq), mfe_obs=obs[1], p_rnahybrid=obs[2],
                mfe_published=float(pub['mfe']) if pub else None, p_published=float(pub['p']) if pub else None,
                null_mean=st.mean(null), null_sd=st.pstdev(null),
                pct_shuffles_as_stable=pct, z=(obs[1] - st.mean(null)) / st.pstdev(null),
                empirical_P=(1 + sum(n <= obs[1] for n in null)) / (len(null) + 1), n_shuffles=len(null))

if __name__ == "__main__":
    with ThreadPoolExecutor(max_workers=7) as ex:
        res = list(ex.map(one_pair, cons))
    res.sort(key=lambda r: r['empirical_P'])
    with open(f"{R2}/tables/R2_M4_rnahybrid_shuffle.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(res[0])); w.writeheader(); w.writerows(res)
    print(f"{'pair':28s} {'len':>6s} {'MFE':>7s} {'pub':>7s} {'null mean':>9s} {'%shuf<=obs':>10s} {'emp P':>7s}")
    for r in res:
        print(f"{r['mirna'].replace('hsa-','')+' '+r['gene']:28s} {r['utr_len']:6d} {r['mfe_obs']:7.1f} {r['mfe_published']:7.1f} "
              f"{r['null_mean']:9.1f} {r['pct_shuffles_as_stable']:10.1f} {r['empirical_P']:7.3f}")
    print(f"\nMFE reproduced exactly for {sum(abs(r['mfe_obs']-r['mfe_published'])<0.05 for r in res)}/15 pairs")
    print(f"median percentile (shuffles at least as stable as observed): {st.median(r['pct_shuffles_as_stable'] for r in res):.1f}%")
    print(f"pairs with empirical P < 0.05: {sum(r['empirical_P'] < 0.05 for r in res)}/15")
    json.dump(res, open(f"{OUT}/shuffle_results.json", "w"), indent=1)
