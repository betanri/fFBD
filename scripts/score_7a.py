#!/usr/bin/env python3
"""score_7a.py OUT_PREFIX REP...: test 7a scored against the true ages (every fossil at its true age, scripts_v4).
Arms 1-2: RevBayes full DNA (dna_v4/rREP_pt_{one,gene}_v4_c1..4.log, 25% burn-in per chain, chains pooled).
Arms 3-6: fFBD on 23 ('few') or 1,000 ('many') genes, one model or by gene, bootstrap errors scaled to the ML length ('same') or not ('plain'),
reps/rREP/ffbd_pt/ARM_s1/2.log. Arm 7: exact branch lengths, reps/rREP/pt_ffbd/exact_s1/2.log. fFBD: 10% burn-in per chain.
True ages: the simulated tree reps/rREP/initial.nwk; nodes: the age_n* columns (extant_nodes.Rev).
Writes OUT_PREFIX_nodes.tsv (every node, arm) and OUT_PREFIX_trees.tsv (per tree and arm), prints the summary."""
import re, sys, glob
from pathlib import Path
import numpy as np, pandas as pd
T = Path(__file__).resolve().parent.parent; out = sys.argv[1]; reps = sys.argv[2:]

def tree_ages(nw):
    toks = re.findall(r'[(),;]|[^(),;]+', nw.strip()); i = 0
    def parse():
        nonlocal i
        if toks[i] == '(':
            kids = []; i += 1
            while True:
                kids.append(parse())
                if toks[i] == ',': i += 1; continue
                i += 1; break
            lab = ''
            if toks[i] not in '(),;': lab = toks[i]; i += 1
            return [kids, float(lab.split(':')[1]) if ':' in lab else 0.0, None]
        lab = toks[i]; i += 1; nm, _, b = lab.partition(':')
        return [None, float(b) if b else 0.0, nm]
    root = parse(); nodes = []
    def walk(n, depth):
        k, b, nm = n; d = depth + b
        if k is None: return {nm}, d, [(nm, d)]
        tips = set(); allt = []
        for c in k:
            s, _, a = walk(c, d); tips |= s; allt += a
        nodes.append((frozenset(tips), d)); return tips, d, allt
    _, _, tips = walk(root, 0.0)
    h = max(d for nm, d in tips if not nm.startswith('FOSSIL'))
    return [(s, h - d) for s, d in nodes]

def truth(r):
    d = T / f'reps/r{r}'; N = tree_ages((d / 'initial.nwk').read_text())
    out = {}
    for l in (d / 'pt_ffbd/extant_nodes.Rev').read_text().splitlines():
        m = re.match(r'clade_(n\d+)\s*=\s*clade\((.*)\)', l)
        if not m: continue
        s = set(re.findall(r'"([^"]+)"', m.group(2)))
        out['age_' + m.group(1)] = [a for t, a in sorted(N, key=lambda x: len(x[0])) if s <= t][0]  # smallest clade holding them = their MRCA
    return out

def hpd(x, p=.95):
    x = np.sort(x); n = len(x); k = int(np.floor(p * n)); w = x[k:] - x[:n - k]; j = np.argmin(w); return x[j], x[j + k]

def load(files, frac):
    L = []
    for f in files:
        try: d = pd.read_csv(f, sep='\t', comment='#')
        except Exception: continue
        if len(d) < 20: continue
        L.append(d.iloc[int(len(d) * frac):])
    return L

ARMS = {'1 DNA, 23 genes, one model': ('dna', 'one'), '2 DNA, 23 genes, by gene': ('dna', 'gene'),
        '3 fFBD, 23 genes, one model': ('ff', 'few_one_same'), '4 fFBD, 23 genes, by gene': ('ff', 'few_gene_same'),
        '5 fFBD, 1,000 genes, one model': ('ff', 'many_one_same'), '6 fFBD, 1,000 genes, by gene': ('ff', 'many_gene_same'),
        '7 fFBD, exact branch lengths': ('exact', ''),
        '3p plain errors': ('ff', 'few_one_plain'), '4p plain errors': ('ff', 'few_gene_plain'),
        '5p plain errors': ('ff', 'many_one_plain'), '6p plain errors': ('ff', 'many_gene_plain')}
R = []; G = []
for r in reps:
    tr = truth(r)
    for arm, (kind, nm) in ARMS.items():
        if kind == 'dna': fs = sorted(glob.glob(str(T / f'dna_v4/r{r}_pt_{nm}_v4_c?.log'))); L = load(fs, .25)
        elif kind == 'ff': L = load([T / f'reps/r{r}/ffbd_pt/{nm}_s{s}.log' for s in (1, 2)], .1)
        else: L = load([T / f'reps/r{r}/pt_ffbd/exact_s{s}.log' for s in (1, 2)], .1)
        if not L: continue
        D = pd.concat(L); gens = [int(l.iloc[-1, 0]) for l in L]
        for c, a in tr.items():
            if c not in D.columns: continue
            x = D[c].values; lo, hi = hpd(x); m = np.median(x)
            sp = max(np.median(l[c]) for l in L) - min(np.median(l[c]) for l in L)
            R.append(dict(rep=r, arm=arm, node=c, true=a, med=m, lo=lo, hi=hi, err=m - a, cov=lo <= a <= hi, width=hi - lo,
                          chain_spread_sd=sp / max(np.std(x), 1e-9)))
        G.append(dict(rep=r, arm=arm, chains=len(L), samples=len(D), last_gen_min=min(gens)))
N = pd.DataFrame(R); N.to_csv(f'{out}_nodes.tsv', sep='\t', index=False, float_format='%.4f')
P = N.groupby(['rep', 'arm']).agg(err=('err', lambda e: e.abs().mean()), sgn=('err', 'mean'), cov=('cov', 'mean'), width=('width', 'mean'),
                                  spread=('chain_spread_sd', 'max'), nodes=('err', 'size')).reset_index().merge(pd.DataFrame(G), on=['rep', 'arm'])
P.to_csv(f'{out}_trees.tsv', sep='\t', index=False, float_format='%.4f')
full = P.groupby('rep').arm.nunique(); ok = full[full == full.max()].index
S = P[P.rep.isin(ok)].groupby('arm').agg(trees=('rep', 'size'), err=('err', 'mean'), sgn=('sgn', 'mean'), cov=('cov', 'mean'), width=('width', 'mean'), worst_spread=('spread', 'max'))
print(f'trees with every arm: {len(ok)} ({", ".join("r" + str(x) for x in ok)})'); print(S.round(3).to_string())
W = P[P.rep.isin(ok)].pivot(index='rep', columns='arm', values='err')
for a, b in [('6 fFBD, 1,000 genes, by gene', '2 DNA, 23 genes, by gene'), ('5 fFBD, 1,000 genes, one model', '1 DNA, 23 genes, one model'),
             ('6 fFBD, 1,000 genes, by gene', '1 DNA, 23 genes, one model'), ('3 fFBD, 23 genes, one model', '1 DNA, 23 genes, one model'),
             ('4 fFBD, 23 genes, by gene', '2 DNA, 23 genes, by gene')]:
    d = W[a] - W[b]; print(f'{a} minus {b}: {d.mean():+.3f} Myr (se {d.std(ddof=1) / np.sqrt(len(d)):.3f}); first lower in {(d < 0).sum()} of {len(d)} trees')
