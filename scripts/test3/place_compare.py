#!/usr/bin/env python3
"""place_compare.py SET [--burnin 0.1]: test 3b, where each fossil sits, fFBD against RevBayes (2 chains each).

Place of a fossil in a sampled tree: the branch of the fixed tree of living species that its lineage joins. Walk up from the
fossil to the first node with living descendants; the other child of that node holds living clade C; the fossil joins
the branch above C. The branch is named by the living node of model.tsv with members C (n1, n2, ...), by the species when
C is one species, or 'root' when C is every living species (the fossil is on the stem of the whole tree).
Reads SET/ffbd/run_c1.trees, run_c2.trees and SET/revbayes_out/c1.trees, c2.trees (newick in the last column).
For each fossil and each branch it reaches with probability >= 0.02 in either program: the probability in each program,
its Monte Carlo SE (ESS of the 0/1 series, Geyer, per chain), z between programs and between the two chains of each
program; and per fossil the total variation distance (TV) between programs and between chains. Writes SET/place_results.txt.
"""
import os, re, sys
import numpy as np

argv = sys.argv[1:]; BURN = 0.1
if '--burnin' in argv: i = argv.index('--burnin'); BURN = float(argv[i + 1]); del argv[i:i + 2]
SET = argv[0]; HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); D = os.path.join(HERE, SET)
nodes = {}; flist = None
for line in open(f'{D}/model.tsv'):
    k, _, v = line.rstrip('\n').partition('\t')
    if k.startswith('node_'): nodes[frozenset(v.split(','))] = k[5:]
    elif k == 'fossil_list': flist = v.split(',')
living = max(nodes, key=len); nodes[living] = 'root'

def parse(s):
    s = re.sub(r'\[[^\]]*\]', '', s).strip().rstrip(';')
    ch, par, nm = {}, {}, {}; st = []; nid = 0; i = 0; n = len(s)
    while i < n:
        c = s[i]
        if c == '(':
            v = nid; nid += 1; ch[v] = []
            if st: ch[st[-1]].append(v); par[v] = st[-1]
            st.append(v); i += 1
        elif c in ',)':
            if c == ')': st.pop()
            i += 1
        elif c == ':':
            j = i + 1
            while j < n and s[j] not in ',()': j += 1
            i = j
        else:
            j = i
            while j < n and s[j] not in ':,()': j += 1
            lab = s[i:j].strip()
            if lab and s[i - 1] in '(,':
                v = nid; nid += 1; ch[v] = []; nm[v] = lab
                if st: ch[st[-1]].append(v); par[v] = st[-1]
            i = j
    return ch, par, nm

def places(path):
    rows = []
    with open(path) as fh:
        fh.readline()
        for line in fh:
            ch, par, nm = parse(line.rstrip('\n').split('\t')[-1])
            liv = {}
            def L(v):
                if v not in liv: liv[v] = ({nm[v]} & living) if not ch[v] else set().union(*(L(c) for c in ch[v]))
                return liv[v]
            by = {x: v for v, x in nm.items()}; r = {}
            for f in flist:
                v = by[f]
                while not L(par[v]): v = par[v]
                p = par[v]; o = [c for c in ch[p] if c != v]
                C = frozenset().union(*(L(c) for c in o))
                r[f] = nodes.get(C, next(iter(C)) if len(C) == 1 else '?')
            rows.append(r)
    return rows[int(BURN * len(rows)):]

def ess(x):
    x = np.asarray(x, float); n = len(x); x = x - x.mean()
    if n < 10 or not np.any(x): return float(n)
    f = np.fft.rfft(x, 2 * n); ac = np.fft.irfft(f * np.conj(f))[:n]; ac /= ac[0]; s = 0.0
    for k in range(1, n - 1, 2):
        p = ac[k] + ac[k + 1]
        if p < 0: break
        s += p
    return n / (1 + 2 * s)

P = {'fFBD': [f'{D}/ffbd/run_c{c}.trees' for c in (1, 2)], 'RevBayes': [f'{D}/revbayes_out/c{c}.trees' for c in (1, 2)]}
data = {p: [places(f) for f in fs if os.path.exists(f)] for p, fs in P.items()}
def stat(chs, f, b):
    xs = [np.array([r[f] == b for r in c], float) for c in chs]
    m = [x.mean() for x in xs]; se = [np.sqrt(x.var() / max(ess(x), 1.0)) if x.var() > 0 else 0.5 / len(x) for x in xs]
    n = [len(x) for x in xs]; mean = sum(a * k for a, k in zip(m, n)) / sum(n)
    sep = np.sqrt(sum((k / sum(n)) ** 2 * s ** 2 for k, s in zip(n, se)))
    zc = (m[0] - m[1]) / np.sqrt(se[0] ** 2 + se[1] ** 2) if len(xs) == 2 else np.nan
    return mean, sep, zc, m
out = [f'Test 3b, {SET}: where each fossil sits (branch of the tree of living species it joins). Burn-in {BURN:.0%}. '
       + ', '.join(f'{p} {len(c)} chains, {sum(len(x) for x in c)} trees' for p, c in data.items()), '',
       f'{"fossil":10s} {"branch":10s} {"fFBD":>15s} {"RevBayes":>15s} {"z":>7s} {"zc fFBD":>8s} {"zc RB":>7s}']
zs, zcs, tv, tvc = [], {p: [] for p in data}, [], {p: [] for p in data}
both = all(len(c) == 2 for c in data.values())
for f in flist:
    br = sorted({r[f] for c in data.values() for ch in c for r in ch})
    S = {p: {b: stat(c, f, b) for b in br} for p, c in data.items() if c}
    for p in S:
        if len(data[p]) == 2: tvc[p].append(0.5 * sum(abs(S[p][b][3][0] - S[p][b][3][1]) for b in br))
    if both: tv.append(0.5 * sum(abs(S['fFBD'][b][0] - S['RevBayes'][b][0]) for b in br))
    for b in br:
        if max(S[p][b][0] for p in S) < 0.02: continue
        a = S.get('fFBD', {}).get(b); r = S.get('RevBayes', {}).get(b)
        z = (a[0] - r[0]) / np.sqrt(a[1] ** 2 + r[1] ** 2) if a and r and a[1] + r[1] > 0 else np.nan
        if np.isfinite(z): zs.append(z)
        for p in S:
            if np.isfinite(S[p][b][2]): zcs[p].append(S[p][b][2])
        fm = lambda s: f'{s[0]:.3f} ({s[1]:.3f})' if s else '-'
        out.append(f'{f:10s} {b:10s} {fm(a):>15s} {fm(r):>15s} {z:7.2f} {a[2] if a else np.nan:8.2f} {r[2] if r else np.nan:7.2f}')
out.append('')
rms = lambda z: f'RMS z {np.sqrt(np.mean(np.square(z))):.2f}, max |z| {np.max(np.abs(z)):.2f} over {len(z)}' if len(z) else 'none'
if zs: out.append(f'fossil places, fFBD vs RevBayes: {rms(zs)}; TV distance per fossil mean {np.mean(tv):.3f}, max {np.max(tv):.3f}')
for p in data:
    if zcs[p]: out.append(f'fossil places, {p} chain 1 vs 2: {rms(zcs[p])}; TV mean {np.mean(tvc[p]):.3f}, max {np.max(tvc[p]):.3f}')
txt = '\n'.join(out) + '\n'; open(f'{D}/place_results.txt', 'w').write(txt); print(txt)
