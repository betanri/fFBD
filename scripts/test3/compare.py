#!/usr/bin/env python3
"""compare.py [SET] [--fetch] [--burnin 0.1]: test 3a, fFBD against MrBayes 3.2.7 and RevBayes 1.3.2 on one data set (default bears).

Reads (relative to this folder):
  SET/ffbd/run_c1.log, run_c2.log                           fFBD (--log-fossils): node ages, fossil ages, sampled ancestors
  SET/revbayes_out/c1.log, c2.log                           RevBayes: node ages, fossil ages (fossil_age[i]), num_samp_anc
  SET/revbayes_out/c1.tree_table.tsv, c2.tree_table.tsv     RevBayes trees (scripts/tree_table.py): sampled ancestor of each fossil
  SET/mrbayes_out/run1.tree_table.tsv, run2.tree_table.tsv  MrBayes trees (scripts/tree_table.py): every quantity
--fetch first copies the RevBayes and MrBayes files from the cluster folder named by the TEST3_REMOTE variable (host:folder).
For each quantity: the mean of each program (both chains pooled after the burn-in), its Monte Carlo standard error
(from the effective sample size, Geyer's initial positive sequence), and z = (mean_a - mean_b) / sqrt(se_a^2 + se_b^2)
for each pair of programs and between the two chains of each program. With the same model, |z| should be below about 3
and the root mean square of z near 1. Writes SET/compare_results.txt.
"""
import os, subprocess, sys
import numpy as np

argv = sys.argv[1:]; BURN = 0.1
if '--burnin' in argv: i = argv.index('--burnin'); BURN = float(argv[i + 1]); del argv[i:i + 2]
args = [a for a in argv if not a.startswith('--')]
SET = args[0] if args else 'bears'
HERE = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(HERE, SET)
REMOTE = os.environ.get('TEST3_REMOTE', 'cluster:test3') + f'/{SET}'

if '--fetch' in sys.argv:
    for sub, files in (('revbayes_out', ['c1.log', 'c2.log', 'c1.tree_table.tsv', 'c2.tree_table.tsv', 'c1.out', 'c2.out']),
                       ('mrbayes_out', ['run1.tree_table.tsv', 'run2.tree_table.tsv', 'mb.log', 'run.run1.p', 'run.run2.p']),
                       ('mrbayes_default_out', ['run1.tree_table.tsv', 'run2.tree_table.tsv', 'mb.log']),
                       ('mrbayes_noext_out', ['run1.tree_table.tsv', 'run2.tree_table.tsv', 'mb.log'])):
        os.makedirs(f'{D}/{sub}', exist_ok=True)
        for f in files:
            subprocess.run(['scp', '-q', '-o', 'BatchMode=yes', f'{REMOTE}/{sub}/{f}', f'{D}/{sub}/{f}'], stderr=subprocess.DEVNULL)

nodes, fossils = [], []
for line in open(f'{D}/model.tsv'):
    k, _, v = line.rstrip('\n').partition('\t')
    if k.startswith('node_'): nodes.append(k[5:])
    if k.startswith('constraint_'): fossils += v.split(',')
living = set(v for line in open(f'{D}/model.tsv') if line.startswith('node_root') for v in line.rstrip('\n').split('\t')[1].split(','))
fossils = sorted(set(fossils) - living)
fl = [l.rstrip('\n').split('\t')[1].split(',') for l in open(f'{D}/model.tsv') if l.startswith('fossil_list\t')]
if fl: fossils = sorted(fl[0])
Q = [f'age_{n}' for n in nodes if n != 'root'] + ['num_samp_anc'] + [f'age_{f}' for f in fossils] + [f'sa_{f}' for f in fossils]

def read(path):
    if not os.path.exists(path) or os.path.getsize(path) == 0: return None
    with open(path) as fh: hdr = fh.readline().rstrip('\n').split('\t')
    x = np.loadtxt(path, delimiter='\t', skiprows=1, ndmin=2)
    if len(x) < 20: return None
    x = x[int(BURN * len(x)):]
    return {h: x[:, i] for i, h in enumerate(hdr)}

def ess(x):
    x = np.asarray(x, float); n = len(x); x = x - x.mean()
    if n < 10 or not np.any(x): return float(n)
    f = np.fft.rfft(x, 2 * n); ac = np.fft.irfft(f * np.conj(f))[:n]; ac /= ac[0]
    s = 0.0
    for k in range(1, n - 1, 2):
        p = ac[k] + ac[k + 1]
        if p < 0: break
        s += p
    return n / (1 + 2 * s)

def chains(prog):
    """list (one per chain) of dict quantity -> samples"""
    out = []
    if prog == 'fFBD':
        for c in (1, 2):
            d = read(f'{D}/ffbd/run_c{c}.log')
            if d: out.append({q: d[q] for q in Q if q in d})
    elif prog == 'RevBayes':
        rbf = [l.split('\t')[0] for l in open(f'{D}/revbayes/taxa.tsv').read().split('\n')[1:] if l and float(l.split('\t')[2]) > 0]
        for c in (1, 2):
            d = read(f'{D}/revbayes_out/c{c}.log'); t = read(f'{D}/revbayes_out/c{c}.tree_table.tsv')
            if not d: continue
            e = {q: d[q] for q in Q if q in d and not q.startswith('sa_')}
            for i, f in enumerate(rbf, 1):
                if f'fossil_age[{i}]' in d: e[f'age_{f}'] = d[f'fossil_age[{i}]']
            if t: e.update({q: t[q] for q in Q if q.startswith('sa_') and q in t})
            out.append(e)
    else:   # MrBayes: default moves (mrbayes_out, or mrbayes_default_out), or MB-noext: ExtSprClock off (mrbayes_noext_out)
        sub = 'mrbayes_noext_out' if prog == 'MB-noext' else ('mrbayes_out' if os.path.exists(f'{D}/mrbayes_out/run1.tree_table.tsv') else 'mrbayes_default_out')
        for c in (1, 2):
            d = read(f'{D}/{sub}/run{c}.tree_table.tsv')
            if d: out.append({q: d[q] for q in Q if q in d})
    return out

def summ(chs, q):
    """pooled mean, se, ess; and the z between the two chains"""
    xs = [c[q] for c in chs if q in c]
    if not xs: return None
    m = [x.mean() for x in xs]; e = [ess(x) for x in xs]; v = [x.var() for x in xs]
    se = [np.sqrt(vi / max(ei, 1.0)) for vi, ei in zip(v, e)]
    n = [len(x) for x in xs]; mean = sum(mi * ni for mi, ni in zip(m, n)) / sum(n)
    # pooled standard error: chains weighted by length
    sep = np.sqrt(sum((ni / sum(n)) ** 2 * si ** 2 for ni, si in zip(n, se)))
    zc = (m[0] - m[1]) / np.sqrt(se[0] ** 2 + se[1] ** 2) if len(xs) == 2 and se[0] + se[1] > 0 else np.nan
    return mean, sep, sum(e), zc, len(xs)

progs = ['fFBD', 'MrBayes', 'RevBayes', 'MB-noext']
data = {p: chains(p) for p in progs}
S = {p: {q: summ(data[p], q) for q in Q} if data[p] else {} for p in progs}
def z(a, b, q):
    A, B = S[a].get(q), S[b].get(q)
    if not A or not B: return np.nan
    d = np.sqrt(A[1] ** 2 + B[1] ** 2)
    return (A[0] - B[0]) / d if d > 0 else (0.0 if abs(A[0] - B[0]) < 1e-9 else np.inf)
pairs = [('fFBD', 'MrBayes'), ('RevBayes', 'MrBayes'), ('fFBD', 'RevBayes'), ('fFBD', 'MB-noext')]
# optional exact answer (small cases: SET/exact.tsv from scripts/exact_win.cpp, columns case quantity mean se)
if os.path.exists(f'{D}/exact.tsv'):
    S['exact'] = {}
    for line in open(f'{D}/exact.tsv'):
        p = line.split()
        if len(p) == 4: S['exact'][p[1]] = (float(p[2]), float(p[3]), np.inf, np.nan, 0)
    data['exact'] = []
    pairs += [('fFBD', 'exact'), ('MrBayes', 'exact'), ('RevBayes', 'exact'), ('MB-noext', 'exact')]
cols = progs + (['exact'] if 'exact' in S else [])
L = [f'Test 3a, {SET}: no data, fixed FBD rates and root age, fossil age windows. Burn-in {BURN:.0%} of each chain.',
     'Chains: ' + ', '.join(f'{p} {len(data[p])}' for p in progs) + '. Columns: mean (Monte Carlo SE) [pooled ESS]; z between programs; zc = z between the two chains of each program. MrBayes = its default moves; MB-noext = MrBayes with ExtSprClock off.', '']
fmt = lambda s: (f'{s[0]:9.4f} ({s[1]:.4f}) [{s[2]:7.0f}]' if np.isfinite(s[2]) else f'{s[0]:9.4f} ({s[1]:.4f})          ') if s else f'{"-":>27s}'
L.append(f'{"quantity":32s} ' + ' '.join(f'{p:>27s}' for p in cols) + ' ' + ' '.join(f'{a[:4]}-{b[:4]:>4s}' for a, b in pairs) + '  zc fFBD  zc MB  zc RB zc MBnx')
for q in Q:
    zs = [z(a, b, q) for a, b in pairs]
    zc = [S[p][q][3] if S[p].get(q) else np.nan for p in progs]
    L.append(f'{q:32s} ' + ' '.join(fmt(S[p].get(q)) for p in cols) + ' ' + ' '.join(f'{x:9.2f}' for x in zs) + ' ' + ' '.join(f'{x:7.2f}' for x in zc))
L.append('')
groups = {'node ages': [q for q in Q if q.startswith('age_') and q[4:] in nodes], 'fossil ages': [q for q in Q if q.startswith('age_') and q[4:] in fossils],
          'sampled ancestors (number and each fossil)': ['num_samp_anc'] + [q for q in Q if q.startswith('sa_')]}
for g, qs in groups.items():
    for a, b in pairs:
        zz = np.array([z(a, b, q) for q in qs]); zz = zz[np.isfinite(zz)]
        if len(zz): L.append(f'{g:44s} {a} vs {b}: RMS z {np.sqrt(np.mean(zz ** 2)):.2f}, max |z| {np.max(np.abs(zz)):.2f} over {len(zz)}')
for p in progs:
    if S[p]:
        e = [S[p][q][2] for q in groups['node ages'] if S[p].get(q)]
        L.append(f'{p}: smallest pooled ESS of a node age {min(e):.0f}')
txt = '\n'.join(L) + '\n'
open(f'{D}/compare_results.txt', 'w').write(txt); print(txt)
