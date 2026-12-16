#!/usr/bin/env python3
"""mb_exact_check.py: MrBayes 3.2.7 on cases four and six of test 3b (one age per fossil) against the exact answer
(fFBD_nni_wt/scripts/revbayes_moves/exact.tsv). Reads mb_exact_out/CASE.run{1,2}.tree_table.tsv; writes mb_exact_out/check.txt."""
import os, sys
import numpy as np
H = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.argv = [sys.argv[0]]
EX = __import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '..', 'revbayes_moves', 'exact.tsv')
ex = {}
for l in open(EX):
    p = l.split()
    if len(p) == 4: ex[(p[0], p[1])] = (float(p[2]), float(p[3]))
def ess(x):
    x = x - x.mean(); n = len(x); f = np.fft.rfft(x, 2 * n); ac = np.fft.irfft(f * np.conj(f))[:n]; ac /= ac[0]; s = 0
    for k in range(1, n - 1, 2):
        if ac[k] + ac[k + 1] < 0: break
        s += ac[k] + ac[k + 1]
    return n / (1 + 2 * s)
L = ['MrBayes 3.2.7 (2 runs, 20M generations, 10% burn-in) against the exact answer of test 3b. z uses both Monte Carlo errors.']
for c in ('four', 'six'):
    runs = []
    for r in (1, 2):
        f = f'{H}/mb_exact_out/{c}.run{r}.tree_table.tsv'
        hdr = open(f).readline().rstrip('\n').split('\t'); x = np.loadtxt(f, skiprows=1, ndmin=2); x = x[len(x) // 10:]
        runs.append({h: x[:, i] for i, h in enumerate(hdr)})
    for q, e in (('age_AB', 'n_AB'), ('age_ABC', 'n_ABC'), ('age_DE', 'n_DE'), ('num_samp_anc', 'sa')):
        xs = [r[q] for r in runs]; m = np.mean([x.mean() for x in xs]); se = np.sqrt(sum(x.var() / ess(x) for x in xs)) / 2
        em, es = ex[(c, e)]
        L.append(f'{c}\t{q}\tMrBayes {m:.4f} ({se:.4f})\texact {em:.4f} ({es:.4f})\tz {(m - em) / np.hypot(se, es):+.2f}')
open(f'{H}/mb_exact_out/check.txt', 'w').write('\n'.join(L) + '\n'); print('\n'.join(L))
