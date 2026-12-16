#!/usr/bin/env python3
"""mb_checks_compare.py: test 3a, MrBayes 3.2.7 with its default moves and with ExtSprClock off (job t3a_mbchecks) on the 4 small cases
with an exact answer: four and six (one age per fossil; exact.tsv of test 3b) and four_win and six_win (windows; tiny/*/exact.tsv).
Reads mb_checks_out/CASE_MOVES/run{1,2}.tree_table.tsv (2 runs of 20M generations, 10% burn-in); writes mb_checks_out/compare.txt."""
import os, numpy as np
H = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EX3b = __import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '..', 'revbayes_moves', 'exact.tsv')
def ess(x):
    x = x - x.mean(); n = len(x); f = np.fft.rfft(x, 2 * n); ac = np.fft.irfft(f * np.conj(f))[:n]; ac /= ac[0]; s = 0
    for k in range(1, n - 1, 2):
        if ac[k] + ac[k + 1] < 0: break
        s += ac[k] + ac[k + 1]
    return n / (1 + 2 * s)
def exact(c):
    e = {}
    src = EX3b if c in ('four', 'six') else f'{H}/tiny/{c}/exact.tsv'
    for l in open(src):
        p = l.split()
        if len(p) == 4 and p[0] == c: e[{'sa': 'num_samp_anc'}.get(p[1], p[1].replace('n_', 'age_'))] = (float(p[2]), float(p[3]))
    return e
L = ['MrBayes 3.2.7, default moves vs ExtSprClock off, against the exact answer. 2 runs x 20M generations, 10% burn-in.',
     'Columns: quantity, exact (SE), default mean (SE) z, ExtSprClock off mean (SE) z.']
summ = []
for c in ('four', 'six', 'four_win', 'six_win'):
    e = exact(c); res = {}
    for mv in ('default', 'noext'):
        cols = None; xs = []
        for r in (1, 2):
            f = f'{H}/mb_checks_out/{c}_{mv}/run{r}.tree_table.tsv'
            hdr = open(f).readline().rstrip('\n').split('\t'); x = np.loadtxt(f, skiprows=1, ndmin=2); xs.append(x[len(x) // 10:]); cols = hdr
        res[mv] = {}
        for q in e:
            if q not in cols: continue
            i = cols.index(q); m = []; v = []
            for x in xs: m.append(x[:, i].mean()); v.append(x[:, i].var() / max(ess(x[:, i]), 1))
            res[mv][q] = (np.mean(m), np.sqrt(sum(v)) / 2)
    L.append(f'\n{c}')
    zs = {'default': [], 'noext': []}
    for q, (em, es) in e.items():
        row = f'  {q:16s} {em:9.4f} ({es:.4f})'
        for mv in ('default', 'noext'):
            if q not in res[mv]: continue
            m, s = res[mv][q]; z = (m - em) / np.hypot(s, es); zs[mv].append(z)
            row += f'   {m:9.4f} ({s:.4f}) z {z:8.2f}'
        L.append(row)
    for mv in ('default', 'noext'):
        z = np.array(zs[mv]); summ.append(f'{c:9s} {mv:8s} RMS z {np.sqrt((z**2).mean()):7.2f}  max |z| {abs(z).max():7.2f}  over {len(z)}')
L += ['\nSummary'] + summ
open(f'{H}/mb_checks_out/compare.txt', 'w').write('\n'.join(L) + '\n'); print('\n'.join(L))
