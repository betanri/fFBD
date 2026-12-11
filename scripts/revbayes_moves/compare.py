#!/usr/bin/env python3
"""compare.py: fFBD (ff/) and RevBayes (out/; the last word names the move switched off, or the only tree-swap move left on) against the exact answer (exact.tsv) for the cases of make.py"""
import numpy as np, glob, re
ex = {}
for l in open('exact.tsv'): c, q, m, s = l.split('\t'); ex[c, q] = (float(m), float(s))
def se(v, b=40): k = len(v)//b; return np.array([v[i*k:(i+1)*k].mean() for i in range(b)]).std(ddof=1)/b**.5
def show(lab, c, files, cols):
    X = [np.genfromtxt(f, names=True, delimiter='\t', deletechars='') for f in files]; o = []
    for q, n in cols: v = np.concatenate([x[n][len(x)//50:] for x in X]); m, s = ex[c, q]; o.append('%s %.3f/%.3f z %+.1f' % (q, v.mean(), m, (v.mean()-m)/(s*s+se(v)**2)**.5))
    print(f'{c}\t{lab}\t' + ' | '.join(o))
for c in ('one_wide', 'two', 'two_old', 'nested', 'four', 'six', 'single2'):
    show('fFBD', c, [f'ff/{c}.log'], (('n_AB', 'age_n_AB'), ('n_ABC', 'age_n_ABC'), ('n_DE', 'age_n_DE'), ('sa', 'num_samp_anc')))
    G = {}
    for f in glob.glob(f'out/{c}_*_?.log'):
        m = re.match(rf'out/{c}_(pt|rng)_(\w+)_\d\.log', f)
        if m: G.setdefault(m.groups(), []).append(f)
    for k in sorted(G): show('RevBayes ' + ' '.join(k), c, sorted(G[k]), [(q, q) for q in ('n_AB', 'n_ABC', 'n_DE', 'sa')])
