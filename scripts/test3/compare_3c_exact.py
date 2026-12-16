#!/usr/bin/env python3
"""Test 3c: fFBD with --timescale-move and each clock, no data, on the 7 exact cases of test 3b (exact.tsv)."""
import numpy as np
ex = {}
for l in open('exact.tsv'): c, q, m, s = l.split('\t'); ex[c, q] = (float(m), float(s))
def se(v, b=40): k = len(v)//b; return np.array([v[i*k:(i+1)*k].mean() for i in range(b)]).std(ddof=1)/b**.5
Z = []
for c in ('one_wide', 'two', 'two_old', 'nested', 'four', 'six', 'single2'):
    for k in ('exp', 'ln', 'gam', 'igr', 'acln'):
        x = np.genfromtxt(f'ff/{c}_{k}.log', names=True, delimiter='\t', deletechars=''); o = []
        for q, n in (('n_AB', 'age_n_AB'), ('n_ABC', 'age_n_ABC'), ('n_DE', 'age_n_DE'), ('sa', 'num_samp_anc')):
            v = x[n][len(x)//50:]; m, s = ex[c, q]; z = (v.mean()-m)/(s*s+se(v)**2)**.5; Z.append(z); o.append('%s %.3f/%.3f z %+.1f' % (q, v.mean(), m, z))
        print(f'{c}\t{k}\t' + ' | '.join(o))
Z = np.array(Z); print(f'\n{len(Z)} quantities: rms z {np.sqrt((Z**2).mean()):.2f}, largest |z| {abs(Z).max():.1f}, |z| > 3: {(abs(Z) > 3).sum()}')
