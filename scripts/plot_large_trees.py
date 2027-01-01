#!/usr/bin/env python3
"""Figure of test 8a: two chains against each other, and fFBD ages against the true ages, for the trees of large_trees.py.
  plot_large_trees.py DIR OUT.png [BURNIN_FRACTION]
DIR holds n1200/truth.tsv, conv_n1200_sup.log, conv_n1200_auto.log and the same for n2400 (two ffbd runs per tree:
from the true tree and from the automatic starting tree). Also prints the error by node age."""
import sys
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
D, out = sys.argv[1], sys.argv[2]
burn = float(sys.argv[3]) if len(sys.argv) > 3 else 0.0
plt.rcParams.update({'font.size': 10.3, 'axes.labelsize': 11, 'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'DejaVu Sans'], 'axes.spines.top': False, 'axes.spines.right': False})
fig, ax = plt.subplots(2, 3, figsize=(10.2, 6.6))
for r, (n, lab) in enumerate((('n1200', '1,153'), ('n2400', '2,478'))):
    tr = dict(l.rstrip().split('\t')[:2] for l in open(f'{D}/{n}/truth.tsv'))
    h = open(f'{D}/conv_{n}_sup.log').readline().rstrip().split('\t')
    A, B = [np.loadtxt(f'{D}/conv_{n}_{k}.log', delimiter='\t', skiprows=1) for k in ('sup', 'auto')]
    A, B = A[int(burn * len(A)):], B[int(burn * len(B)):]
    g = [i for i, c in enumerate(h) if c.startswith('age_n')]
    t = np.array([float(tr.get(h[i], tr.get(h[i].replace('age_', '')))) for i in g])
    C = np.vstack([A, B])[:, g]; a, b, m = np.median(A[:, g], 0), np.median(B[:, g], 0), np.median(C, 0)
    lo, hi = np.percentile(C, [2.5, 97.5], 0); M = max(t.max(), m.max()) * 1.05
    x = ax[r, 0]; x.plot([0, M], [0, M], '--', c='.6', lw=1, zorder=0); x.scatter(a, b, s=6, c='#2a78d6', lw=0, alpha=.5, rasterized=True)
    x.set(xlim=(0, M), ylim=(0, M), xlabel='Chain started from the true tree (Ma)', ylabel=f'{lab} living species\nChain from the automatic tree (Ma)')
    x = ax[r, 1]; x.vlines(t, lo, hi, color='.75', lw=.4, alpha=.6, zorder=1, rasterized=True); x.scatter(t, m, s=6, c='#2a78d6', lw=0, alpha=.5, zorder=2, rasterized=True)
    x.plot([0, M], [0, M], '--', c='.4', lw=1, zorder=3); x.set(xlim=(0, M), ylim=(0, hi.max() * 1.03), xlabel='True age (Ma)', ylabel='fFBD age (Ma)')
    E = [0, 2, 5, 10, 20, 40, 80, 200]; L = ['0-2', '2-5', '5-10', '10-20', '20-40', '40-80', '>80']; e = np.abs(m - t)
    rel = [100 * np.median((e / t)[(t >= p) & (t < q)]) for p, q in zip(E, E[1:])]; mae = [e[(t >= p) & (t < q)].mean() for p, q in zip(E, E[1:])]
    cov = [100 * np.mean(((lo <= t) & (t <= hi))[(t >= p) & (t < q)]) for p, q in zip(E, E[1:])]
    bias = [np.mean((m - t)[(t >= p) & (t < q)]) for p, q in zip(E, E[1:])]
    x = ax[r, 2]; x.plot(L, rel, '-o', c='#2a78d6', ms=5); x.set(yscale='log', ylim=(1, 200), xlabel='True node age (Ma)', ylabel='Median error (% of the true age)')
    x.set_yticks([1, 2, 5, 10, 20, 50, 100], ['1', '2', '5', '10', '20', '50', '100']); x.minorticks_off(); x.tick_params(axis='x', labelsize=8.6)
    print(f'{n}: {len(g)} nodes; mean error {e.mean():.2f} Myr; true age in the 95% interval {100 * np.mean((lo <= t) & (t <= hi)):.1f}%')
    print('  node age (Ma)  nodes  mean error (Myr)  mean signed error (Myr)  median error (% of age)  true age in 95% interval (%)')
    for k, l in enumerate(L): print(f'  {l:>6}  {int(((t >= E[k]) & (t < E[k + 1])).sum()):>5}  {mae[k]:.2f}  {bias[k]:+.2f}  {rel[k]:.1f}  {cov[k]:.1f}')
for x, l in zip(ax.flat, 'ABCDEF'): x.set_title(l, loc='left', fontweight='bold', fontsize=11.4)
fig.tight_layout(); fig.savefig(out, dpi=220)
