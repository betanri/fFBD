#!/usr/bin/env python3
"""Test 10c: fFBD tip dating (fossils move, tree of the living species from DNA only) against the published MrBayes ages of
Troyer et al. (2022), every clade of living species found in both; two panels: with and without Troyer's fossil constraints.
Reads validation/tipdate_tetraodontiformes_clades_vs_troyer.tsv (from compare_tipdate.py; sets troyer, con, free);
writes validation/tipdate_tetraodontiformes_clades_vs_troyer.png."""
import os, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
V = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'validation') + os.sep
d = pd.read_csv(V + 'tipdate_tetraodontiformes_clades_vs_troyer.tsv', sep='\t').dropna(subset=['troyer_median'])  # clades with a species missing from Troyer's trees left out
d = d[~d.clade.str.startswith('root')]   # the root (fossils included) is not a clade of living species
P = [('con', "with Troyer's fossil constraints"), ('free', 'no fossil constraints')]
fig, ax = plt.subplots(1, 2, figsize=(12, 5.9), sharex=True, sharey=True)
crown = d[d.clade.str.startswith('94 species')].index[0]   # crown Tetraodontiformes (all living species but the outgroup)
for x, (f, t) in zip(ax, P):
    ov = (d.troyer_hpd_lo <= d[f + '_hpd_hi']) & (d.troyer_hpd_hi >= d[f + '_hpd_lo'])
    for m, c, l in [(ov, '#2a6fdb', 'HPDs overlap'), (~ov, '#e8743b', 'no overlap')]:
        s = d[m]
        x.errorbar(s.troyer_median, s[f + '_median'], xerr=[s.troyer_median - s.troyer_hpd_lo, s.troyer_hpd_hi - s.troyer_median],
                   yerr=[s[f + '_median'] - s[f + '_hpd_lo'], s[f + '_hpd_hi'] - s[f + '_median']], fmt='o', ms=4, color=c, elinewidth=.6,
                   alpha=.8, label='%s (%d)' % (l, m.sum()), mec='white', mew=.5)
    r = d.loc[crown]; x.annotate('crown Tetraodontiformes', (r.troyer_median, r[f + '_median']), xytext=(r.troyer_median - 55, r[f + '_median'] + 30),
                                 fontsize=8, arrowprops=dict(arrowstyle='-', color='grey', lw=.7))
    diff = d[f + '_median'] - d.troyer_median
    x.plot([0, 160], [0, 160], '--', color='grey', lw=1); x.set_xlim(0, 160); x.set_ylim(0, 160); x.grid(alpha=.25)
    x.set_title('fFBD, fossils move, %s (%d clades)\nmean diff %+.1f Ma, median |diff| %.1f Ma' % (t, len(d), diff.mean(), diff.abs().median()),
                fontsize=10, loc='left')
    x.legend(fontsize=8, loc='upper left', frameon=False); x.set_xlabel('MrBayes (Troyer et al. 2022, +Plecto, 500 trees), Ma')
    for sp in ('top', 'right'): x.spines[sp].set_visible(False)
ax[0].set_ylabel('fFBD tip dating, Ma')
fig.suptitle('Tetraodontiformes (Bannikov et al. 2017 matrix; Troyer et al. used a larger one), clades of living species: median and 95% HPD',
             x=.01, ha='left', fontsize=11)
plt.tight_layout(); plt.savefig(V + 'tipdate_tetraodontiformes_clades_vs_troyer.png', dpi=150)
