#!/usr/bin/env python3
"""Figure of test 4e (tip dating), from the result files in validation/:

  tipdate_bears_ages.tsv                 bears: fFBD (Normal term and exact morphology likelihood) against RevBayes
  tipdate_sim_clade_ages.tsv             10 simulated data sets: fFBD against the true ages, clade by clade
  tipdate_tetraodontiformes_vs_troyer.tsv  Tetraodontiformes: fFBD (three sources of fossil placements) against Troyer et al. 2022

  python3 scripts/tipdate_figure.py [validation]   -> validation/tipdate_validation.png
"""
import sys, os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

V = sys.argv[1] if len(sys.argv) > 1 else 'validation'
BLUE, GREY, ORANGE, GREEN, RED = '#2a6fdb', '#8a8a8a', '#e8743b', '#1aa27a', '#c23b3b'
plt.rcParams.update({'font.size': 10})
fig, ax = plt.subplots(1, 3, figsize=(19, 7.2), gridspec_kw={'width_ratios': [1, 1, 1.15]})

def style(a):
    for s in ('top', 'right'): a.spines[s].set_visible(False)
    a.grid(alpha=.25, lw=.6)

def one2one(a, m):
    a.plot([0, m], [0, m], color=GREY, lw=1, ls='--', zorder=0); a.set_xlim(0, m); a.set_ylim(0, m)

# A. bears
a = ax[0]; d = pd.read_csv(os.path.join(V, 'tipdate_bears_ages.tsv'), sep='\t'); x = d.rb_free_median
for v, c, lab, off in (('ffbd_normal', GREY, 'fFBD, Normal morphology term', -.25),
                       ('ffbd_profile', BLUE, 'fFBD, exact morphology likelihood (default)', .25)):
    y = d[v + '_median']
    a.errorbar(x + off, y, yerr=[y - d[v + '_hpd_lo'], d[v + '_hpd_hi'] - y], fmt='o', color=c, ecolor=c,
               elinewidth=1.2, ms=6, mec='white', label=lab)
a.errorbar(x, x, xerr=[x - d.rb_free_hpd_lo, d.rb_free_hpd_hi - x], fmt='none', ecolor=GREEN, elinewidth=1, alpha=.6,
           label='RevBayes 95% HPD (horizontal)')
diff = (d.ffbd_profile_median - x).abs()
one2one(a, 45); style(a); a.legend(frameon=False, loc='upper left', fontsize=9)
a.set_xlabel('RevBayes total-evidence FBD, median (Ma)'); a.set_ylabel('fFBD tip dating, median and 95% HPD (Ma)')
a.set_title('A. Bears: same matrix, same model\n7 clades of living bears; default %.1f Ma from RevBayes on average'
            % diff.mean(), loc='left', fontsize=10)

# B. simulations
a = ax[1]; d = pd.read_csv(os.path.join(V, 'tipdate_sim_clade_ages.tsv'), sep='\t')
inside = (d.true_age >= d.profile_hpd_lo) & (d.true_age <= d.profile_hpd_hi)
a.scatter(d.true_age[inside], d.profile_median[inside], s=14, color=BLUE, alpha=.6, lw=0,
          label='true age inside the 95%% HPD (%d)' % inside.sum())
a.scatter(d.true_age[~inside], d.profile_median[~inside], s=16, color=ORANGE, alpha=.9, lw=0,
          label='outside (%d)' % (~inside).sum())
crown = d[d.clade.str.startswith('crown')]
a.scatter(crown.true_age, crown.normal_median, s=34, marker='x', color=GREY, lw=1.2,
          label='crown of the living species, Normal term')
a.scatter(crown.true_age, crown.profile_median, s=34, facecolor='none', edgecolor=RED, lw=1.2,
          label='crown of the living species, default')
one2one(a, 50); style(a); a.legend(frameon=False, loc='upper left', fontsize=9)
a.set_xlabel('true age (Ma)'); a.set_ylabel('fFBD median (Ma)')
err = (d.profile_median - d.true_age).abs().mean()
a.set_title('B. 10 simulated data sets, known ages (default)\n%d clades: coverage %.0f%%, mean error %.2f Ma'
            % (len(d), 100 * inside.mean(), err), loc='left', fontsize=10)

# C. Tetraodontiformes
a = ax[2]; t = pd.read_csv(os.path.join(V, 'tipdate_tetraodontiformes_vs_troyer.tsv'), sep='\t').iloc[::-1]
yy = np.arange(len(t))
sets = (('troyer', GREEN, 'Troyer et al. 2022, +Plecto (500 posterior trees)', .27),
        ('majority', BLUE, 'fFBD, fossils at the majority placements of those trees', .09),
        ('mcc', ORANGE, 'fFBD, fossils as in their MCC tree', -.09),
        ('ml', GREY, 'fFBD, fossils at the combined ML-tree placements', -.27))
for k, c, lab, off in sets:
    m = t[k + '_median']
    a.errorbar(m, yy + off, xerr=[m - t[k + '_hpd_lo'], t[k + '_hpd_hi'] - m], fmt='o', color=c, elinewidth=1.2,
               ms=4.5, label=lab)
a.set_yticks(yy); a.set_yticklabels(t.group); a.invert_xaxis(); style(a)
a.set_xlabel('crown age (Ma), median and 95% HPD')
a.legend(frameon=False, loc='upper center', bbox_to_anchor=(.45, -.1), ncol=2, fontsize=8.5)
a.set_title('C. Tetraodontiformes, +Plecto (interim): Bannikov et al. 2017 matrix\nagainst Troyer et al. 2022 '
            '(a larger matrix: not like for like)', loc='left', fontsize=10)

fig.suptitle('fFBD tip dating (test 4e)', x=.01, ha='left', fontsize=13)
plt.tight_layout(rect=[0, 0, 1, .96])
plt.savefig(os.path.join(V, 'tipdate_validation.png'), dpi=150)
print('wrote', os.path.join(V, 'tipdate_validation.png'))
