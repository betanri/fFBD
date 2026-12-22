#!/usr/bin/env python3
"""Figure of test 10 (tip dating), from the result files in validation/:

  tipdate_bears_ages.tsv                 bears: TD-fFBD (fossils placed, and fossils moving) against RevBayes
  tipdate_sim_free_clade_ages.tsv        10 simulated data sets: TD-fFBD (fossils moving) and RevBayes against the true ages
  tipdate_tetraodontiformes_vs_troyer.tsv  Tetraodontiformes: TD-fFBD default (with and without fossil constraints) against Troyer et al. 2022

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

# A. bears (software check: cytb tree), same fixed tree of living species in both programs
a = ax[0]; d = pd.read_csv(os.path.join(V, 'tipdate_bears_ages.tsv'), sep='\t')
d = d[~d.clade.str.startswith('root')]; x = d.rb_bb_median
for v, c, lab, off in (('ffbd_profile', GREY, 'TD-fFBD, fossils placed (option)', -.25),
                       ('ffbd_free', BLUE, 'TD-fFBD, fossils move (default)', .25)):
    y = d[v + '_median']
    a.errorbar(x + off, y, yerr=[y - d[v + '_hpd_lo'], d[v + '_hpd_hi'] - y], fmt='o', color=c, ecolor=c,
               elinewidth=1.2, ms=6, mec='white', label=lab)
a.errorbar(x, x, xerr=[x - d.rb_bb_hpd_lo, d.rb_bb_hpd_hi - x], fmt='none', ecolor=GREEN, elinewidth=1, alpha=.6,
           label='RevBayes 95% HPD (horizontal)')
diff = (d.ffbd_free_median - x).abs()
one2one(a, 40); style(a); a.legend(frameon=False, loc='upper left', fontsize=9)
a.set_xlabel('RevBayes total-evidence FBD, median (Ma)'); a.set_ylabel('TD-fFBD, median and 95% HPD (Ma)')
a.set_title('A. Bears (software check): same data, model and fixed tree of living species\n'
            '7 clades of living bears; default %.2f Ma from RevBayes on average' % diff.mean(), loc='left', fontsize=10)

# B. simulations: fossils move in both programs, true tree of living species given
a = ax[1]; d = pd.read_csv(os.path.join(V, 'tipdate_sim_free_clade_ages.tsv'), sep='\t')
d = d.drop_duplicates(['rep', 'true_age'])   # the crown row repeats the clade of all living species in each set
inside = (d.true_age >= d.free_hpd_lo) & (d.true_age <= d.free_hpd_hi)
rbin = (d.true_age >= d.revbayes_hpd_lo) & (d.true_age <= d.revbayes_hpd_hi)
a.scatter(d.true_age[inside], d.free_median[inside], s=14, color=BLUE, alpha=.6, lw=0,
          label='TD-fFBD: true age inside the 95%% HPD (%d)' % inside.sum())
a.scatter(d.true_age[~inside], d.free_median[~inside], s=16, color=ORANGE, alpha=.9, lw=0,
          label='TD-fFBD: outside (%d)' % (~inside).sum())
a.scatter(d.true_age, d.revbayes_median, s=10, marker='+', color=GREEN, lw=.8, alpha=.8,
          label='RevBayes medians (coverage %.0f%%)' % (100 * rbin.mean()))
crown = d[d.clade.str.startswith('crown')]
a.scatter(crown.true_age, crown.free_median, s=40, facecolor='none', edgecolor=RED, lw=1.2,
          label='crown of the living species, TD-fFBD')
one2one(a, 45); style(a); a.legend(frameon=False, loc='upper left', fontsize=9)
a.set_xlabel('true age (Ma)'); a.set_ylabel('median (Ma)')
err = (d.free_median - d.true_age).abs().mean(); dd = (d.free_median - d.revbayes_median).abs().mean()
a.set_title('B. 10 simulated data sets, known ages (default: fossils move)\n%d clades: coverage %.1f%%, mean error '
            '%.2f Ma; %.2f Ma from RevBayes' % (len(d), 100 * inside.mean(), err, dd), loc='left', fontsize=10)

# C. Tetraodontiformes
a = ax[2]; t = pd.read_csv(os.path.join(V, 'tipdate_tetraodontiformes_vs_troyer.tsv'), sep='\t').iloc[::-1]
yy = np.arange(len(t))
sets = (('troyer', GREEN, 'Troyer et al. 2022, +Plecto (MrBayes, 500 posterior trees)', .2),
        ('default_con', BLUE, 'TD-fFBD default (fossils move), with Troyer\'s fossil constraints', 0),
        ('default_free', GREY, 'TD-fFBD default, no fossil constraints', -.2))
for k, c, lab, off in sets:
    m = t[k + '_median']
    a.errorbar(m, yy + off, xerr=[m - t[k + '_hpd_lo'], t[k + '_hpd_hi'] - m], fmt='o', color=c, elinewidth=1.2,
               ms=4.5, label=lab)
a.set_yticks(yy); a.set_yticklabels(t.group); a.invert_xaxis(); style(a)
a.set_xlabel('crown age (Ma), median and 95% HPD')
a.legend(frameon=False, loc='upper center', bbox_to_anchor=(.45, -.1), ncol=2, fontsize=8.5)
a.set_title('C. Tetraodontiformes, +Plecto (Bannikov et al. 2017 matrix; living tree from DNA)\n'
            'against Troyer et al. 2022 (a larger matrix: not like for like)', loc='left', fontsize=10)

fig.suptitle('TD-fFBD: tip dating in fFBD (test 10)', x=.01, ha='left', fontsize=13)
plt.tight_layout(rect=[0, 0, 1, .96])
plt.savefig(os.path.join(V, 'tipdate_validation.png'), dpi=150)
print('wrote', os.path.join(V, 'tipdate_validation.png'))
