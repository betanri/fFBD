#!/usr/bin/env python3
"""Figures of test 10 (tip dating), from the result files in validation/:

  tipdate_bears_ages.tsv                             bears: TD-fFBD (fossils moving, and placed) against RevBayes
  tipdate_sim_free_clade_ages.tsv                    10 simulated data sets: TD-fFBD and RevBayes against the true ages
  tipdate_acanthuriformes_vs_mrbayes.tsv, _her_topology_vs_mrbayes.tsv, _fossil_places.tsv      Santaquiteria et al. 2026
  tipdate_tetraodontiformes_clades_vs_troyer.tsv, _places.tsv                                   Troyer et al. 2022

  python3 scripts/tipdate_figure.py [validation]   -> tipdate_validation.png, tipdate_acanthuriformes_vs_mrbayes_3ways.png,
                                                      tipdate_tetraodontiformes_clades_vs_troyer.png
  python3 scripts/tipdate_figure.py validation --plain OUT.png   -> only the six panels of tipdate_validation.png, at 300 dpi
"""
import sys, os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

args = [x for x in sys.argv[1:]]; PLAIN = None
if '--plain' in args: i = args.index('--plain'); PLAIN = args[i + 1]; del args[i:i + 2]
V = args[0] if args else 'validation'
BLUE, GREY, ORANGE, GREEN, RED = '#2a6fdb', '#8a8a8a', '#e8743b', '#1aa27a', '#c23b3b'
plt.rcParams.update({'font.size': 10})
tsv = lambda f: pd.read_csv(os.path.join(V, f), sep='\t')


def style(a):
    for s in ('top', 'right'): a.spines[s].set_visible(False)
    a.grid(alpha=.25, lw=.6); a.set_axisbelow(True)


def one2one(a, m):
    a.plot([0, m], [0, m], color=GREY, lw=1, ls='--', zorder=0); a.set_xlim(0, m); a.set_ylim(0, m); a.set_aspect('equal')


def title(a, letter, short, more=''):
    a.set_title('%s  %s' % (letter, short) + ('' if PLAIN or not more else '\n' + more), loc='left', fontsize=10.5)


def bears(a, letter):
    d = tsv('tipdate_bears_ages.tsv'); d = d[~d.clade.str.startswith('root')]; x = d.rb_bb_median
    a.errorbar(x, x, xerr=[x - d.rb_bb_hpd_lo, d.rb_bb_hpd_hi - x], fmt='none', ecolor=GREEN, elinewidth=1, alpha=.6, label='RevBayes 95% interval')
    for v, c, lab, off in (('ffbd_profile', GREY, 'TD-fFBD, fossils held in place (option)', -.25), ('ffbd_free', BLUE, 'TD-fFBD, fossils move (default)', .25)):
        y = d[v + '_median']; a.errorbar(x + off, y, yerr=[y - d[v + '_hpd_lo'], d[v + '_hpd_hi'] - y], fmt='o', color=c, elinewidth=1.2, ms=6, mec='white', label=lab)
    one2one(a, 40); style(a); a.legend(frameon=False, loc='lower right', bbox_to_anchor=(1, .06), fontsize=8.5); a.set_xlabel('RevBayes median (Ma)'); a.set_ylabel('TD-fFBD median (Ma)')
    title(a, letter, 'Bears (software check)', '7 clades of living bears, %.2f Ma apart on average' % (d.ffbd_free_median - x).abs().mean())


def sims(a, letter):
    d = tsv('tipdate_sim_free_clade_ages.tsv').drop_duplicates(['rep', 'true_age'])   # the crown row repeats the clade of all living species
    inside = (d.true_age >= d.free_hpd_lo) & (d.true_age <= d.free_hpd_hi); rb = (d.true_age >= d.revbayes_hpd_lo) & (d.true_age <= d.revbayes_hpd_hi)
    a.scatter(d.true_age[inside], d.free_median[inside], s=14, color=BLUE, alpha=.6, lw=0, label='TD-fFBD, true age in the 95%% interval (%d)' % inside.sum())
    a.scatter(d.true_age[~inside], d.free_median[~inside], s=18, color=ORANGE, lw=0, label='TD-fFBD, true age outside (%d)' % (~inside).sum())
    a.scatter(d.true_age, d.revbayes_median, s=10, marker='+', color=GREEN, lw=.8, alpha=.8, label='RevBayes')
    c = d[d.clade.str.startswith('crown')]; a.scatter(c.true_age, c.free_median, s=40, facecolor='none', edgecolor=RED, lw=1.2, label='crown of the living species')
    one2one(a, 45); style(a); a.legend(frameon=False, loc='upper left', fontsize=8.5); a.set_xlabel('true age (Ma)'); a.set_ylabel('median (Ma)')
    title(a, letter, 'Simulated data sets', 'coverage %.1f%% (RevBayes %.1f%%), mean error %.2f Ma' % (100 * inside.mean(), 100 * rb.mean(), (d.free_median - d.true_age).abs().mean()))


def ages(a, letter, f, ref, who, m, labels, short):
    d = tsv(f); d = d[~d.clade.str.startswith('root')].dropna(subset=['ffbd_median', ref + '_median'])
    if ref == 'mrbayes': d = d.drop_duplicates([ref + '_median', ref + '_hpd_lo', ref + '_hpd_hi'])   # same clade once species missing from the published trees are left out
    x, y = d[ref + '_median'], d.ffbd_median; ov = (d[ref + '_hpd_lo'] <= d.ffbd_hpd_hi) & (d[ref + '_hpd_hi'] >= d.ffbd_hpd_lo)
    for k, c, l in ((ov, BLUE, '95%% intervals overlap (%d)' % ov.sum()), (~ov, ORANGE, 'no overlap (%d)' % (~ov).sum())):
        if not k.any(): continue
        s = d[k]; a.errorbar(x[k], y[k], xerr=[x[k] - s[ref + '_hpd_lo'], s[ref + '_hpd_hi'] - x[k]], yerr=[y[k] - s.ffbd_hpd_lo, s.ffbd_hpd_hi - y[k]], fmt='o', ms=4, color=c, elinewidth=.6, alpha=.8, mec='white', mew=.5, label=l)
    for k, lab, dx, dy in labels:
        r = d[d.clade.str.startswith(k)].iloc[0]; a.annotate(lab, (r[ref + '_median'], r.ffbd_median), xytext=(r[ref + '_median'] + dx * m, r.ffbd_median + dy * m), fontsize=8.5, arrowprops=dict(arrowstyle='-', color='grey', lw=.7))
    one2one(a, m); style(a); a.legend(frameon=False, loc='upper left', fontsize=8.5); a.set_xlabel('%s, median (Ma)' % who); a.set_ylabel('TD-fFBD median (Ma)')
    df = y - x; title(a, letter, short, '%d clades, TD-fFBD %.1f Ma %s on average' % (len(d), abs(df.mean()), 'younger' if df.mean() < 0 else 'older')); return len(d), int(ov.sum()), df.mean(), df.abs().median()


def places(a, letter, P, who, short):
    """P: fossil, probability of the published best place in the published trees, the same in TD-fFBD, same best place?"""
    rng = np.random.default_rng(1); j = lambda v: np.clip(np.asarray(v, float), 0, 1) + rng.uniform(-.013, .013, len(v)); same = np.array(P.same, bool)
    a.axhline(.5, color=GREY, lw=.6, ls=':'); 
    for k, c, mk, l in ((same, BLUE, 'o', 'same most probable place (%d)' % same.sum()), (~same, ORANGE, 'D', 'another place (%d)' % (~same).sum())):
        a.scatter(j(P.ref_p[k]), j(P.p[k]), s=34, color=c, marker=mk, alpha=.65, lw=.5, edgecolor='white', label=l)
    a.set_xlim(-.04, 1.04); a.set_ylim(-.04, 1.04); a.set_aspect('equal'); style(a); a.legend(frameon=True, framealpha=.9, edgecolor='none', loc='center left', bbox_to_anchor=(0, .26), fontsize=8.5)
    a.set_xlabel('probability in %s' % who); a.set_ylabel('probability of the same place in TD-fFBD')
    title(a, letter, short, 'each point is a fossil, at its published best place')


def ac_places(col):
    d = tsv('tipdate_acanthuriformes_fossil_places.tsv')
    return pd.DataFrame(dict(ref_p=d.mrbayes_p, p=d['ffbd_%s_p_at_mrbayes_place' % col], same=d['ffbd_%s_top_place' % col] == d.mrbayes_top_place))


def te_places():
    d = tsv('tipdate_tetraodontiformes_places.tsv'); return pd.DataFrame(dict(ref_p=d.troyer_p_top, p=d.p_at_troyer_place, same=d.match == 'yes'))


SA, TR = 'MrBayes (Santaquiteria et al. 2026)', 'MrBayes (Troyer et al. 2022)'
acl = [('60 species', 'crown Acanthurinae', -.60, .13), ('20 species: Acanthuridae_Naso', 'crown Naso', .22, -.16)]; tcl = [('94 species', 'crown Tetraodontiformes', -.64, .25)]
wrap = lambda s: s.replace('in the 95% interval', 'in the\n95% interval')
two = lambda s: s.replace('), median', '),\nmedian').replace('probability in MrBayes ', 'probability in MrBayes\n').replace('same place in', 'same place\nin')


def lay_out(fig, ax, W, head='', tx=-.2, ly=-.3, page=6.0, **adjust):
    """Text sized for a figure drawn W in wide and shown page in wide; each legend below its panel, long axis labels on two lines, short titles."""
    s = W / 16.5 * 6.5 / page; PT = dict(label=17.2 * s, tick=16.1 * s, title=18.2 * s)
    for a in ax:
        h, l = a.get_legend_handles_labels(); a.get_legend().remove()
        a.legend(h, [wrap(x) for x in l], frameon=False, loc='upper left', bbox_to_anchor=(tx, ly), borderaxespad=0, fontsize=PT['tick'], handletextpad=.4, labelspacing=.3)
        a.set_title(a.get_title(loc='left').split('\n')[0], loc='left', fontsize=PT['title'], x=tx, pad=18 * s)
        a.set_xlabel(two(a.get_xlabel()), fontsize=PT['label']); a.set_ylabel(two(a.get_ylabel()), fontsize=PT['label']); a.tick_params(labelsize=PT['tick'])
        for t in a.texts: t.set_fontsize(PT['tick'])
    if head: fig.suptitle(head, x=.012, y=.985, ha='left', va='top', fontsize=PT['title'])
    fig.subplots_adjust(**adjust)


if not PLAIN:
    fig, ax = plt.subplots(1, 3, figsize=(17, 7.8))
    print(ages(ax[0], 'A', 'tipdate_acanthuriformes_vs_mrbayes.tsv', 'mrbayes', SA, 70, acl, 'Ages, tree from DNA only'))
    print(ages(ax[1], 'B', 'tipdate_acanthuriformes_her_topology_vs_mrbayes.tsv', 'mrbayes', SA, 70, acl, 'Ages, published topology'))
    places(ax[2], 'C', ac_places('dna_tree'), SA, 'Fossil places, tree from DNA only')
    lay_out(fig, ax, 17, 'Acanthuriformes: TD-fFBD against the published analysis', left=.076, right=.97, top=.835, bottom=.3, wspace=.4)
    plt.savefig(os.path.join(V, 'tipdate_acanthuriformes_vs_mrbayes_3ways.png'), dpi=150); plt.close()
    fig, ax = plt.subplots(1, 2, figsize=(12, 7.6))
    print(ages(ax[0], 'A', 'tipdate_tetraodontiformes_clades_vs_troyer.tsv', 'troyer', TR, 160, tcl, 'Ages, tree from DNA only'))
    places(ax[1], 'B', te_places(), TR, 'Fossil places')
    lay_out(fig, ax, 12, 'Tetraodontiformes (matrix of Bannikov et al. 2017):\nTD-fFBD against the published analysis of a larger matrix', tx=-.17, ly=-.24, left=.105, right=.97, top=.825, bottom=.25, wspace=.34)
    plt.savefig(os.path.join(V, 'tipdate_tetraodontiformes_clades_vs_troyer.png'), dpi=150); plt.close()
# the six panels together (16.5 in drawn, 6.5 in wide in print: axis labels 6.8 pt)
fig, ax = plt.subplots(2, 3, figsize=(16.5, 14.0)); ax = ax.ravel()
bears(ax[0], 'A'); sims(ax[1], 'B')
ages(ax[2], 'C', 'tipdate_acanthuriformes_vs_mrbayes.tsv', 'mrbayes', SA, 70, acl, 'Acanthuriformes, ages')
places(ax[3], 'D', ac_places('dna_tree'), SA, 'Acanthuriformes, fossil places')
ages(ax[4], 'E', 'tipdate_tetraodontiformes_clades_vs_troyer.tsv', 'troyer', TR, 160, tcl, 'Tetraodontiformes, ages')
places(ax[5], 'F', te_places(), TR, 'Tetraodontiformes, fossil places')
ax[4].set_xticks(range(0, 161, 40)); ax[4].set_yticks(range(0, 161, 40))
lay_out(fig, ax, 16.5, page=6.5, left=.072, right=.97, top=.962, bottom=.142, wspace=.38, hspace=.84)
out = PLAIN or os.path.join(V, 'tipdate_validation.png'); plt.savefig(out, dpi=300 if PLAIN else 150); print('wrote', out)
