#!/usr/bin/env python3
"""All the tests of tip dating with TD-fFBD (test 10) in one figure: node ages and fossil placements for every data set.

  (a, b)  simulated data sets of rising difficulty, both programs against the truth (conditions numbered in the order of
          td_vs_truth.tsv; 11 is the mean of the sparse sets of td_sparse.tsv)
  (c-j)   the same inputs in RevBayes: one column per data set (simulated, bears, Acanthuriformes, Tetraodontiformes),
          clade ages above and fossil placements below
  (k, l)  simulated early bursts of character change: one mean character rate or a rate that changes through time
  (m-p)   Acanthuriformes and Tetraodontiformes against the published analyses

Drawn 7.1 in wide for 6.0 in on the page (axis labels 8 pt, tick labels and legends 7.5 pt, panel titles 8.5 pt). Reads the
result tables in validation/: td_vs_truth.tsv, td_sparse.tsv, td_clade_ages.tsv, td_fossil_places.tsv, td_living_as_fossils.tsv,
tipdate_bears_ages.tsv, tipdate_bears_free_fossils.tsv, td_rate_through_time.tsv, tipdate_acanthuriformes_vs_mrbayes.tsv,
tipdate_acanthuriformes_fossil_places.tsv, tipdate_tetraodontiformes_clades_vs_troyer.tsv, tipdate_tetraodontiformes_places.tsv.

usage: tipdate_overview_figure.py [VALIDATION_DIR] [OUT.png]     (default: validation/ and validation/tipdate_overview.png)
"""
import sys, os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, matplotlib.ticker as mt
from matplotlib.lines import Line2D

V = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'validation')
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(V, 'tipdate_overview.png')
W, H = 7.1, 9.46
Z = dict(label=8, tick=7.5, title=8.5, legend=7.5); HEAD = 9.5
plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'], 'font.size': Z['tick'], 'axes.labelsize': Z['label'], 'axes.titlesize': Z['title'],
                     'xtick.labelsize': Z['tick'], 'ytick.labelsize': Z['tick'], 'legend.fontsize': Z['legend']})
plt.rcParams.update({'axes.linewidth': .6, 'axes.edgecolor': '#8a8a8a', 'xtick.major.width': .6, 'ytick.major.width': .6, 'xtick.major.size': 2.5,
                     'ytick.major.size': 2.5, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.titleweight': 'bold', 'axes.titlepad': 4,
                     'axes.labelpad': 2.5, 'xtick.major.pad': 2.5, 'ytick.major.pad': 2.5})
TD, RB, DIFF, GREY, LINE, INK = '#2a6fdb', '#1aa27a', '#e8743b', '#8a8a8a', '#d9d9d9', '#1a1a1a'
ARMS = [('ln', 'One mean rate', '#8a8a8a', 'o'), ('lntrend', 'Rate trend', '#2a6fdb', 's'), ('lnshift', 'Rate shift', '#14387f', 'D')]
tsv = lambda f: pd.read_csv(os.path.join(V, f), sep='\t')
fig = plt.figure(figsize=(W, H))
box = lambda left, top, w, h: fig.add_axes([left / W, 1 - (top + h) / H, w / W, h / H])
S = 1.06; X = (.84, 2.40, 4.30, 5.86)          # side of the square panels and the left edge of each column (in)


def heading(top, text, handles=(), x=.08, rule=True, ncol=3, right=W - .12):
    fig.text(x / W, 1 - top / H, text, ha='left', va='top', fontsize=HEAD, fontweight='bold', color=INK)
    if handles: fig.legend(handles=list(handles), frameon=False, loc='upper right', bbox_to_anchor=(right / W, 1 - (top - .005) / H), ncol=ncol, fontsize=Z['legend'],
                           handletextpad=.15, columnspacing=1.0, borderaxespad=0, borderpad=0, handlelength=1.2)
    if rule: fig.add_artist(Line2D([.08 / W, 1 - .12 / W], [1 - (top - .07) / H] * 2, color=LINE, lw=.6))


def colhead(col, top, text): fig.text((X[col] + S / 2) / W, 1 - top / H, text, ha='center', va='top', fontsize=Z['title'], fontweight='bold', color=INK)
def rowlabel(top, text): fig.text(.13 / W, 1 - (top + S / 2) / H, text, rotation=90, ha='center', va='center', fontsize=HEAD, fontweight='bold', color=INK)
def letter(a, s, x=.04): a.text(x, .97, s, transform=a.transAxes, ha='left', va='top', fontweight='bold', fontsize=Z['title'], color=INK)
mark = lambda c, m, lab, **k: Line2D([], [], marker=m, ls='', ms=4.4, color=c, label=lab, **k)
plain = mt.FuncFormatter(lambda v, _: '%g' % v)


def square(a, m, ticks):
    a.plot([0, m], [0, m], color=LINE, lw=.8, zorder=0); a.set_xlim(0, m); a.set_ylim(0, m); a.set_aspect('equal'); a.set_xticks(ticks); a.set_yticks(ticks)
    a.xaxis.set_major_formatter(plain); a.yaxis.set_major_formatter(plain)


def unit(a):
    a.plot([0, 1], [0, 1], color=LINE, lw=.8, zorder=0); a.set_xlim(-.03, 1.03); a.set_ylim(-.03, 1.03); a.set_aspect('equal'); a.set_xticks([0, .5, 1]); a.set_yticks([0, .5, 1])
    a.xaxis.set_major_formatter(plain); a.yaxis.set_major_formatter(plain)


# ---- (a, b) simulated data sets against the truth ------------------------------------------------------------------------------------------
TA = .06; PA = TA + .42; HA = 1.3
heading(TA, 'Simulations against the truth', [mark(TD, 'o', 'TD-fFBD'), mark(RB, 'D', 'RevBayes')], rule=False)
tr = tsv('td_vs_truth.tsv'); sp = tsv('td_sparse.tsv'); K = ['age_coverage_td_ffbd', 'age_coverage_revbayes', 'p_true_place_td_ffbd', 'p_true_place_revbayes']
tr = pd.concat([tr[['condition'] + K], pd.DataFrame([dict(condition='sparse', **{k: sp[k].mean() for k in K})])], ignore_index=True)
names = [str(i + 1) for i in range(len(tr))]; y = np.arange(len(tr))[::-1]   # the conditions are listed in the caption, in the order of td_vs_truth.tsv, then the sparse sets
for a, kf, kr, ttl, xl, lim, ref in ((box(X[0], PA, X[1] + S - X[0], HA), K[0], K[1], '(a) Ages', '95% intervals that include the true age', (.8, 1), .95),
                                      (box(X[2], PA, X[3] + S - X[2], HA), K[2], K[3], '(b) Fossil placements', 'Probability of the true placement', (.2, .8), None)):
    if ref: a.axvline(ref, color=LINE, lw=.8, zorder=0)
    for yy, xf, xr in zip(y, tr[kf], tr[kr]): a.plot([xf, xr], [yy + .16, yy - .16], color=LINE, lw=1.4, zorder=1, solid_capstyle='round')
    a.scatter(tr[kf], y + .16, s=15, color=TD, zorder=3, lw=.4, edgecolor='white'); a.scatter(tr[kr], y - .16, s=13, color=RB, marker='D', zorder=3, lw=.4, edgecolor='white')
    a.set_xlim(*lim); a.set_ylim(-.7, len(tr) - .3); a.set_yticks(y); a.set_title(ttl, loc='left'); a.set_xlabel(xl); a.tick_params(axis='y', length=0); a.spines['left'].set_visible(False)
    a.set_yticklabels(names)
    if ref: a.set_ylabel('Simulated condition')
    if ref: a.set_xticks([.8, .85, .9, .95, 1]); a.xaxis.set_major_formatter(mt.PercentFormatter(1, decimals=0))
    else: a.set_xticks([.2, .4, .6, .8]); a.xaxis.set_major_formatter(plain)

# ---- (c-j) the same inputs in RevBayes: one column per data set ----------------------------------------------------------------------------
TB = PA + HA + .56; P1 = TB + .47; P2 = P1 + S + .45
heading(TB, 'Same inputs in RevBayes', [mark(TD, 'o', 'Fossil placement'), mark(TD, 'D', 'Sampled ancestor', mfc='white', mew=.8),
                                                        mark(TD, 'o', 'Hidden living species', mfc='white', mew=.8)])
for i, n in enumerate(('Simulated', 'Bears', 'Acanthuriformes', 'Tetraodontiformes')): colhead(i, TB + .27, n)
rowlabel(P1, 'Ages'); rowlabel(P2, 'Fossil placements')
ag, pl, lv, ba, bf = tsv('td_clade_ages.tsv'), tsv('td_fossil_places.tsv'), tsv('td_living_as_fossils.tsv'), tsv('tipdate_bears_ages.tsv'), tsv('tipdate_bears_free_fossils.tsv')
dot = dict(s=7, lw=.25, edgecolor='white', alpha=.85, color=TD, zorder=3); ring = dict(s=11, facecolor='white', edgecolor=TD, lw=.7, zorder=4)
ba = ba[~ba.clade.str.startswith('root')]; bf = bf[bf.status == 'placed']
for i, (g, m, step, lt) in enumerate((('sims', 40, 20, 'cg'), (None, 40, 20, 'dh'), ('acanthj', 80, 40, 'ei'), ('tetraj', 130, 60, 'fj'))):
    a = box(X[i], P1, S, S); square(a, m, np.arange(0, m + 1, step)); letter(a, '(%s)' % lt[0])
    if g: d = ag[ag.data == g]; a.scatter(d.revbayes_median, d.td_ffbd_median, **dot)
    else:
        x, yv = ba.rb_bb_median, ba.ffbd_free_median
        a.errorbar(x, yv, xerr=[x - ba.rb_bb_hpd_lo, ba.rb_bb_hpd_hi - x], yerr=[yv - ba.ffbd_free_hpd_lo, ba.ffbd_free_hpd_hi - yv], fmt='o', ms=2.6, color=TD, elinewidth=.45, mec='white', mew=.25, zorder=3)
    if i == 0: a.set_ylabel('Age in TD-fFBD (Ma)')
    a.set_xlabel('Age in RevBayes (Ma)')
    a = box(X[i], P2, S, S); unit(a); letter(a, '(%s)' % lt[1]); a.set_xlabel('Probability in RevBayes')
    if g: d = pl[pl.data == g]; a.scatter(d.revbayes_prob, d.td_ffbd_prob, clip_on=False, **dot)
    else:
        a.scatter(bf.revbayes_p_same_place, bf.ffbd_free_p_same_place, clip_on=False, **{**dot, 's': 11})
        a.scatter(bf.revbayes_p_sampled_ancestor, bf.ffbd_free_p_sampled_ancestor, marker='D', clip_on=False, **{**ring, 's': 9})
    if g == 'acanthj': a.scatter(lv.p_true_place_revbayes, lv.p_true_place_td_ffbd, clip_on=False, **ring)
    if i == 0: a.set_ylabel('Placement probability\nin TD-fFBD')

# ---- (k, l) early bursts of character change; (m-p) against the published analyses ----------------------------------------------------------
TC = P2 + S + .53; P3 = TC + .47; P4 = P3 + S + .45
heading(TC, 'Simulated early bursts')
heading(TC, 'Published analyses', [mark(TD, 'o', 'Agrees'), mark(DIFF, 'D', 'Differs')], x=X[2] - .62, rule=False)
fig.legend(handles=[Line2D([], [], marker=mk, ls='', ms=4, color=c, label=lab) for _, lab, c, mk in ARMS], frameon=False, loc='upper left', bbox_to_anchor=(X[0] / W, 1 - (TC + .265) / H),
           ncol=3, fontsize=Z['legend'], handletextpad=.1, columnspacing=.9, borderaxespad=0, borderpad=0, handlelength=1.1)
colhead(2, TC + .27, 'Acanthuriformes'); colhead(3, TC + .27, 'Tetraodontiformes'); rowlabel(P3, 'Ages'); rowlabel(P4, 'Fossil placements')
rt = tsv('td_rate_through_time.tsv'); CELLS = [('ctl', 'Constant\nrate'), ('e5', 'Early burst\n5\u00d7'), ('e15', 'Early burst\n15\u00d7'), ('t15', 'Slowdown\nfrom 15\u00d7')]; rng = np.random.default_rng(1)
for top, k, lt, yl in ((P3, 'root_err_pct', '(k)', 'Root age error (%)'), (P4, 'p_true', '(l)', 'Probability of the\ntrue placement')):
    a = box(X[0], top, X[1] + S - X[0], S)
    for i, (c, _) in enumerate(CELLS):
        for jj, (arm, _, col, mk) in enumerate(ARMS):
            v = rt[(rt.cell == c) & (rt.arm == arm)][k].to_numpy(float); x = i + (jj - 1) * .26
            a.scatter(x + rng.uniform(-.06, .06, len(v)), v, s=6, color=col, marker=mk, alpha=.55, linewidths=0, zorder=2); a.plot([x - .1, x + .1], [v.mean()] * 2, color=col, lw=1.9, zorder=3, solid_capstyle='round')
    a.set_xticks(range(4)); a.set_xticklabels([l for _, l in CELLS] if k == 'p_true' else []); a.set_xlim(-.62, 3.55); a.set_ylabel(yl); a.grid(axis='y', color='#ececec', lw=.6); a.set_axisbelow(True); a.tick_params(axis='x', length=0)
    if k == 'root_err_pct': a.axhline(0, color='#52514e', lw=.8, zorder=1); a.set_ylim(-36, 52); a.set_yticks([-20, 0, 20, 40])
    else: a.set_ylim(0, 1.08); a.set_yticks([0, .5, 1]); a.yaxis.set_major_formatter(plain)
    letter(a, lt, x=.012)


def ages(a, f, ref, m, step):
    d = tsv(f); d = d[~d.clade.str.startswith('root')].dropna(subset=['ffbd_median', ref + '_median'])
    if ref == 'mrbayes': d = d.drop_duplicates([ref + '_median', ref + '_hpd_lo', ref + '_hpd_hi'])   # one row per clade once species missing from the published trees are left out
    x, yv = d[ref + '_median'], d.ffbd_median; ov = (d[ref + '_hpd_lo'] <= d.ffbd_hpd_hi) & (d[ref + '_hpd_hi'] >= d.ffbd_hpd_lo)
    square(a, m, np.arange(0, m + 1, step))
    for k, c, mk in ((ov, TD, 'o'), (~ov, DIFF, 'D')):
        if not k.any(): continue
        s = d[k]; a.errorbar(x[k], yv[k], xerr=[x[k] - s[ref + '_hpd_lo'], s[ref + '_hpd_hi'] - x[k]], yerr=[yv[k] - s.ffbd_hpd_lo, s.ffbd_hpd_hi - yv[k]], fmt=mk, ms=2.2,
                             color=c, elinewidth=.35, alpha=.8, mec='white', mew=.25)
    return len(d), int(ov.sum())


def places(a, ref_p, p, same):
    rng = np.random.default_rng(1); j = lambda v: np.clip(np.asarray(v, float), 0, 1) + rng.uniform(-.013, .013, len(v)); same = np.asarray(same, bool); unit(a)
    for k, c, mk in ((same, TD, 'o'), (~same, DIFF, 'D')): a.scatter(j(ref_p[k]), j(p[k]), s=11, color=c, marker=mk, alpha=.7, lw=.3, edgecolor='white', clip_on=False, zorder=3)
    return len(same), int(same.sum())


ac, te = tsv('tipdate_acanthuriformes_fossil_places.tsv'), tsv('tipdate_tetraodontiformes_places.tsv'); ax = [box(X[c], t, S, S) for t in (P3, P4) for c in (2, 3)]
N = [ages(ax[0], 'tipdate_acanthuriformes_vs_mrbayes.tsv', 'mrbayes', 70, 30), ages(ax[1], 'tipdate_tetraodontiformes_clades_vs_troyer.tsv', 'troyer', 160, 80),
     places(ax[2], ac.mrbayes_p, ac.ffbd_dna_tree_p_at_mrbayes_place, ac.ffbd_dna_tree_top_place == ac.mrbayes_top_place), places(ax[3], te.troyer_p_top, te.p_at_troyer_place, te.match == 'yes')]
for a, s in zip(ax, 'mnop'): letter(a, '(%s)' % s)
ax[0].set_ylabel('Age in TD-fFBD (Ma)'); ax[2].set_ylabel('Placement probability\nin TD-fFBD')
for a in ax[:2]: a.set_xlabel('Published age (Ma)')
for a in ax[2:]: a.set_xlabel('Probability in the\npublished analysis')
print('clades or fossils, and how many agree (m, n, o, p):', N)

fig.savefig(OUT, dpi=300); print('wrote', OUT)
