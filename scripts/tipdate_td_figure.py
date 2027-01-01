"""Tip dating (TD-fFBD) against RevBayes total-evidence FBD on the same inputs, and both against the simulated truth: ages AND fossil
places (VALIDATION.md, 10f). Reads the data files in DIR (default validation/) and writes DIR/tipdate_td_ffbd_vs_revbayes.png and .pdf.
  td_clade_ages.tsv         A: median age of each clade of living species, both programs (both data, the step-1 sets)
  td_fossil_places.tsv      B: each fossil x place with probability >= 0.02 in either program
  td_living_as_fossils.tsv  C: living Acanthuriformes species treated as fossils (true place known): probability of the true place
  td_vs_truth.tsv           D, E: simulated sets of rising difficulty, numbered in file order: coverage of the 95% age intervals, probability of the true place
  td_parts.tsv              F: each part of the data (step 1): TD-fFBD minus RevBayes, clade ages and fossil places
  td_sparse.tsv             G: sparse sets (a quarter of the living species scored) against the truth: ages and places
  td_summary.tsv            interim = 1 stamps 'INTERIM' on the figure (reference runs still settling)
Hollow markers: RevBayes has not yet passed its stop rule there. A panel whose file is missing is drawn as 'pending'.
Numbers go in the caption, not on the figure.
usage: tipdate_td_figure.py [DIR]"""
import sys, csv, pathlib, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, matplotlib.ticker as mt
from matplotlib.lines import Line2D
D = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else pathlib.Path(__file__).resolve().parents[1] / 'validation')
rd = lambda f: list(csv.DictReader(open(D / f), delimiter='\t'))
f = lambda x: float(x) if x not in ('', 'nan') else np.nan
AG, PL, LV, TR = rd('td_clade_ages.tsv'), rd('td_fossil_places.tsv'), rd('td_living_as_fossils.tsv'), rd('td_vs_truth.tsv')
PA = rd('td_parts.tsv') if (D / 'td_parts.tsv').exists() else []; SP = rd('td_sparse.tsv') if (D / 'td_sparse.tsv').exists() else []
INTERIM = (D / 'td_summary.tsv').exists() and any(r['key'] == 'interim' and r['value'] == '1' for r in rd('td_summary.tsv'))
TD, RB, INK, MUTE, LINE = '#2a6fdb', '#1aa27a', '#262626', '#9a9a9a', '#d9d9d9'
GROUPS = [('sims', 'Simulated', '#2a6fdb'), ('acanthj', 'Acanthuriformes', '#e8743b'), ('tetraj', 'Tetraodontiformes', '#7a4fbf')]
# D, E: conditions are drawn as numbers 1-10; these are their names, in the same order (for the caption)
SHORT = {'200 characters (reference rung)': '200 characters', '80 characters': '80 characters', '200 characters, 75% of fossil scores missing': '75% of scores missing',
         '6,000 bp': '6,000 bp DNA', '300 bp': '300 bp DNA', 'very uneven clocks': 'Uneven clocks', 'wrong model (unequal frequencies, correlated characters)': 'Wrong model',
         '55-70 living species': '55-70 species', '25 characters': '25 characters', 'a quarter of the living species scored': '1/4 of species scored'}

plt.rcParams.update({'font.family': 'sans-serif', 'font.size': 7.25, 'axes.labelsize': 7.75, 'axes.linewidth': .6, 'axes.edgecolor': MUTE, 'axes.labelcolor': INK,
                     'xtick.color': INK, 'ytick.color': INK, 'xtick.major.width': .6, 'ytick.major.width': .6, 'xtick.major.size': 2.5, 'ytick.major.size': 2.5,
                     'axes.spines.top': False, 'axes.spines.right': False, 'axes.titlesize': 8.3, 'axes.titleweight': 'bold', 'axes.titlepad': 6})
fig = plt.figure(figsize=(7.2, 9.0))
gs = fig.add_gridspec(4, 6, height_ratios=[1, 1.05, .62, .22], hspace=.72, wspace=1.4, left=.185, right=.98, top=.935, bottom=.045)
aA, aB, aC = (fig.add_subplot(gs[0, 2 * i:2 * i + 2]) for i in range(3)); aD, aE = fig.add_subplot(gs[1, 0:3]), fig.add_subplot(gs[1, 3:6])
aF, aF2 = fig.add_subplot(gs[2, 0:3]), fig.add_subplot(gs[2, 3:6]); aG, aG2 = fig.add_subplot(gs[3, 0:3]), fig.add_subplot(gs[3, 3:6])
tag = lambda a, s: a.text(-.02, 1.04, s, transform=a.transAxes, fontsize=10.35, fontweight='bold', color=INK, ha='right', va='bottom')
def square(a, m, ticks):
    a.plot([0, m], [0, m], color=LINE, lw=.8, zorder=0); a.set_xlim(0, m); a.set_ylim(0, m); a.set_aspect('equal'); a.set_xticks(ticks); a.set_yticks(ticks)
dot = dict(s=9, lw=.3, edgecolor='white', alpha=.85)
has = lambda g: any(r['data'] == g for r in AG)

# A: ages of living clades, TD-fFBD against RevBayes
m = max(max(f(r['td_ffbd_median']), f(r['revbayes_median'])) for r in AG); m = np.ceil(m / 20) * 20; square(aA, m, np.arange(0, m + 1, 40))
for g, lab, c in GROUPS:
    X = [r for r in AG if r['data'] == g]
    if X: aA.scatter([f(r['revbayes_median']) for r in X], [f(r['td_ffbd_median']) for r in X], color=c, **dot)
aA.set(title='Clade ages', xlabel='Age in RevBayes (Ma)', ylabel='Age in TD-fFBD (Ma)'); tag(aA, 'A')
fig.legend(handles=[Line2D([], [], marker='o', ls='', ms=4, color=c, alpha=1 if has(g) else .3, label=lab if has(g) else lab + ' (pending)') for g, lab, c in GROUPS],
           frameon=False, loc='upper center', bbox_to_anchor=(.575, 1.0), ncol=3, fontsize=7.25, handletextpad=.1, columnspacing=1.5)
# B: probability of each placement of each fossil
square(aB, 1, [0, .5, 1])
for g, lab, c in GROUPS:
    X = [r for r in PL if r['data'] == g]
    if X: aB.scatter([f(r['revbayes_prob']) for r in X], [f(r['td_ffbd_prob']) for r in X], color=c, **dot)
aB.set(title='Fossil placements', xlabel='Placement probability\nin RevBayes', ylabel='Placement probability\nin TD-fFBD'); tag(aB, 'B')
# C: living species used as fossils, probability of the true placement
square(aC, 1, [0, .5, 1])
if LV: aC.scatter([f(r['p_true_place_revbayes']) for r in LV], [f(r['p_true_place_td_ffbd']) for r in LV], color='#e8743b', **{**dot, 's': 16})
aC.set(title='Known placements', xlabel='Probability of the true\nplacement in RevBayes', ylabel='Probability of the true\nplacement in TD-fFBD'); tag(aC, 'C')

# D, E: against the truth, by condition (dumbbells: TD-fFBD and RevBayes)
y = np.arange(len(TR))[::-1]
for a, kf, kr, title, xl, lim, ref in ((aD, 'age_coverage_td_ffbd', 'age_coverage_revbayes', 'Ages vs truth', '95% intervals that include the true age', (.8, 1), .95),
                                      (aE, 'p_true_place_td_ffbd', 'p_true_place_revbayes', 'Fossil placements vs truth', 'Probability of the true placement', (.2, .8), None)):
    if ref: a.axvline(ref, color=LINE, lw=.8, zorder=0)
    for yy, r in zip(y, TR):
        xf, xr = f(r[kf]), f(r[kr])
        if not np.isnan(xr): a.plot([xf, xr], [yy + .14, yy - .14], color=LINE, lw=1.6, zorder=1, solid_capstyle='round')
        else: a.text(xf + .025 * (lim[1] - lim[0]), yy, 'pending', va='center', fontsize=6.2, color=MUTE)
    a.scatter([f(r[kf]) for r in TR], np.asarray(y) + .14, s=20, color=TD, zorder=3, lw=.4, edgecolor='white')  # TD-fFBD just above, RevBayes just below: equal values stay visible
    a.scatter([f(r[kr]) for r in TR], np.asarray(y) - .14, s=18, color=RB, marker='D', zorder=3, lw=.4, edgecolor='white')
    a.set_xlim(*lim); a.set_ylim(-.7, len(TR) - .3); a.set_yticks(y); a.set_title(title); a.set_xlabel(xl)
    a.set_yticklabels([str(i + 1) for i in range(len(TR))] if a is aD else []); a.tick_params(axis='y', length=0)   # the conditions are named in the caption, in the order of td_vs_truth.tsv
    a.spines['left'].set_visible(False)
aD.set_ylabel('Simulated condition'); aD.set_xticks([.8, .85, .9, .95, 1]); aD.xaxis.set_major_formatter(mt.PercentFormatter(1, decimals=0)); aE.set_xticks([.2, .4, .6, .8]); tag(aD, 'D'); tag(aE, 'E')
aE.legend(handles=[Line2D([], [], marker='o', ls='', ms=4.5, color=TD, label='TD-fFBD'), Line2D([], [], marker='D', ls='', ms=4, color=RB, label='RevBayes')],
          frameon=False, loc='lower right', fontsize=7.25, handletextpad=.2, borderaxespad=0)

def pending(a, s, title):
    a.set_xticks([]); a.set_yticks([]); [sp.set_visible(False) for sp in a.spines.values()]
    a.add_patch(plt.Rectangle((0, 0), 1, 1, transform=a.transAxes, facecolor='#f4f4f4', edgecolor=LINE, lw=.8, ls=(0, (3, 2))))
    a.text(.5, .5, 'pending', transform=a.transAxes, ha='center', va='center', color=MUTE, fontsize=7.25, style='italic'); a.set_title(title)
    if s: tag(a, s)
def strip(a):
    a.tick_params(axis='y', length=0); a.spines['left'].set_visible(False)

# F: each part of the data (step 1), TD-fFBD minus RevBayes; hollow = RevBayes not yet past its stop rule in every set
PARTS = [('no data', 'No data'), ('characters only', 'Characters only'), ('DNA only', 'DNA only'), ('both', 'Both'), ('both, strict DNA clock', 'Both, strict DNA clock')]
if PA:
    yp = np.arange(len(PARTS))[::-1]
    for a, k, title, xl in ((aF, 'age_mean_abs_diff_ma', 'Each part of the data: clade ages', 'TD-fFBD minus RevBayes (Ma, mean absolute)'),
                            (aF2, 'places_mean_diff', 'Each part of the data: fossil placements', 'Difference of fossil placements (0 = same)')):
        for (g, lab, c), dy in zip(GROUPS, (.2, 0, -.2)):
            for yy, (part, _) in zip(yp, PARTS):
                r = next((r for r in PA if r['data'] == g and r['part'] == part), None)
                if not r: continue
                ok = r['sets_revbayes_passed'] == r['sets']
                a.scatter([f(r[k])], [yy + dy], s=20, color=c if ok else 'white', edgecolor=c, lw=.9, zorder=3)
        a.set_ylim(-.6, len(PARTS) - .4); a.set_yticks(yp); a.set_title(title); a.set_xlabel(xl); a.set_xlim(left=0); strip(a)
        a.set_yticklabels([lab for _, lab in PARTS] if a is aF else [])
        for yy in yp[:-1]: a.axhline(yy - .5, color=LINE, lw=.4, zorder=0)
    aF.legend(handles=[Line2D([], [], marker='o', ls='', ms=4.5, color=MUTE, label='RevBayes passed'), Line2D([], [], marker='o', ls='', ms=4.5, mfc='white', mec=MUTE, label='RevBayes not passed')],
               frameon=False, loc='upper right', fontsize=7.25, handletextpad=.2, borderaxespad=0)
    tag(aF, 'F')
else: pending(aF, 'F', 'Each part of the data'); pending(aF2, None, '')

# G: sparse sets against the truth (small: each set; large: mean; hollow: RevBayes has not passed its stop rule)
if SP:
    for a, kf, kr, title, xl, lim, ref in ((aG, 'age_coverage_td_ffbd', 'age_coverage_revbayes', 'Sparse sets: ages vs truth', '95% intervals that include the true age', (.8, 1), .95),
                                          (aG2, 'p_true_place_td_ffbd', 'p_true_place_revbayes', 'Sparse sets: placements vs truth', 'Probability of the true placement', (0, 1), None)):
        if ref: a.axvline(ref, color=LINE, lw=.8, zorder=0)
        xf = np.array([f(r[kf]) for r in SP]); a.scatter(xf, np.zeros(len(xf)) + .12, s=9, color=TD, alpha=.45, lw=0, zorder=2, clip_on=False)
        a.scatter([xf.mean()], [.12], s=26, color=TD, zorder=3, lw=.4, edgecolor='white', clip_on=False)
        R = [r for r in SP if r[kr]]; xr = np.array([f(r[kr]) for r in R])
        for r, x in zip(R, xr): ok = r['revbayes_passed'] == '1'; a.scatter([x], [-.12], s=9, color=RB if ok else 'white', edgecolor=RB, marker='D', alpha=.7, lw=.6, zorder=2, clip_on=False)
        a.scatter([xr.mean()], [-.12], s=22, color=RB, marker='D', zorder=3, lw=.4, edgecolor='white', clip_on=False)
        a.set_xlim(*lim); a.set_ylim(-.35, .35); a.set_yticks([]); a.set_title(title); a.set_xlabel(xl); strip(a)
    aG.set_xticks([.8, .85, .9, .95, 1]); aG.xaxis.set_major_formatter(mt.PercentFormatter(1, decimals=0)); tag(aG, 'G')
else: pending(aG, 'G', 'Sparse sets'); pending(aG2, None, '')
if INTERIM: fig.text(.995, .995, 'INTERIM: reference runs still settling', ha='right', va='top', fontsize=5.7, color=MUTE, style='italic')
for ext in ('png', 'pdf'): fig.savefig(D / f'tipdate_td_ffbd_vs_revbayes.{ext}', dpi=300)
print('wrote', D / 'tipdate_td_ffbd_vs_revbayes.png')
