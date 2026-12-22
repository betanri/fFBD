"""Tip dating (TD-fFBD) against RevBayes total-evidence FBD on the same inputs, and both against the simulated truth: ages AND fossil
places (VALIDATION.md, 10f). Reads the data files in DIR (default validation/) and writes DIR/tipdate_td_ffbd_vs_revbayes.png and .pdf.
  td_clade_ages.tsv         A: median age of each clade of living species, both programs (both data, the step-1 sets)
  td_fossil_places.tsv      B: each fossil x place with probability >= 0.02 in either program
  td_living_as_fossils.tsv  C: living Acanthuriformes species treated as fossils (true place known): probability of the true place
  td_vs_truth.tsv           D, E: simulated sets of rising difficulty: coverage of the 95% age intervals, probability of the true place
  td_summary.tsv            interim = 1 stamps 'INTERIM' on the figure (reference runs still settling)
F and G are placeholders until their runs finish. Numbers go in the caption, not on the figure.
usage: tipdate_td_figure.py [DIR]"""
import sys, csv, pathlib, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, matplotlib.ticker as mt
from matplotlib.lines import Line2D
D = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else pathlib.Path(__file__).resolve().parents[1] / 'validation')
rd = lambda f: list(csv.DictReader(open(D / f), delimiter='\t'))
f = lambda x: float(x) if x not in ('', 'nan') else np.nan
AG, PL, LV, TR = rd('td_clade_ages.tsv'), rd('td_fossil_places.tsv'), rd('td_living_as_fossils.tsv'), rd('td_vs_truth.tsv')
INTERIM = (D / 'td_summary.tsv').exists() and any(r['key'] == 'interim' and r['value'] == '1' for r in rd('td_summary.tsv'))
TD, RB, INK, MUTE, LINE = '#2a6fdb', '#1aa27a', '#262626', '#9a9a9a', '#d9d9d9'
GROUPS = [('sims', 'Simulated', '#2a6fdb'), ('acanthj', 'Acanthuriformes', '#e8743b'), ('tetraj', 'Tetraodontiformes', '#7a4fbf')]
SHORT = {'200 characters (reference rung)': '200 characters', '80 characters': '80 characters', '200 characters, 75% of fossil scores missing': '75% of scores missing',
         '6,000 bp': '6,000 bp DNA', '300 bp': '300 bp DNA', 'very uneven clocks': 'Uneven clocks', 'wrong model (unequal frequencies, correlated characters)': 'Wrong model',
         '55-70 living species': '55-70 species', '25 characters': '25 characters', 'a quarter of the living species scored': '1/4 of species scored'}

plt.rcParams.update({'font.family': 'sans-serif', 'font.size': 7, 'axes.linewidth': .6, 'axes.edgecolor': MUTE, 'axes.labelcolor': INK,
                     'xtick.color': INK, 'ytick.color': INK, 'xtick.major.width': .6, 'ytick.major.width': .6, 'xtick.major.size': 2.5, 'ytick.major.size': 2.5,
                     'axes.spines.top': False, 'axes.spines.right': False, 'axes.titlesize': 8, 'axes.titleweight': 'bold', 'axes.titlepad': 6})
fig = plt.figure(figsize=(7.2, 7.0))
gs = fig.add_gridspec(3, 6, height_ratios=[1, 1.05, .42], hspace=.62, wspace=1.4, left=.17, right=.98, top=.92, bottom=.04)
aA, aB, aC = (fig.add_subplot(gs[0, 2 * i:2 * i + 2]) for i in range(3)); aD, aE = fig.add_subplot(gs[1, 0:3]), fig.add_subplot(gs[1, 3:6])
aF, aG = fig.add_subplot(gs[2, 0:3]), fig.add_subplot(gs[2, 3:6])
tag = lambda a, s: a.text(-.02, 1.04, s, transform=a.transAxes, fontsize=10, fontweight='bold', color=INK, ha='right', va='bottom')
def square(a, m, ticks):
    a.plot([0, m], [0, m], color=LINE, lw=.8, zorder=0); a.set_xlim(0, m); a.set_ylim(0, m); a.set_aspect('equal'); a.set_xticks(ticks); a.set_yticks(ticks)
dot = dict(s=9, lw=.3, edgecolor='white', alpha=.85)
has = lambda g: any(r['data'] == g for r in AG)

# A: ages of living clades, TD-fFBD against RevBayes
m = max(max(f(r['td_ffbd_median']), f(r['revbayes_median'])) for r in AG); m = np.ceil(m / 20) * 20; square(aA, m, np.arange(0, m + 1, 20))
for g, lab, c in GROUPS:
    X = [r for r in AG if r['data'] == g]
    if X: aA.scatter([f(r['revbayes_median']) for r in X], [f(r['td_ffbd_median']) for r in X], color=c, **dot)
aA.set(title='Clade ages', xlabel='RevBayes (Ma)', ylabel='TD-fFBD (Ma)'); tag(aA, 'A')
fig.legend(handles=[Line2D([], [], marker='o', ls='', ms=4, color=c, alpha=1 if has(g) else .3, label=lab if has(g) else lab + ' (pending)') for g, lab, c in GROUPS],
           frameon=False, loc='upper center', bbox_to_anchor=(.575, 1.0), ncol=3, fontsize=7, handletextpad=.1, columnspacing=1.5)
# B: probability of each place of each fossil
square(aB, 1, [0, .5, 1])
for g, lab, c in GROUPS:
    X = [r for r in PL if r['data'] == g]
    if X: aB.scatter([f(r['revbayes_prob']) for r in X], [f(r['td_ffbd_prob']) for r in X], color=c, **dot)
aB.set(title='Fossil places', xlabel='RevBayes probability', ylabel='TD-fFBD probability'); tag(aB, 'B')
# C: living species used as fossils, probability of the true place
square(aC, 1, [0, .5, 1])
if LV: aC.scatter([f(r['p_true_place_revbayes']) for r in LV], [f(r['p_true_place_td_ffbd']) for r in LV], color='#e8743b', **{**dot, 's': 16})
aC.set(title='Known places', xlabel='RevBayes p(true place)', ylabel='TD-fFBD p(true place)'); tag(aC, 'C')

# D, E: against the truth, by condition (dumbbells: TD-fFBD and RevBayes)
y = np.arange(len(TR))[::-1]
for a, kf, kr, title, xl, lim, ref in ((aD, 'age_coverage_td_ffbd', 'age_coverage_revbayes', 'Ages vs truth', '95% intervals holding the true age', (.8, 1), .95),
                                      (aE, 'p_true_place_td_ffbd', 'p_true_place_revbayes', 'Fossil places vs truth', 'Probability of the true place', (.2, .8), None)):
    if ref: a.axvline(ref, color=LINE, lw=.8, zorder=0)
    for yy, r in zip(y, TR):
        xf, xr = f(r[kf]), f(r[kr])
        if not np.isnan(xr): a.plot([xf, xr], [yy, yy], color=LINE, lw=1.6, zorder=1, solid_capstyle='round')
        else: a.text(xf + .025 * (lim[1] - lim[0]), yy, 'pending', va='center', fontsize=6, color=MUTE)
    a.scatter([f(r[kf]) for r in TR], y, s=20, color=TD, zorder=3, lw=.4, edgecolor='white')
    a.scatter([f(r[kr]) for r in TR], y, s=18, color=RB, marker='D', zorder=3, lw=.4, edgecolor='white')
    a.set_xlim(*lim); a.set_ylim(-.7, len(TR) - .3); a.set_yticks(y); a.set_title(title); a.set_xlabel(xl)
    a.set_yticklabels([SHORT.get(r['condition'], r['condition']) for r in TR] if a is aD else []); a.tick_params(axis='y', length=0)
    a.spines['left'].set_visible(False)
aD.set_xticks([.8, .85, .9, .95, 1]); aD.xaxis.set_major_formatter(mt.PercentFormatter(1, decimals=0)); aE.set_xticks([.2, .4, .6, .8]); tag(aD, 'D'); tag(aE, 'E')
aE.legend(handles=[Line2D([], [], marker='o', ls='', ms=4.5, color=TD, label='TD-fFBD'), Line2D([], [], marker='D', ls='', ms=4, color=RB, label='RevBayes')],
          frameon=False, loc='lower right', fontsize=6.5, handletextpad=.2, borderaxespad=0)

# F, G: placeholders for runs not yet finished
for a, s, t in ((aF, 'F', 'Each part of the data'), (aG, 'G', 'Sparse sets')):
    a.set_xticks([]); a.set_yticks([]); [sp.set_visible(False) for sp in a.spines.values()]
    a.add_patch(plt.Rectangle((0, 0), 1, 1, transform=a.transAxes, facecolor='#f4f4f4', edgecolor=LINE, lw=.8, ls=(0, (3, 2))))
    a.text(.5, .5, 'pending', transform=a.transAxes, ha='center', va='center', color=MUTE, fontsize=7, style='italic'); a.set_title(t); tag(a, s)
if INTERIM: fig.text(.995, .995, 'INTERIM: reference runs still settling', ha='right', va='top', fontsize=5.5, color=MUTE, style='italic')
for ext in ('png', 'pdf'): fig.savefig(D / f'tipdate_td_ffbd_vs_revbayes.{ext}', dpi=300)
print('wrote', D / 'tipdate_td_ffbd_vs_revbayes.png')
