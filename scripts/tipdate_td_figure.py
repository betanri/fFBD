"""Tip dating (TD-fFBD) against RevBayes total-evidence FBD on the same inputs, and both against the simulated truth: ages AND fossil
places (VALIDATION.md, 10f). Reads the data files in DIR (default validation/) and writes DIR/tipdate_td_ffbd_vs_revbayes.png and .pdf.
  td_clade_ages.tsv         A: median age of each clade of living species, both programs (both data, the step-1 sets)
  td_fossil_places.tsv      B: each fossil x place with probability >= 0.02 in either program
  td_living_as_fossils.tsv  C: living Acanthuriformes species treated as fossils (true place known): probability of the true place
  td_vs_truth.tsv           D, E: simulated sets of rising difficulty: coverage of the 95% age intervals, probability of the true place
  td_summary.tsv            numbers printed on panels A and B; interim = 1 stamps the figure
usage: tipdate_td_figure.py [DIR]"""
import sys, csv, pathlib, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
D = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else pathlib.Path(__file__).resolve().parents[1] / 'validation')
rd = lambda f: list(csv.DictReader(open(D / f), delimiter='\t'))
BLUE, GREY, ORANGE, GREEN, PURPLE, INK = '#2a6fdb', '#8a8a8a', '#e8743b', '#1aa27a', '#7a4fbf', '#333333'
GROUPS = [('sims', 'simulated sets', BLUE), ('acanthj', 'Acanthuriformes', ORANGE), ('tetraj', 'Tetraodontiformes', PURPLE)]
AG, PL, LV, TR = rd('td_clade_ages.tsv'), rd('td_fossil_places.tsv'), rd('td_living_as_fossils.tsv'), rd('td_vs_truth.tsv')
SU = {r['key']: float(r['value']) for r in rd('td_summary.tsv')}
f = lambda x: float(x) if x not in ('', 'nan') else np.nan

plt.rcParams.update({'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': GREY, 'axes.labelcolor': INK, 'xtick.color': INK, 'ytick.color': INK})
fig = plt.figure(figsize=(10, 10.2)); gs = fig.add_gridspec(3, 6, hspace=.6, wspace=1.1, height_ratios=[1, 1.1, .8])
aA, aB, aC = fig.add_subplot(gs[0, 0:2]), fig.add_subplot(gs[0, 2:4]), fig.add_subplot(gs[0, 4:6]); aD, aE = fig.add_subplot(gs[1, 0:3]), fig.add_subplot(gs[1, 3:6])
aF, aG = fig.add_subplot(gs[2, 0:3]), fig.add_subplot(gs[2, 3:6])
def placeholder(a, title, text):   # a panel whose runs are not finished: a dashed frame and what will go there
    a.set_xticks([]); a.set_yticks([]); [sp.set_visible(False) for sp in a.spines.values()]
    a.add_patch(plt.Rectangle((0, 0), 1, 1, transform=a.transAxes, fill=False, ls='--', lw=1, ec=GREY))
    a.text(.5, .5, 'PLACEHOLDER\n' + text, transform=a.transAxes, ha='center', va='center', color=GREY, fontsize=8); a.set_title(title, color=INK, fontsize=9)
pend = lambda g: not any(r['data'] == g for r in AG)
def diag(a, m): a.plot([0, m], [0, m], color=GREY, lw=1, ls='--', zorder=0); a.set_xlim(0, m); a.set_ylim(0, m); a.set_aspect('equal')
tag = lambda a, s: a.text(-.18, 1.06, s, transform=a.transAxes, fontsize=11, fontweight='bold', color=INK)
# A: ages of living clades
m = max(max(f(r['td_ffbd_median']), f(r['revbayes_median'])) for r in AG) * 1.05; diag(aA, m)
for g, lab, c in GROUPS:
    X = [r for r in AG if r['data'] == g]
    if X: aA.scatter([f(r['revbayes_median']) for r in X], [f(r['td_ffbd_median']) for r in X], s=12, color=c, alpha=.75, lw=0, label=f"{lab} ({len({r['set'] for r in X})})" if g == 'sims' else lab)
aA.text(.04, .96, f"{SU['clades']:.0f} clades\nmean difference {SU['ages_mean_abs_diff_ma']:.2f} Ma", transform=aA.transAxes, va='top', color=INK)
aA.set_xlabel('RevBayes median age (Ma)'); aA.set_ylabel('TD-fFBD median age (Ma)'); aA.set_title('Ages of living clades', color=INK, fontsize=9); tag(aA, 'A')
for g, lab, c in GROUPS:
    if pend(g): aA.scatter([], [], s=12, color=c, alpha=.35, lw=0, label=f'{lab} (pending)')
aA.legend(frameon=False, loc='lower right', bbox_to_anchor=(1.06, -.02), fontsize=6.5, handletextpad=.2, borderpad=.2)
# B: fossil places
diag(aB, 1.0)
for g, lab, c in GROUPS:
    X = [r for r in PL if r['data'] == g]
    if X: aB.scatter([f(r['revbayes_prob']) for r in X], [f(r['td_ffbd_prob']) for r in X], s=12, color=c, alpha=.7, lw=0)
aB.text(.04, .96, f"{SU['fossils']:.0f} fossils\nsame best place {100*SU['same_best_place']:.0f}%\nmean difference {SU['places_mean_diff']:.3f}", transform=aB.transAxes, va='top', color=INK)
aB.set_xlabel('RevBayes: probability of the place'); aB.set_ylabel('TD-fFBD: probability of the place'); aB.set_title('Fossil places (each fossil x place)', color=INK, fontsize=9); tag(aB, 'B')
# C: living species used as fossils, true place known
diag(aC, 1.0)
if LV:
    pf, pr = [f(r['p_true_place_td_ffbd']) for r in LV], [f(r['p_true_place_revbayes']) for r in LV]
    aC.scatter(pr, pf, s=18, color=ORANGE, alpha=.85, lw=0)
    aC.text(.04, .96, f'{len(LV)} species, mean\nTD-fFBD {np.mean(pf):.2f}\nRevBayes {np.mean(pr):.2f}', transform=aC.transAxes, va='top', color=INK)
aC.set_xlabel('RevBayes: p(true place)'); aC.set_ylabel('TD-fFBD: p(true place)'); aC.set_title('Living species used as fossils', color=INK, fontsize=9); tag(aC, 'C')
# D, E: against the truth, by condition
y = np.arange(len(TR))[::-1]
for a, kf, kr, xl, ref, ti in ((aD, 'age_coverage_td_ffbd', 'age_coverage_revbayes', '95% intervals of clade ages that hold the true age', .95, 'Ages against the truth'),
                               (aE, 'p_true_place_td_ffbd', 'p_true_place_revbayes', 'probability of the true fossil place (mean)', None, 'Fossil places against the truth')):
    a.scatter([f(r[kf]) for r in TR], y + .15, s=22, color=BLUE, label='TD-fFBD', zorder=3)
    a.scatter([f(r[kr]) for r in TR], y - .15, s=22, color=GREEN, marker='D', label='RevBayes', zorder=3)
    if ref: a.axvline(ref, color=GREY, lw=1, ls='--', zorder=0)
    a.set_yticks(y); a.set_yticklabels([r['condition'] for r in TR] if a is aD else [''] * len(y), fontsize=7); a.set_xlabel(xl); a.set_title(ti, color=INK, fontsize=9)
    a.set_xlim((.6, 1.0) if ref else (0, 1)); a.grid(axis='x', color='#e6e6e6', lw=.6); a.set_axisbelow(True)
    for yy, r in zip(y, TR):
        if np.isnan(f(r[kr])): a.text(f(r[kf]) - (.012 if ref else .03), yy - .15, 'RevBayes pending', ha='right', va='center', fontsize=6.5, color=GREY)
tag(aD, 'D'); tag(aE, 'E'); aE.legend(frameon=False, loc='lower right', fontsize=7)
placeholder(aF, 'Each part of the data: TD-fFBD - RevBayes', 'no data, characters only, DNA only, both, strict DNA clock:\nage and place differences, with chain noise\n(runs with the final DNA terms)'); tag(aF, 'F')
placeholder(aG, 'Sparse sets: few characters and fossils', 'ages and fossil places, TD-fFBD and RevBayes\nagainst the truth (RevBayes runs settling)'); tag(aG, 'G')
if SU.get('interim'): fig.text(.99, .005, 'INTERIM: RevBayes runs still settling; TD-fFBD default under test', ha='right', fontsize=7, color=ORANGE)
for ext in ('png', 'pdf'): fig.savefig(D / f'tipdate_td_ffbd_vs_revbayes.{ext}', dpi=200, bbox_inches='tight')
print('wrote', D / 'tipdate_td_ffbd_vs_revbayes.png')
