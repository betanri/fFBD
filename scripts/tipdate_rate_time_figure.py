"""Figure of test 10g: root age and fossil placements with one mean character rate and with a rate that changes through time.
usage: tipdate_rate_time_figure.py td_rate_through_time.tsv OUT.png"""
import sys, csv, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
Z = list(csv.DictReader(open(sys.argv[1]), delimiter='\t')); C = [('ctl', 'Constant\nrate'), ('e5', 'Early burst\n5x'), ('e15', 'Early burst\n15x'), ('t15', 'Slowdown\nfrom 15x')]
A = [('ln', 'One mean rate (default)', '#8a8984', 'o'), ('lntrend', 'Rate changes: trend', '#eda100', 's'), ('lnshift', 'Rate changes: shift', '#2a78d6', 'D')]
plt.rcParams.update({'font.family': 'sans-serif', 'font.size': 9.3, 'axes.labelsize': 9.9, 'axes.spines.top': False, 'axes.spines.right': False, 'text.color': '#0b0b0b', 'axes.edgecolor': '#c3c2b7', 'xtick.color': '#52514e', 'ytick.color': '#52514e'})
f, ax = plt.subplots(1, 2, figsize=(9.2, 3.7), dpi=200); rng = np.random.default_rng(1)
for q, k, t, y in ((ax[0], 'root_err_pct', 'A  Root age', 'Error of the root age (%)'), (ax[1], 'p_true', 'B  Fossil placements', 'Probability of the true placement')):
    for i, (c, _) in enumerate(C):
        for j, (a, l, col, m) in enumerate(A):
            v = np.array([float(z[k]) for z in Z if z['cell'] == c and z['arm'] == a]); x = i + (j - 1) * .26
            q.scatter(x + rng.uniform(-.06, .06, len(v)), v, s=15, color=col, marker=m, alpha=.55, linewidths=0, zorder=2); q.plot([x - .1, x + .1], [v.mean()] * 2, color=col, lw=2.6, zorder=3, solid_capstyle='round', label=l if i == 0 else None)
    q.set_xticks(range(4)); q.set_xticklabels([l for _, l in C]); q.set_ylabel(y); q.set_title(t, loc='left', fontweight='bold', fontsize=10.3); q.grid(axis='y', color='#e9e8e2', lw=.7); q.set_axisbelow(True); q.tick_params(length=0)
ax[0].axhline(0, color='#52514e', lw=1); ax[1].set_ylim(0, 1); h, l = ax[0].get_legend_handles_labels(); f.legend(h, l, loc='upper center', ncol=3, frameon=False); f.tight_layout(rect=(0, 0, 1, .93)); f.savefig(sys.argv[2])
