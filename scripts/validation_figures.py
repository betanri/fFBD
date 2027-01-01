#!/usr/bin/env python3
"""Validation figures from the per-node and per-replicate tables written by the scoring scripts.

  validation_figures.py DATADIR OUTDIR        (the repository copies: validation_figures.py validation validation)

DATADIR holds (any missing input skips its figure):
  sbc_ranks.tsv                   sbc_ranks.py SBCDIR OUT.tsv                 (test 2b: simulation-based calibration)
  sim_study.tsv                   sim_study_summary.py SIMDIR OUT.tsv         (test 4b: simulation study)
  diffusion_rates.tsv             diffusion_study.py run OUTDIR NREP -> OUTDIR/rates.tsv   (RISE_AND_FALL.md test R1: rate diffusion through time)
  diffusion_tapestree.tsv         optional: mean rates through time from Tapestree on ffbd trees (scenario, rate, interval_1..10)
"""
import csv, math, os, statistics as st, sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

D, O = sys.argv[1], sys.argv[2]
os.makedirs(O, exist_ok=True)
BLUE, ORANGE, AQUA, GREY, INK, MUTED = '#2a78d6', '#eb6834', '#1baf7a', '#9a9993', '#0b0b0b', '#52514e'
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': '#bdbcb6', 'axes.labelcolor': INK, 'xtick.color': MUTED,
                     'ytick.color': MUTED, 'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False})


def rows(f):
    for p in (f'{D}/{f}', f'{D}/plotdata_{f}'):       # the copies in validation/ carry a plotdata_ prefix
        if os.path.exists(p):
            return list(csv.DictReader(open(p), delimiter='\t'))
    return None


def logx(ax):
    from matplotlib.ticker import FixedLocator, NullFormatter, FuncFormatter
    ax.set_xscale('log')
    ax.xaxis.set_major_locator(FixedLocator([1, 2, 5, 10, 15, 20, 30, 40, 50, 70, 100, 150, 200, 300, 500]))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:g}'))
    ax.xaxis.set_minor_formatter(NullFormatter())


def grid(ax):
    ax.grid(True, color='#ececea', lw=0.6)
    ax.set_axisbelow(True)


def diag(ax, lo, hi):
    ax.plot([lo, hi], [lo, hi], ls='--', color=GREY, lw=1, zorder=1)
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)


# ---- test 2b: SBC rank histograms
sbc = rows('sbc_ranks.tsv')
if sbc:
    LAB = {'speciation_rate': 'Speciation', 'extinction_rate': 'Extinction', 'psi': 'Fossil sampling', 'branch_rates_mean': 'Mean clock rate',
           'root': 'Root age', 'num_samp_anc': 'Sampled ancestors', 'sbc_side1': 'Crown age, root side 1',
           'sbc_side2': 'Crown age, root side 2', 'sbc_fossil': 'One fossil age'}
    fig, axes = plt.subplots(3, 3, figsize=(10, 8))
    for ax, (p, lab) in zip(axes.flat, LAB.items()):
        r = [int(x['rank']) for x in sbc if x['parameter'] == p]
        n, B = len(r), 20
        e = n / B
        sd = math.sqrt(n * (1 / B) * (1 - 1 / B))
        for y in (e - 2.58 * sd, e + 2.58 * sd):
            ax.axhline(y, color=INK, lw=0.9, ls=':', zorder=3)
        ax.axhline(e, color=INK, lw=0.9, ls='--', zorder=3)
        ax.hist(r, bins=[i * 5 for i in range(B + 1)], color=BLUE, edgecolor='white', lw=1, zorder=2)
        ax.set_title(f'{lab} (n = {n})', loc='left', fontsize=11.2, color=INK)
        ax.set_xlim(0, 100)
        ax.set_xlabel('Rank of the true value (0-99)', fontsize=11.3)
        ax.tick_params(labelsize=10.6)
    fig.suptitle('Test 2b. Simulation-based calibration, 500 replicates (2 to 8,056 living species).\n'
                 'Dashed: expected count; dotted: 99% range if ranks are uniform', x=0.01, ha='left', fontsize=11.7, color=INK)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(f'{O}/sbc_rank_histograms.png', dpi=160)
    print('wrote sbc_rank_histograms.png')

# ---- test 4b: simulation study, coverage and error by node age
sim = rows('sim_study.tsv')
if sim:
    BINS = [(0, 5), (5, 10), (10, 20), (20, 40), (40, 60), (60, 101)]
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2))
    for arm, lab, c, dx in [('exact', 'Exact phylogram (tests the sampler)', BLUE, -0.12), ('dna', 'Phylogram from simulated DNA', ORANGE, 0.12)]:
        s = [x for x in sim if x['arm'] == arm and x['group'] == 'node']
        cov, err, ns = [], [], []
        for lo, hi in BINS:
            b = [x for x in s if lo <= float(x['true']) < hi]
            ns.append(len(b))
            cov.append(st.fmean(int(x['in95']) for x in b))
            err.append(100 * st.median(float(x['relerr']) for x in b))
        xs = [i + dx for i in range(len(BINS))]
        axes[0].plot(xs, cov, marker='o', color=c, lw=2, ms=6, label=lab)
        axes[1].plot(xs, err, marker='o', color=c, lw=2, ms=6, label=lab)
    tick = [f'{lo}-{hi if hi < 100 else "100"}\n(n={n})' for (lo, hi), n in zip(BINS, ns)]
    for ax in axes:
        grid(ax)
        ax.set_xticks(range(len(BINS)))
        ax.set_xticklabels(tick, fontsize=8.8)
        ax.tick_params(axis='y', labelsize=10.6)
        ax.set_xlabel('True node age (Ma)', fontsize=11.3)
    axes[0].axhline(0.95, color=GREY, ls='--', lw=1)
    axes[0].set_ylim(0.6, 1.0)
    axes[0].set_ylabel('Share of true ages inside\nthe 95% interval', fontsize=11.3)
    axes[0].set_title('Coverage of node ages', loc='left', fontsize=11.7, color=INK)
    axes[0].legend(loc='lower right', fontsize=10.6)
    axes[1].axhline(0, color=GREY, ls='--', lw=1)
    axes[1].set_ylabel('Median error of the\nposterior median (%)', fontsize=11.3)
    axes[1].set_title('Bias of node ages (positive = too old)', loc='left', fontsize=11.7, color=INK)
    fig.suptitle('Test 4b. 100 simulated trees (30 to 120 living species, 6,911 nodes), known true ages',
                 x=0.01, ha='left', fontsize=11.7, color=INK)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(f'{O}/simulation_coverage_by_age.png', dpi=160)
    print('wrote simulation_coverage_by_age.png')


# ---- RISE_AND_FALL.md test R1: rate diffusion through time (truth, independent intervals, diffusion; Tapestree on ffbd trees where run)
dr = rows('diffusion_rates.tsv')
if dr:
    tap = rows('diffusion_tapestree.tsv') or []
    scen = []
    for x in dr:
        if x['scenario'] not in scen: scen.append(x['scenario'])
    title = {'constant': 'Constant rates', 'speciation_falls': 'Speciation falls', 'extinction_rises': 'Extinction rises', 'one_sharp_shift': 'One sharp shift'}
    mids = [5 + 10 * i for i in range(10)]
    fig, axes = plt.subplots(2, len(scen), figsize=(3.0 * len(scen), 6.6), sharex=True, sharey=True)
    for j, sc in enumerate(scen):
        for i, rate in enumerate(('speciation', 'extinction')):
            ax = axes[i][j]; grid(ax)
            get = lambda fit, src=dr: next(([float(x[f'interval_{k + 1}']) for k in range(10)] for x in src if x['scenario'] == sc and x['rate'] == rate and x.get('fit', fit) == fit), None)
            ax.step([0] + [10 * (k + 1) for k in range(10)], [get('truth')[0]] + get('truth'), where='pre', color=INK, lw=1.6, label='True rate')
            ax.plot(mids, get('skyline'), 'o-', color=ORANGE, ms=3.5, lw=1.2, label='Independent intervals')
            ax.plot(mids, get('diffusion'), 'o-', color=BLUE, ms=3.5, lw=1.2, label='Diffusion through time (--rate-diffusion)')
            ax.plot(mids, get('const'), '--', color=GREY, lw=1.2, label='Constant rates')
            tp = get('tapestree', tap) if tap else None
            if tp: ax.plot(mids, tp, 's-', color=AQUA, ms=3.5, lw=1.2, label='Tapestree on fFBD trees (per-lineage diffusion)')
            if i == 0: ax.set_title(title.get(sc, sc), fontsize=14.4, color=INK)
            if i == 1: ax.set_xlabel('Age (Ma)', fontsize=13.5)
            if j == 0: ax.set_ylabel(('Speciation' if i == 0 else 'Extinction') + ' rate\n(per Myr)', fontsize=13.5)
            ax.set_xlim(100, 0); ax.set_ylim(0, 0.22); ax.tick_params(labelsize=12.7)
    h, l = [], []
    for ax in axes.flat:
        for hh, ll in zip(*ax.get_legend_handles_labels()):
            if ll not in l: h.append(hh); l.append(ll)
    fig.legend(h, l, loc='lower center', ncol=2, fontsize=12.7)
    fig.tight_layout(rect=(0, 0.19, 1, 1))
    fig.savefig(f'{O}/rate_diffusion_recovery.png', dpi=170)
    plt.close(fig)

