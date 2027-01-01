#!/usr/bin/env python3
"""Summarize fFBD posterior trees into a dated tree with 95% intervals, and plot it.

The tree of living species is fixed in fFBD, so every sampled tree has the same living-species
nodes. For each one, this script collects its age across the samples (after burn-in, from one or
more chains) and reports the median, the mean and the 95% interval (highest posterior density,
HPD, by default; equal-tailed with --equal-tail).

Outputs (PREFIX = --out):
  PREFIX.tre        NEXUS tree of living species, node heights = posterior medians, annotated
                    with height_median, height_mean and height_95%_HPD (height_95%_CI with --equal-tail).
                    It opens in FigTree (Node Bars: height_95%_HPD) and in R with treeio::read.beast (ggtree geom_range).
  PREFIX_ages.tsv   one row per node: its living species, median, mean, 95% interval, width
  PREFIX.pdf/.png   the dated tree with a bar for each 95% interval (needs matplotlib; skip with --no-plot)

Usage:
  python3 scripts/ffbd_summary.py runs/bears_r1.trees runs/bears_r2.trees --out runs/bears_dated
  options: --burnin 0.1 (fraction of each file dropped; default 0.1)  --equal-tail
           --no-plot  --width 7 --height H (inches)  --title TEXT

Fossils are dropped from the summary: their attachments and ages vary between samples. A tip is
living if its age is 0 (below 1e-6 Myr) in every sample; give --extant FILE (one name per line)
to set the list yourself.
"""
import argparse, math, os, statistics, sys

def parse_newick(s):
    """Return (children, length, name) lists; node 0 is the root."""
    s = s.strip().rstrip(';')
    children, length, name = [], [], []
    def new_node():
        children.append([]); length.append(0.0); name.append(''); return len(children) - 1
    stack, last, i = [], None, 0
    while i < len(s):
        c = s[i]
        if c == '(':
            v = new_node()
            if stack: children[stack[-1]].append(v)
            stack.append(v); last = None; i += 1
        elif c == ',':
            last = None; i += 1
        elif c == ')':
            last = stack.pop(); i += 1
        elif c == ':':
            j = i + 1
            while j < len(s) and s[j] not in ',()[': j += 1
            length[last] = float(s[i + 1:j]); i = j
        elif c == '[':                       # skip comments and annotations
            i = s.index(']', i) + 1
        elif c.isspace():
            i += 1
        else:
            j = i
            while j < len(s) and s[j] not in ':,()[': j += 1
            if last is None:                 # a tip
                last = new_node(); children[stack[-1]].append(last) if stack else None
            name[last] = s[i:j].strip().strip("'\""); i = j
    return children, length, name, 0

def tree_ages(nw):
    children, length, name, root = parse_newick(nw)
    depth = [0.0] * len(children); order = [root]; k = 0
    while k < len(order):
        v = order[k]; k += 1
        for c in children[v]:
            depth[c] = depth[v] + length[c]; order.append(c)
    tips = [v for v in order if not children[v]]
    top = max(depth[v] for v in tips)
    age = [top - d for d in depth]
    return children, name, root, order, tips, age

def read_trees(path):
    with open(path) as fh:
        head = fh.readline().rstrip('\n').split('\t')
        col = head.index('fbd_tree') if 'fbd_tree' in head else len(head) - 1
        return [line.rstrip('\n').split('\t')[col] for line in fh if line.strip()]

def hpd(xs, mass=0.95):
    xs = sorted(xs); n = len(xs); k = max(1, int(math.ceil(mass * n)))
    best = min(range(n - k + 1), key=lambda i: xs[i + k - 1] - xs[i])
    return xs[best], xs[best + k - 1]

def equal_tail(xs, mass=0.95):
    xs = sorted(xs); n = len(xs); a = (1 - mass) / 2
    q = lambda p: xs[min(n - 1, max(0, int(round(p * (n - 1)))))]
    return q(a), q(1 - a)

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('trees', nargs='+'); ap.add_argument('--out', required=True)
    ap.add_argument('--burnin', type=float, default=0.1); ap.add_argument('--equal-tail', action='store_true')
    ap.add_argument('--extant'); ap.add_argument('--no-plot', action='store_true')
    ap.add_argument('--width', type=float, default=7.0); ap.add_argument('--height', type=float)
    ap.add_argument('--title', default='')
    a = ap.parse_args()

    samples = []
    for f in a.trees:
        t = read_trees(f); samples += t[int(len(t) * a.burnin):]
    if not samples: sys.exit('no trees after burn-in')
    parsed = [tree_ages(nw) for nw in samples]
    if a.extant:
        extant = {l.strip() for l in open(a.extant) if l.strip()}
    else:
        extant = None
        for children, name, root, order, tips, age in parsed:
            here = {name[v] for v in tips if age[v] < 1e-6}
            extant = here if extant is None else extant & here
    if not extant or len(extant) < 2: sys.exit('fewer than 2 living species found')

    ages, topo = {}, None
    for children, name, root, order, tips, age in parsed:
        below = {}
        for v in reversed(order):
            below[v] = frozenset([name[v]]) if (not children[v] and name[v] in extant) else \
                frozenset().union(*[below[c] for c in children[v]]) if children[v] else frozenset()
        nodes = {}
        for v in order:
            if sum(1 for c in children[v] if below[c]) >= 2: nodes[below[v]] = age[v]
        for s, x in nodes.items(): ages.setdefault(s, []).append(x)
        if topo is None: topo = set(nodes)
        elif set(nodes) != topo: sys.exit('the tree of living species differs between samples; is this an fFBD .trees file?')

    interval = equal_tail if a.equal_tail else hpd
    summ = {}
    for s, xs in ages.items():
        lo, hi = interval(xs)
        summ[s] = dict(median=statistics.median(xs), mean=statistics.fmean(xs), lo=lo, hi=hi)

    # living-species tree from the clade sets: parent = smallest strict superset
    clades = sorted(summ, key=len)
    root = clades[-1]
    kids = {s: [] for s in clades}
    for s in clades[:-1]:
        parent = min((t for t in clades if len(t) > len(s) and s < t), key=len)
        kids[parent].append(s)
    tip_parent = {}   # each living species hangs from its smallest clade
    for sp in extant:
        tip_parent[sp] = min((t for t in clades if sp in t), key=len)
    height = {s: summ[s]['median'] for s in clades}
    for s in sorted(clades, key=len, reverse=True):   # a child is never older than its parent
        for c in kids[s]: height[c] = min(height[c], height[s])

    def label(s):
        d = summ[s]
        return (f"[&height_median={d['median']:.6g},height_mean={d['mean']:.6g},"
                f"height_95%_{'CI' if a.equal_tail else 'HPD'}={{{d['lo']:.6g},{d['hi']:.6g}}}]")
    def nwk(s, parent_h=None):
        parts = [nwk(c, height[s]) for c in sorted(kids[s], key=lambda c: (-len(c), min(c)))]
        parts += [f"{sp}:{height[s]:.6g}" for sp in sorted(sp for sp, p in tip_parent.items() if p == s)]
        out = '(' + ','.join(parts) + ')' + label(s)
        return out + (f":{parent_h - height[s]:.6g}" if parent_h is not None else '')
    with open(a.out + '.tre', 'w') as fh:
        fh.write('#NEXUS\nbegin trees;\n\ttree fFBD_summary = [&R] ' + nwk(root) + ';\nend;\n')

    with open(a.out + '_ages.tsv', 'w') as fh:
        kind = 'equal-tailed' if a.equal_tail else 'HPD'
        fh.write(f'node\tn_species\tspecies\tmedian\tmean\tlo95\thi95\twidth\n')
        for k, s in enumerate(sorted(clades, key=lambda s: -summ[s]['median']), 1):
            d = summ[s]
            fh.write(f"n{k}\t{len(s)}\t{','.join(sorted(s))}\t{d['median']:.4f}\t{d['mean']:.4f}\t"
                     f"{d['lo']:.4f}\t{d['hi']:.4f}\t{d['hi'] - d['lo']:.4f}\n")
    print(f'{len(samples)} trees, {len(extant)} living species, {len(clades)} nodes; 95% {kind} intervals')
    print(f'wrote {a.out}.tre and {a.out}_ages.tsv')

    if a.no_plot: return
    try:
        import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    except ImportError:
        print('matplotlib not found: no plot (the .tre file opens in FigTree)'); return
    order_tips, ypos = [], {}
    def walk(s):
        for c in sorted(kids[s], key=lambda c: (-len(c), min(c))): walk(c)
        for sp in sorted(sp for sp, p in tip_parent.items() if p == s):
            ypos[sp] = len(order_tips); order_tips.append(sp)
    walk(root)
    def y_of(s):
        ys = [y_of(c) for c in kids[s]] + [ypos[sp] for sp, p in tip_parent.items() if p == s]
        ypos[s] = (min(ys) + max(ys)) / 2; return ypos[s]
    y_of(root)
    n = len(order_tips); H = a.height or max(2.5, 0.16 * n + 1)
    fs = 7.4 if n <= 60 else max(3, 7.4 - (n - 60) / 40)
    fig, ax = plt.subplots(figsize=(a.width, H))
    for s in clades:
        h = height[s]; ch = kids[s] + [sp for sp, p in tip_parent.items() if p == s]
        ys = [ypos[c] for c in ch]
        ax.plot([h, h], [min(ys), max(ys)], color='black', lw=0.7)
        for c in ch:
            ax.plot([h, height.get(c, 0.0)], [ypos[c], ypos[c]], color='black', lw=0.7)
        ax.plot([summ[s]['lo'], summ[s]['hi']], [ypos[s], ypos[s]], color='#2a7ae2', lw=3.5, alpha=0.45,
                solid_capstyle='butt', zorder=0)
    for sp in order_tips:
        ax.text(0, ypos[sp], ' ' + sp.replace('_', ' '), va='center', fontsize=fs, style='italic')
    top = max(summ[s]['hi'] for s in clades)
    ax.set_xlim(top * 1.03, -top * 0.35); ax.set_ylim(-1, n)
    ax.set_yticks([]); ax.set_xlabel('Age (Ma)', fontsize=7.9); ax.tick_params(labelsize=7.4)
    for side in ('left', 'right', 'top'): ax.spines[side].set_visible(False)
    ax.spines['bottom'].set_bounds(top * 1.03, 0)
    ax.set_xticks([t for t in ax.get_xticks() if 0 <= t <= top * 1.03])
    if a.title: ax.set_title(a.title, loc='left', fontsize=9)
    fig.tight_layout(); fig.savefig(a.out + '.pdf'); fig.savefig(a.out + '.png', dpi=200)
    print(f'wrote {a.out}.pdf and {a.out}.png (bars: 95% {kind} intervals)')

if __name__ == '__main__':
    main()
