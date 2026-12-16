#!/usr/bin/env python3
"""Two time trees of the living species, face to face: a published tip-dating analysis (left) and fFBD (right).

Each tree is a summary of its posterior: the majority-rule clades of the living species (fossils pruned), each node at the
median age of the MRCA of its living species, with a bar for the 95% HPD. Lines join the same species.

  python3 scripts/tipdate_timetree_pair.py --left NAME:FORMAT:FILE[,FILE] --right NAME:FORMAT:FILE[,FILE] \
          [--rename RENAME.tsv] [--burnin 0.25] [--max-trees 500] [--title T] --out FIG.png
  FORMAT: ffbd (fFBD .trees: tree in the last column; burn-in removed) or newick (one tree per line, used as given)
"""
import argparse, re, statistics
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

ap = argparse.ArgumentParser()
ap.add_argument('--left', required=True); ap.add_argument('--right', required=True)
ap.add_argument('--rename'); ap.add_argument('--burnin', type=float, default=0.25)
ap.add_argument('--max-trees', type=int, default=500); ap.add_argument('--title', default='')
ap.add_argument('--out', required=True)
a = ap.parse_args()


def parse(s):
    s = re.sub(r"\[[^\]]*\]", "", s.strip()).rstrip(";"); i = 0
    def node():
        nonlocal i
        n = {"ch": [], "name": None, "len": 0.0}
        if s[i] == "(":
            i += 1
            while True:
                n["ch"].append(node())
                if s[i] == ",": i += 1; continue
                if s[i] == ")": i += 1; break
        m = re.match(r"[^,():;]+", s[i:])
        if m:
            if not n["ch"]: n["name"] = m.group(0).strip("'\"")
            i += len(m.group(0))
        if i < len(s) and s[i] == ":":
            i += 1; m = re.match(r"[-0-9.eE+]+", s[i:]); n["len"] = float(m.group(0)); i += len(m.group(0))
        return n
    return node()


REN = {}
if a.rename:
    for ln in open(a.rename):
        q = ln.rstrip("\n").split("\t")
        if len(q) >= 2: REN[q[0]] = q[1]


def load(spec):
    name, fmt, files = spec.split(':', 2); out = []
    for fn in files.split(','):
        if fmt == 'ffbd':
            L = open(fn).read().splitlines(); k = len(L[0].split('\t')) - 1
            T = [l.split('\t')[k] for l in L[1:] if l.strip()]; T = T[int(len(T) * a.burnin):]
        else:
            T = [l.strip() for l in open(fn) if l.strip().startswith('(')]
        out += T
    step = max(1, len(out) // a.max_trees)
    return name, out[::step]


def clade_ages(trees, is_living):
    """per tree: {frozenset of living tips: age} for every node (fossils pruned), heights above the youngest living tip"""
    res = []
    for s in trees:
        t = parse(s)
        def rn(x):
            if not x["ch"]: x["name"] = REN.get(x["name"], x["name"])
            for c in x["ch"]: rn(c)
        rn(t)
        dep = {}; liv = {}
        def walk(x, z):
            dep[id(x)] = z
            if not x["ch"]:
                L = frozenset([x["name"]]) if is_living(x["name"]) else frozenset()
            else:
                L = frozenset().union(*[walk(c, z + c["len"]) for c in x["ch"]])
            liv[id(x)] = L
            return L
        walk(t, 0.0)
        tipdep = []
        def td(x):
            if not x["ch"] and is_living(x["name"]): tipdep.append(dep[id(x)])
            for c in x["ch"]: td(c)
        td(t); H = max(tipdep)
        ages = {}
        def coll(x):
            L = liv[id(x)]
            if len(L) >= 2:
                kids = [liv[id(c)] for c in x["ch"]]
                if sum(1 for k in kids if k) >= 2:   # a split among living species
                    ages[L] = H - dep[id(x)]
            for c in x["ch"]: coll(c)
        coll(t)
        res.append(ages)
    return res


def consensus(per_tree, taxa):
    cnt = {}
    for ages in per_tree:
        for c in ages: cnt[c] = cnt.get(c, 0) + 1
    n = len(per_tree)
    cl = sorted([c for c, k in cnt.items() if k / n > 0.5], key=len, reverse=True)
    full = frozenset(taxa)
    if full not in cl: cl.insert(0, full)

    def build(S):
        kids = []; rem = set(S)
        for c in cl:
            if c < S and c <= rem and not any(c < k for k in kids):
                kids.append(c); rem -= c
        node = {"set": S, "ch": [build(k) for k in sorted(kids, key=len, reverse=True)] + [{"set": frozenset([t]), "ch": []} for t in sorted(rem)]}
        return node
    root = build(full)

    def stats(x):
        if x["ch"]:
            v = [ages[x["set"]] for ages in per_tree if x["set"] in ages]
            v = sorted(v); x["age"] = statistics.median(v)
            k = int(np.ceil(.95 * len(v))); w = [v[i + k - 1] - v[i] for i in range(len(v) - k + 1)]
            j = int(np.argmin(w)); x["hpd"] = (v[j], v[j + k - 1]); x["support"] = len(v) / len(per_tree)
            for c in x["ch"]: stats(c)
        else:
            x["age"] = 0.0
    stats(root)
    return root


def leaves(x): return [next(iter(x["set"]))] if not x["ch"] else [t for c in x["ch"] for t in leaves(c)]


lname, ltrees = load(a.left); rname, rtrees = load(a.right)
probe = parse(rtrees[0])
def alltips(x): return [x["name"]] if not x["ch"] else [t for c in x["ch"] for t in alltips(c)]
fossil_like = lambda n: n.startswith('FF_')
is_living = lambda n: not fossil_like(n)
lt = consensus(clade_ages(ltrees, is_living), [REN.get(t, t) for t in alltips(parse(ltrees[0])) if is_living(REN.get(t, t))])
rt = consensus(clade_ages(rtrees, is_living), [REN.get(t, t) for t in alltips(probe) if is_living(REN.get(t, t))])
common = set(leaves(lt)) & set(leaves(rt))

# order: left tree by its own ladderized order; right tree children rotated to follow the left order
lorder = leaves(lt); pos = {t: i for i, t in enumerate(lorder)}
def rot(x):
    if x["ch"]:
        for c in x["ch"]: rot(c)
        x["ch"].sort(key=lambda c: np.mean([pos[t] for t in leaves(c) if t in pos] or [1e9]))
rot(rt)
def ys(x, order):
    if not x["ch"]: x["y"] = order[next(iter(x["set"]))]
    else:
        for c in x["ch"]: ys(c, order)
        x["y"] = (min(c["y"] for c in x["ch"]) + max(c["y"] for c in x["ch"])) / 2
ys(lt, {t: i for i, t in enumerate(leaves(lt))}); ys(rt, {t: i for i, t in enumerate(leaves(rt))})

T = max(lt["hpd"][1], rt["hpd"][1]) * 1.04
N = max(len(leaves(lt)), len(leaves(rt)))
fig = plt.figure(figsize=(15, 0.17 * N + 2.2))
gap = 0.28   # fraction of the width for labels and connectors
axL = fig.add_axes([0.04, 0.07, (1 - gap) / 2 - 0.04, 0.86]); axR = fig.add_axes([0.5 + gap / 2, 0.07, (1 - gap) / 2 - 0.04, 0.86])
axM = fig.add_axes([(1 - gap) / 2, 0.07, gap, 0.86])
BLUE, ORANGE, GREY = '#2a6fdb', '#e8743b', '#9a9a9a'


def draw(ax, x, col):
    if x["ch"]:
        for c in x["ch"]:
            ax.plot([x["age"], x["age"]], [x["y"], c["y"]], color='black', lw=.8)
            ax.plot([x["age"], c["age"]], [c["y"], c["y"]], color='black', lw=.8)
            draw(ax, c, col)
        ax.plot(x["hpd"], [x["y"], x["y"]], color=col, lw=3.2, alpha=.35, solid_capstyle='butt')
        if x["support"] < 0.95:
            ax.text(x["age"], x["y"] + .35, '%.0f' % (100 * x["support"]), fontsize=5.5, color=GREY, ha='center')


draw(axL, lt, ORANGE); draw(axR, rt, BLUE)
for ax, inv in ((axL, True), (axR, False)):
    ax.set_xlim(T, 0) if inv else ax.set_xlim(0, T)
    ax.set_ylim(N - .5, -.5); ax.set_yticks([])
    for s in ('top', 'right', 'left'): ax.spines[s].set_visible(False)
    ax.set_xlabel('Ma'); ax.grid(axis='x', alpha=.25, lw=.6)
    for b in (66, 56, 33.9, 23.03, 5.33):
        if b < T: ax.axvline(b, color=GREY, lw=.5, ls=':', zorder=0)
short = lambda t: re.sub(r'_(USNM|CSIRO|STRI|UPR|EPLATE|BGI|CAS|KU|AMS|LACM)\w*$', '', re.sub(r'^[A-Z][a-z]+idae_', '', t)).replace('_', ' ')
ly = {t: i for i, t in enumerate(leaves(lt))}; ry = {t: i for i, t in enumerate(leaves(rt))}
axM.set_xlim(0, 1); axM.set_ylim(N - .5, -.5); axM.axis('off')
for t in leaves(lt):
    axM.text(0.01, ly[t], short(t), fontsize=6.3, va='center', ha='left', style='italic')
for t in leaves(rt):
    axM.text(0.99, ry[t], short(t), fontsize=6.3, va='center', ha='right', style='italic')
for t in common:
    axM.plot([0.40, 0.60], [ly[t], ry[t]], color=GREY, lw=.5, alpha=.8)
axL.set_title(lname, loc='left', fontsize=10.5, color=ORANGE)
axR.set_title(rname, loc='right', fontsize=10.5, color=BLUE)
fig.suptitle(a.title, x=.04, ha='left', fontsize=12)
plt.savefig(a.out, dpi=160); print('wrote', a.out, len(ltrees), len(rtrees), 'trees')
