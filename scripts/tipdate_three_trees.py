#!/usr/bin/env python3
"""Two tip-dated time trees WITH their fossils, and the phylogram of the living species, side by side.

Each time tree summarizes its posterior sample (clades over all taxa, fossils included). Default --summary allcompat, as
MrBayes sumt contype=allcompat: the majority-rule clades plus every compatible clade, in order of frequency; each node at the
median age of that clade over the trees that have it, each fossil at its median age (a dot and "SA" when it is a sampled
ancestor in more than half of the trees). --summary mcc: the maximum clade credibility tree with its own ages.
The phylogram (substitutions per site) is the tree the fFBD run was given. Tips of all panels are ordered to follow the
living species of the middle panel.

  python3 scripts/tipdate_three_trees.py --left NAME:FORMAT:FILE[,FILE] --mid NAME:FORMAT:FILE[,FILE] --phylogram P.nwk \
          [--rename RENAME.tsv] [--burnin 0.25] [--max-trees 400] [--title T] --out FIG.png
  FORMAT: ffbd (fFBD .trees: tree in the last column; burn-in removed) or newick (one tree per line, used as given)
"""
import argparse, re, textwrap
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; import matplotlib.ticker

ap = argparse.ArgumentParser()
ap.add_argument('--left', required=True); ap.add_argument('--mid', required=True); ap.add_argument('--phylogram', required=True); ap.add_argument('--right', help='optional third time tree, NAME:FORMAT:FILES')
ap.add_argument('--rename'); ap.add_argument('--burnin', type=float, default=0.25)
ap.add_argument('--max-trees', type=int, default=400); ap.add_argument('--title', default='')
ap.add_argument('--out', required=True); ap.add_argument('--summary', choices=['allcompat', 'mcc'], default='allcompat')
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
is_fossil = lambda n: n.startswith('FF_')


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
    return name, [prep(parse(s)) for s in out[::step]]


def prep(t):
    """rename tips, set ages (living tips at 0) and tip sets"""
    def rn(x, z):
        x["dep"] = z
        if not x["ch"]: x["name"] = REN.get(x["name"], x["name"])
        for c in x["ch"]: rn(c, z + c["len"])
    rn(t, 0.0)
    H = max(x["dep"] for x in nodes(t) if not x["ch"] and not is_fossil(x["name"]))
    for x in nodes(t):
        x["age"] = H - x["dep"]
        x["set"] = frozenset([x["name"]]) if not x["ch"] else None
    for x in post(t):
        if x["ch"]: x["set"] = frozenset().union(*[c["set"] for c in x["ch"]])
    return t


def nodes(t):
    out = [t]; i = 0
    while i < len(out): out += out[i]["ch"]; i += 1
    return out


def post(t):
    out = []
    def r(x):
        for c in x["ch"]: r(c)
        out.append(x)
    r(t); return out


def mcc(trees):
    cnt = {}
    for t in trees:
        for x in nodes(t):
            if x["ch"]: cnt[x["set"]] = cnt.get(x["set"], 0) + 1
    n = len(trees)
    best = max(trees, key=lambda t: sum(np.log(cnt[x["set"]] / n) for x in nodes(t) if x["ch"]))
    for x in nodes(best):
        if x["ch"]: x["support"] = cnt[x["set"]] / n
    return best


def allcompat(trees):
    n = len(trees); cnt = {}; ages = {}; fage = {}; fsa = {}
    for t in trees:
        for x in nodes(t):
            if x["ch"]:
                cnt[x["set"]] = cnt.get(x["set"], 0) + 1; ages.setdefault(x["set"], []).append(x["age"])
            elif is_fossil(x["name"]):
                fage.setdefault(x["name"], []).append(x["age"]); fsa[x["name"]] = fsa.get(x["name"], 0) + (x["len"] < 1e-9)
    full = nodes(trees[0])[0]["set"]
    acc = []
    for c in sorted(cnt, key=lambda c: (-cnt[c], len(c))):
        if len(c) < 2: continue
        if all(c <= d or d <= c or not (c & d) for d in acc): acc.append(c)
    if full not in acc: acc.append(full)
    def build(S):
        kids = []; rem = set(S)
        for c in sorted([c for c in acc if c < S], key=len, reverse=True):
            if c <= rem: kids.append(c); rem -= c
        x = {"set": S, "ch": [build(k) for k in kids] + [{"set": frozenset([t]), "ch": [], "name": t} for t in sorted(rem)]}
        x["age"] = float(np.median(ages[S])) if S in ages else 0.0; x["support"] = cnt.get(S, n) / n
        return x
    root = build(full)
    def fix(x, pa):
        if not x["ch"]:
            nm = x["name"]
            if is_fossil(nm):
                x["age"] = min(float(np.median(fage[nm])), pa); x["psa"] = fsa[nm] / n
            else: x["age"] = 0.0
            x["len"] = 0.0 if is_fossil(nm) and x["psa"] > .5 else 1.0
        else:
            x["age"] = min(x["age"], pa)
            for c in x["ch"]: fix(c, x["age"])
    fix(root, 1e9)
    return root


def living(x): return [t for t in x["set"] if not is_fossil(t)]


lname, ltr = load(a.left); mname, mtr = load(a.mid)
summ = allcompat if a.summary == 'allcompat' else mcc
L, M = summ(ltr), summ(mtr)
R = None
if a.right: rname, rtr = load(a.right); R = summ(rtr)
P = prep(parse(open(a.phylogram).read()))

# order: the middle tree ladderized (bigger clade first), then everything follows its living order
def ladder(x):
    for c in x["ch"]: ladder(c)
    x["ch"].sort(key=lambda c: -len(c["set"]))
ladder(M)
order = [t["name"] for t in post(M) if not t["ch"] and not is_fossil(t["name"])]
pos = {t: i for i, t in enumerate(order)}
def follow(x):
    for c in x["ch"]: follow(c)
    x["ch"].sort(key=lambda c: np.mean([pos[t] for t in living(c) if t in pos] or [1e9]))
follow(L); follow(P)
if R is not None: follow(R)


def place_y(t):
    k = 0
    def r(x):
        nonlocal k
        if not x["ch"]: x["y"] = k; k += 1
        else:
            for c in x["ch"]: r(c)
            x["y"] = (min(c["y"] for c in x["ch"]) + max(c["y"] for c in x["ch"])) / 2
    r(t); return k


nL, nM, nP = place_y(L), place_y(M), place_y(P)
N = max(nL, nM, nP, place_y(R) if R is not None else 0)
short = lambda t: re.sub(r'_(USNM|CSIRO|STRI|UPR|EPLATE|BGI|CAS|KU|AMS|LACM)\w*$', '', re.sub(r'^(FF_)?[A-Z][a-z]+idae_', '', t)).replace('_', ' ')
BLACK, RED, GREY, ORANGE, BLUE = '#222222', '#c23b3b', '#9a9a9a', '#e8743b', '#2a6fdb'
nc = 4 if R is not None else 3
# axis text at the size of the other figures of the repository when the image is shown 6 in wide; the species names need the full size
FW = 8 * nc; k = FW / 7.1; TICK, LAB, TITLE, NOTE = 7.5 * k, 8 * k, 8.5 * k, 6.5 * k
TOP = 6.4   # rows kept above the trees for the names of the epochs, on two levels
def wrap(t, inches):   # as few lines as fit in this width, of about the same length
    w = max(10, int(inches * 72 / (.6 * TITLE))); n = len(textwrap.wrap(t, w))
    while w > 10 and len(textwrap.wrap(t, w - 1)) == n: w -= 1
    return textwrap.fill(t, w)


head = wrap(a.title, FW - .5); FH = 0.15 * (N + TOP) + 1.75 * k
fig, axs = plt.subplots(1, nc, figsize=(FW, FH), gridspec_kw={'width_ratios': [1] * (nc - 1) + [.8]})


def draw_time(ax, t, col, name, T):
    for x in nodes(t):
        for c in x["ch"]:
            ax.plot([x["age"], x["age"]], [x["y"], c["y"]], color=BLACK, lw=.7)
            fossil = not c["ch"] and is_fossil(c["name"])
            ax.plot([x["age"], c["age"]], [c["y"], c["y"]], color=RED if fossil else BLACK, lw=.9 if fossil else .7)
        if x["ch"] and x.get("support", 1) < .95:
            ax.text(x["age"] + .4, x["y"] - .5, '%.0f' % (100 * x["support"]), fontsize=4.8, color=col, ha='right')
    for x in nodes(t):
        if not x["ch"]:
            f = is_fossil(x["name"])
            sa = f and x["len"] < 1e-9
            if sa: ax.plot([x["age"]], [x["y"]], 'o', ms=3.2, color=RED)
            ax.text(x["age"] - .4, x["y"], short(x["name"]) + ((' (SA %.0f%%)' % (100 * x['psa']) if 'psa' in x else ' (SA)') if sa else ''), fontsize=5.2, va='center', ha='left',
                    color=RED if f else BLACK, style='italic')
    ax.set_xlim(T, -14); ax.set_ylim(N, -TOP); ax.set_yticks([])
    for s in ('top', 'right', 'left'): ax.spines[s].set_visible(False)
    ax.set_xticks(range(0, int(T) + 1, 10 if T <= 100 else 20 if T <= 200 else 50)); ax.set_xlabel('Ma', fontsize=LAB); ax.tick_params(labelsize=TICK)
    ax.grid(axis='x', alpha=.25, lw=.6)
    for i, (b, lab) in enumerate(((66, 'K/Pg'), (56, 'Eocene'), (33.9, 'Oligocene'), (23.03, 'Miocene'))):
        y = -1.3 - 2.6 * ((i + 1) % 2)
        ax.plot([b, b], [N, y + .3], color=GREY, lw=.5, ls=':', zorder=0); ax.text(b, y, lab, fontsize=NOTE, color=GREY, ha='center', va='bottom')
    ax.set_title(wrap(name, 8), loc='left', fontsize=TITLE, color=col, pad=12)


T = max(L["age"], M["age"], R["age"] if R is not None else 0) * 1.03
draw_time(axs[0], L, ORANGE, lname, T); draw_time(axs[1], M, BLUE, mname, T)
if R is not None: draw_time(axs[2], R, '#2a9d8f', rname, T)
ax = axs[-1]
for x in nodes(P):
    for c in x["ch"]:
        ax.plot([x["dep"], x["dep"]], [x["y"], c["y"]], color=BLACK, lw=.7)
        ax.plot([x["dep"], c["dep"]], [c["y"], c["y"]], color=BLACK, lw=.7)
    if not x["ch"]:
        ax.text(x["dep"] + .002, x["y"], short(x["name"]), fontsize=5.2, va='center', ha='left', style='italic')
D = max(x["dep"] for x in nodes(P))
ax.set_xlim(0, D * 1.35); ax.set_ylim(N, -TOP); ax.set_yticks([])
for s in ('top', 'right', 'left'): ax.spines[s].set_visible(False)
ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(4)); ax.tick_params(labelsize=TICK)
ax.set_xlabel('substitutions per site', fontsize=LAB); ax.grid(axis='x', alpha=.25, lw=.6)
ax.set_title(wrap('Phylogram of the living species given to fFBD (DNA only)', 6.4), loc='left', fontsize=TITLE, pad=12)
fig.suptitle(head, x=.01, y=1 - .12 / FH, ha='left', va='top', fontsize=TITLE)
plt.tight_layout(); rd = fig.canvas.get_renderer()   # then the panels go down until their titles clear the heading
gap = (fig._suptitle.get_window_extent(rd).y0 - max(x.get_window_extent(rd).y1 for q in axs for x in (q.title, q._left_title))) / fig.dpi
fig.subplots_adjust(top=fig.subplotpars.top + (gap - .3) / FH); plt.savefig(a.out, dpi=150); print('wrote', a.out, len(ltr), len(mtr))
