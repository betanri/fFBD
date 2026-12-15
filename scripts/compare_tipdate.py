#!/usr/bin/env python3
"""Compare dated trees of tip dating: fFBD (.trees) against full total-evidence FBD (RevBayes .trees, or MrBayes .t files).

  compare_tipdate.py --living-tree LIVING.nwk --placed FOSSIL_PLACEMENT.tsv --out PREFIX
                     --set NAME:FORMAT:BURNIN:FILE[,FILE...]  (one per program; FORMAT ffbd, revbayes, mrbayes or newick (one tree per line); BURNIN a fraction)

For every clade of the living-species tree (LIVING.nwk, the topology fFBD dates): median and 95% HPD of the age of the most recent
common ancestor of its living species. For every fossil: probability of being a sampled ancestor, and, for the fossils that fFBD
placed, the posterior probability that the fossil sits where fFBD placed it (same sister group, counting only living species and
placed fossils). Writes PREFIX_ages.tsv and PREFIX_fossils.tsv.
"""
import argparse, re, statistics, sys

ap = argparse.ArgumentParser(); ap.add_argument("--living-tree", required=True); ap.add_argument("--placed", required=True)
ap.add_argument("--out", required=True); ap.add_argument("--set", action="append", required=True)
ap.add_argument("--max-trees", type=int, default=2000)
ap.add_argument("--rename", help="TSV: name in a tree file, name used by fFBD (applied to every set)")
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


def tips(n): return [n["name"]] if not n["ch"] else [t for c in n["ch"] for t in tips(c)]


def hpd(x, q=0.95):
    x = sorted(x); k = max(1, int(round(q * len(x))))
    j = min(range(len(x) - k + 1), key=lambda i: x[i + k - 1] - x[i]); return x[j], x[j + k - 1]


living_t = parse(open(a.living_tree).read()); living = set(tips(living_t))
clades = []
def rec(n):
    if n["ch"]:
        clades.append(frozenset(tips(n)))
        for c in n["ch"]: rec(c)
rec(living_t)
plc = {}
for i, ln in enumerate(open(a.placed)):
    p = ln.rstrip("\n").split("\t")
    if i == 0: continue
    plc[p[0]] = (p[1], frozenset(p[2].split(",")) if p[2] else None)
placed = {f for f, (st, _) in plc.items() if st == "placed"}
anchors = living | placed


def read_trees(fmt, fn):
    out = []
    if fmt in ("ffbd", "revbayes"):
        lines = open(fn).read().splitlines(); hdr = lines[0].split("\t"); k = len(hdr) - 1
        for ln in lines[1:]:
            if ln.strip(): out.append(ln.split("\t")[k])
    elif fmt == "newick":   # one tree per line
        out = [ln.strip() for ln in open(fn) if ln.strip().startswith("(")]
    else:   # MrBayes .t: translate block, "tree gen.N = [&U] (...);"
        txt = open(fn).read(); tr = {}
        m = re.search(r"translate(.*?);", txt, re.S | re.I)
        if m:
            for item in m.group(1).split(","):
                q = item.split()
                if len(q) >= 2: tr[q[0]] = q[1]
        for m in re.finditer(r"tree\s+\S+\s*=\s*(?:\[[^\]]*\]\s*)*(\(.*?;)", txt):
            t = m.group(1)
            if tr: t = re.sub(r"([(,])(\d+)(?=[:,)])", lambda mm: mm.group(1) + tr[mm.group(2)], t)
            out.append(t)
    return out


REN = {}
if a.rename:
    for ln in open(a.rename):
        q = ln.rstrip("\n").split("\t")
        if len(q) >= 2: REN[q[0]] = q[1]


def summarize(trees):
    ages = {c: [] for c in clades}; root = []; sa = {f: 0 for f in plc}; same = {f: 0 for f in placed}; n = 0
    for s in trees:
        t = parse(s); n += 1
        if REN:
            def rn(x):
                if not x["ch"]: x["name"] = REN.get(x["name"], x["name"])
                for c in x["ch"]: rn(c)
            rn(t)
        # node ages: height of the root above a living tip, minus the depth of the node
        dep = {}
        def d(x, z):
            dep[id(x)] = z
            for c in x["ch"]: d(c, z + c["len"])
        d(t, 0.0)
        tipn = {}
        def tn(x):
            if not x["ch"]: tipn[x["name"]] = x
            for c in x["ch"]: tn(c)
        tn(t)
        H = max(dep[id(tipn[x])] for x in living if x in tipn)
        def age(x): return H - dep[id(x)]
        root.append(age(t))
        sets = {}
        def ts(x):
            sets[id(x)] = frozenset(tips(x)); [ts(c) for c in x["ch"]]
        ts(t)
        allnodes = []
        def an(x): allnodes.append(x); [an(c) for c in x["ch"]]
        an(t)
        tset = sets[id(t)]
        for c0 in clades:   # MRCA of the clade's living species (those in this tree): the deepest node whose tips contain them
            c = c0 & tset; best = None
            if len(c) < 2: ages[c0].append(float("nan")); continue
            for x in allnodes:
                if c <= sets[id(x)] and (best is None or len(sets[id(x)]) < len(sets[id(best)])): best = x
            ages[c0].append(age(best))
        par = {}
        def pp(x):
            for c in x["ch"]: par[id(c)] = x; pp(c)
        pp(t)
        for f in plc:
            if f not in tipn: continue
            x = tipn[f]
            if x["len"] < 1e-9: sa[f] += 1
            if f in placed:
                p = par[id(x)]; sib = [c for c in p["ch"] if c is not x][0]
                # climb while the sister side has no anchor taxa (free fossils only)
                while not (sets[id(sib)] & anchors) and id(p) in par:
                    x = p; p = par[id(x)]; sib = [c for c in p["ch"] if c is not x][0]
                if (sets[id(sib)] & anchors) - {f} == plc[f][1]: same[f] += 1
    return ages, root, {f: v / n for f, v in sa.items()}, {f: v / n for f, v in same.items()}, n


res = []
for spec in a.set:
    name, fmt, burn, files = spec.split(":", 3)
    trees = []
    for fn in files.split(","):
        tt = read_trees(fmt, fn); trees += tt[int(len(tt) * float(burn)):]
    if len(trees) > a.max_trees: trees = trees[:: max(1, len(trees) // a.max_trees)]
    res.append((name,) + summarize(trees))
    print(f"{name}: {res[-1][-1]} trees", file=sys.stderr)


def cname(c):
    return "crown (all living)" if c == frozenset(living) else ",".join(sorted(c)) if len(c) <= 3 else f"{len(c)} species: " + ",".join(sorted(c)[:2]) + ",..."

L = ["clade\t" + "\t".join(f"{r[0]}_median\t{r[0]}_hpd_lo\t{r[0]}_hpd_hi" for r in res)]
for c in sorted(clades, key=lambda c: -len(c)):
    row = [cname(c)]
    for r in res:
        x = [v for v in r[1][c] if v == v]
        if not x: row += ["", "", ""]; continue
        lo, hi = hpd(x); row += [f"{statistics.median(x):.3f}", f"{lo:.3f}", f"{hi:.3f}"]
    L.append("\t".join(row))
row = ["root of the tree (fossils included)"]
for r in res:
    lo, hi = hpd(r[2]); row += [f"{statistics.median(r[2]):.3f}", f"{lo:.3f}", f"{hi:.3f}"]
L.append("\t".join(row))
open(a.out + "_ages.tsv", "w").write("\n".join(L) + "\n")
F = ["fossil\tstatus\t" + "\t".join(f"{r[0]}_p_sampled_ancestor\t{r[0]}_p_same_place" for r in res)]
for f in sorted(plc):
    row = [f, plc[f][0]]
    for r in res: row += [f"{r[3].get(f, float('nan')):.3f}", f"{r[4][f]:.3f}" if f in placed else ""]
    F.append("\t".join(row))
open(a.out + "_fossils.tsv", "w").write("\n".join(F) + "\n")
print("\n".join(L)); print("\n".join(F))
