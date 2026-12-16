#!/usr/bin/env python3
"""Do the chains of a tip-dating run agree on where the fossils go? (TIP_DATING.md, "Check the chains")

Ages can agree between chains while fossil places do not: a group of fossils can sit on one branch in one chain and on another
branch in the other. This script compares, for every fossil, its place in each chain. The place of a fossil is the branch of
the tree of living species it attaches to: the living species below the first node above the fossil that has living species
below it (a fossil in a clade of fossils takes the place of its clade). For each fossil the script reports the distance
between the chains (total variation distance of the two place distributions, 0 = same, 1 = no place in common; the largest
over pairs of chains) and whether it is a sampled ancestor. It also reports the average standard deviation of split
frequencies (ASDSF) over all clades, fossils included, that reach 10% in some chain.

  python3 scripts/tipdate_chain_check.py r1.trees r2.trees [r3.trees ...] [--burnin 0.25] [--max 0.2] [--out places.tsv]

Exit status 1 if any fossil's distance is above --max (default 0.2): run longer or more chains before using the results.
"""
import argparse, collections, itertools, re, sys
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument('trees', nargs='+'); ap.add_argument('--burnin', type=float, default=0.25)
ap.add_argument('--max', type=float, default=0.2); ap.add_argument('--out')
ap.add_argument('--fossil-prefix', default='FF_', help='fossil names start with this (default FF_)')
a = ap.parse_args()
if len(a.trees) < 2: sys.exit('give two chains or more')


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


isf = lambda t: t.startswith(a.fossil_prefix)


def chain(fn):
    L = open(fn).read().splitlines(); k = len(L[0].split('\t')) - 1
    T = [l.split('\t')[k] for l in L[1:] if l.strip()]; T = T[int(len(T) * a.burnin):]
    place = collections.defaultdict(collections.Counter); sa = collections.Counter(); split = collections.Counter()
    for s in T:
        t = parse(s); par = {}; order = []
        stk = [t]
        while stk:
            x = stk.pop(); order.append(x)
            for c in x["ch"]: par[id(c)] = x; stk.append(c)
        for x in reversed(order):
            x["set"] = frozenset([x["name"]]) if not x["ch"] else frozenset().union(*[c["set"] for c in x["ch"]])
            x["liv"] = (not isf(x["name"])) if not x["ch"] else any(c["liv"] for c in x["ch"])
            if x["ch"] and x is not t: split[x["set"]] += 1
        for x in order:
            if not x["ch"] and isf(x["name"]):
                n = par[id(x)]
                while not n["liv"]: n = par[id(n)]
                place[x["name"]][frozenset(y for y in n["set"] if not isf(y))] += 1
                sa[x["name"]] += x["len"] < 1e-9
    n = len(T)
    return n, {f: {k: v / n for k, v in c.items()} for f, c in place.items()}, {f: v / n for f, v in sa.items()}, {k: v / n for k, v in split.items()}


C = [chain(f) for f in a.trees]
fossils = sorted(set().union(*[set(c[1]) for c in C]))
allliv = frozenset().union(*[k for f in fossils for c in C for k in c[1].get(f, {})])
rows = []
for f in fossils:
    d = 0.0
    for (i, ci), (j, cj) in itertools.combinations(enumerate(C), 2):
        pi, pj = ci[1].get(f, {}), cj[1].get(f, {})
        d = max(d, sum(abs(pi.get(k, 0) - pj.get(k, 0)) for k in set(pi) | set(pj)) / 2)
    tops = []
    for c in C:
        p = c[1].get(f, {}); k = max(p, key=p.get) if p else None
        tops.append('%d species %.2f' % (len(k), p[k]) if k is not None else '-')
    rows.append((d, f, [c[2].get(f, 0) for c in C], tops))
rows.sort(reverse=True)
splits = set().union(*[set(k for k, v in c[3].items() if v >= 0.1) for c in C])
asdsf = float(np.mean([np.std([c[3].get(k, 0) for c in C]) for k in splits])) if splits else 0.0
bad = [r for r in rows if r[0] > a.max]
print('%d chains, %s trees after burn-in; %d fossils; ASDSF %.4f over %d clades' % (len(C), '/'.join(str(c[0]) for c in C), len(fossils), asdsf, len(splits)))
print('fossils whose place differs between chains (distance > %.2f): %d' % (a.max, len(bad)))
for d, f, sa, tops in rows[:max(len(bad), 5)]:
    print('  %.2f  %-45s  top place per chain: %s;  P(SA): %s' % (d, f, ' | '.join(tops), ' '.join('%.2f' % x for x in sa)))
if a.out:
    with open(a.out, 'w') as fh:
        fh.write('fossil\tdistance_between_chains\t' + '\t'.join('chain%d_top_place\tchain%d_P_SA' % (i + 1, i + 1) for i in range(len(C))) + '\n')
        for d, f, sa, tops in rows: fh.write('%s\t%.3f\t%s\n' % (f, d, '\t'.join('%s\t%.3f' % (t, s) for t, s in zip(tops, sa))))
sys.exit(1 if bad else 0)
