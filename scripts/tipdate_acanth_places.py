#!/usr/bin/env python3
"""Validation test 10e: where each Acanthuriformes fossil goes, in the published MrBayes analysis and in fFBD runs.

The place of a fossil is the branch of the tree of living species it attaches to (the living species below the first node above
it that has living species below it; living species shared by all sets only), named after the surgeonfish clades.
Writes a TSV: per fossil, for each set, the most probable place and its probability, and the overlap of each fFBD set with the
first set (sum over places of the smaller probability; 1 = same distribution, 0 = no place in common), and the probability in each fFBD set of
the most probable place of the first set.

  python3 scripts/tipdate_acanth_places.py --rename RENAME.tsv --out OUT.tsv --set NAME:FORMAT:FILES [--set ...]
  FORMAT: ffbd (burn-in 25% removed) or newick (as given)
"""
import argparse, collections, re

ap = argparse.ArgumentParser()
ap.add_argument('--set', action='append', required=True); ap.add_argument('--rename'); ap.add_argument('--out', required=True)
ap.add_argument('--burnin', type=float, default=0.25); ap.add_argument('--max-trees', type=int, default=2000)
a = ap.parse_args()
REN = {}
if a.rename:
    for ln in open(a.rename):
        q = ln.rstrip('\n').split('\t')
        if len(q) >= 2: REN[q[0]] = q[1]
isf = lambda t: t.startswith('FF_')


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
            if not n["ch"]: n["name"] = REN.get(m.group(0).strip("'\""), m.group(0).strip("'\""))
            i += len(m.group(0))
        if i < len(s) and s[i] == ":":
            i += 1; m = re.match(r"[-0-9.eE+]+", s[i:]); n["len"] = float(m.group(0)); i += len(m.group(0))
        return n
    return node()


def load(spec):
    name, fmt, files = spec.split(':', 2); T = []
    for fn in files.split(','):
        if fmt == 'ffbd':
            L = open(fn).read().splitlines(); k = len(L[0].split('\t')) - 1
            t = [l.split('\t')[k] for l in L[1:] if l.strip()]; T += t[int(len(t) * a.burnin):]
        else: T += [l.strip() for l in open(fn) if l.strip().startswith('(')]
    step = max(1, len(T) // a.max_trees)
    return name, [parse(s) for s in T[::step]]


def walk(t):
    par = {}; order = []; stk = [t]
    while stk:
        x = stk.pop(); order.append(x)
        for c in x["ch"]: par[id(c)] = x; stk.append(c)
    for x in reversed(order):
        x["set"] = frozenset([x["name"]]) if not x["ch"] else frozenset().union(*[c["set"] for c in x["ch"]])
    return par, order


sets = [load(s) for s in a.set]
COM = None
for _, T in sets:
    _, o = walk(T[0]); liv = frozenset(x["name"] for x in o if not x["ch"] and not isf(x["name"]))
    COM = liv if COM is None else COM & liv
gen = lambda t: [p for p in t.split('_') if p[:1].isupper() and not p.endswith('idae')][0]
G = collections.Counter(gen(t) for t in COM)
ACI = {'Acanthurus', 'Ctenochaetus', 'Zebrasoma', 'Paracanthurus', 'Prionurus'}
NAMED = [(ACI | {'Naso', 'Zanclus'}, 'stem Acanthuridae+Zanclidae'), (ACI | {'Naso'}, 'stem Acanthuridae'), (ACI, 'stem Acanthurinae'), ({'Naso'}, 'stem Naso'), ({'Zanclus'}, 'stem Zanclus'),
         ({'Luvarus'}, 'stem Luvarus'), ({'Zebrasoma', 'Paracanthurus'}, 'crown Acanthurinae: stem Zebrasoma+Paracanthurus'),
         ({'Acanthurus', 'Ctenochaetus'}, 'crown Acanthurinae: stem Acanthurus+Ctenochaetus'),
         ({'Acanthurus', 'Ctenochaetus', 'Zebrasoma', 'Paracanthurus'}, 'crown Acanthurinae: stem Acanthurus+Ctenochaetus+Zebrasoma+Paracanthurus'),
         ({'Acanthurus', 'Ctenochaetus', 'Prionurus'}, 'crown Acanthurinae: stem Acanthurus+Ctenochaetus+Prionurus'),
         ({'Zebrasoma', 'Paracanthurus', 'Prionurus'}, 'crown Acanthurinae: stem Zebrasoma+Paracanthurus+Prionurus')]


def name(S):
    if S == COM: return 'stem of all living (root)'
    g = collections.Counter(gen(t) for t in S); full = {k for k, v in g.items() if v == G[k]}
    for gs, nm in NAMED:
        if set(g) == gs and full == gs: return nm
    return 'inside ' + '+'.join(sorted(g)) + ' (%d species)' % len(S)


def places(T):
    out = collections.defaultdict(collections.Counter)
    for t in T:
        par, order = walk(t)
        for x in order:
            if not x["ch"] and isf(x["name"]):
                n = par[id(x)]
                while not (n["set"] & COM): n = par[id(n)]
                out[x["name"]][name(frozenset(n["set"] & COM))] += 1
    return {f: {k: v / len(T) for k, v in c.items()} for f, c in out.items()}


P = [(nm, places(T)) for nm, T in sets]
ref = P[0][1]
with open(a.out, 'w') as fh:
    fh.write('fossil\t' + '\t'.join('%s_top_place\t%s_p' % (nm, nm) for nm, _ in P) + '\t' + '\t'.join('overlap_%s_vs_%s' % (nm, P[0][0]) for nm, _ in P[1:]) + '\t' + '\t'.join('%s_p_at_%s_place' % (nm, P[0][0]) for nm, _ in P[1:]) + '\n')
    for f in sorted(ref):
        row = [f.replace('FF_', '')]
        for _, d in P:
            p = d.get(f, {}); k = max(p, key=p.get); row += [k, '%.2f' % p[k]]
        for _, d in P[1:]:
            p = d.get(f, {}); row.append('%.2f' % sum(min(ref[f].get(k, 0), p.get(k, 0)) for k in set(ref[f]) | set(p)))
        for _, d in P[1:]: row.append('%.2f' % d.get(f, {}).get(max(ref[f], key=ref[f].get), 0))
        fh.write('\t'.join(row) + '\n')
print('wrote', a.out)
