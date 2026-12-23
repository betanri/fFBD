#!/usr/bin/env python3
"""prune_set.py SRC OUT SEED [N]: test 3b on fewer fossils. Keeps one fossil per distinct age (chosen at random, fixed seed);
with N, then keeps N of those at random. Same model as SRC (lambda, mu, psi, rho, origin/root fixed), same tree of living species.

SRC is a build_set.py folder (SRC/ffbd/input.txt mode control, SRC/revbayes/, SRC/model.tsv). Writes the same layout in OUT:
  ffbd/input.txt        the dropped fossils are cut from the starting tree (each parent joined to its other child; ages unchanged)
  revbayes/taxa.tsv     kept taxa (fossils: their point age +- 1e-4, as build_set.py)
  revbayes/initial.nwk  the same pruned starting tree, so both programs start from one tree
  revbayes/constraints.Rev, model.tsv   every clade constraint restricted to the kept taxa; dropped if fewer than 2 members
                        are left or if its member set repeats an earlier one (the restricted constraint is implied by the original)
  revbayes/backbone.nwk, extant_nodes.Rev   copied (living species only)
  kept_fossils.tsv      kept fossils, their age and the number of fossils that shared it
If two kept fossils still share an age, their ages are moved apart by at most 0.002 Ma (as tipdate/steps/jitter.py).
"""
import collections, os, random, re, shutil, sys

SRC, OUT, SEED = sys.argv[1], sys.argv[2], int(sys.argv[3]); N = int(sys.argv[4]) if len(sys.argv) > 4 else None
if os.path.exists(OUT): raise SystemExit(f'{OUT} exists: not overwritten')
L = [l.rstrip('\n') for l in open(f'{SRC}/ffbd/input.txt')]
i = 0
while not L[i].startswith('tips '): i += 1
head = L[:i]
nt = int(L[i].split()[1]); tips = [l.split() for l in L[i + 1:i + 1 + nt]]; i += 1 + nt
nr = int(L[i].split()[1]); rows = [l.split() for l in L[i + 1:i + 1 + nr]]; i += 1 + nr
nc = int(L[i].split()[1]); cons = [l.split() for l in L[i + 1:i + 1 + nc]]; i += 1 + nc
ne = int(L[i].split()[1]); ext = [l.split() for l in L[i + 1:i + 1 + ne]]; i += 1 + ne
tail = L[i:]
name = {int(t[0]): t[1] for t in tips}
fos = [t for t in tips if t[2] == 'F']
assert all(abs(float(t[3]) - float(t[4])) < 1e-12 for t in fos), 'point ages only (test 3b)'

# one fossil per distinct age
R = random.Random(SEED)
by = collections.defaultdict(list)
for t in fos: by[float(t[3])].append(t[1])
keep = {a: R.choice(sorted(v)) for a, v in sorted(by.items())}
if N is not None and N < len(keep):
    ks = sorted(R.sample(sorted(keep), N)); keep = {a: keep[a] for a in ks}
kept = set(keep.values())
age = {t[1]: float(t[3]) for t in fos}
# ties among kept fossils (none if one per age): jitter as tipdate/steps/jitter.py
ka = collections.Counter(age[f] for f in kept); J = {}
if any(n > 1 for n in ka.values()):
    kf = sorted(kept); d = [.002 * (2 * k / (len(kf) - 1) - 1) for k in range(len(kf))]; random.Random(1).shuffle(d); J = dict(zip(kf, d))
newage = {f: age[f] + J.get(f, 0.0) for f in kept}
assert len(set(newage.values())) == len(kept)

# prune the starting tree
par = {int(r[0]): int(r[1]) for r in rows}; ch = {int(r[0]): [int(r[2]), int(r[3])] for r in rows}
nage = {int(r[0]): float(r[4]) for r in rows}; flag = {int(r[0]): r[5] for r in rows}
assert all(f == '0' for f in flag.values())
drop = [int(t[0]) for t in fos if t[1] not in kept]
root = next(v for v, p in par.items() if p == -1)
for d in drop:
    p = par.pop(d); o = [c for c in ch[p] if c != d][0]; g = par[p]
    if g == -1: par[o] = -1; root = o
    else: ch[g] = [o if c == p else c for c in ch[g]]; par[o] = g
    del par[p], ch[p], ch[d]
keept = [t for t in tips if t[2] == 'E' or t[1] in kept]
oldtip = [int(t[0]) for t in keept]
internals = sorted(v for v in par if ch[v][0] >= 0)
new = {v: k for k, v in enumerate(oldtip + internals)}
assert len(new) == 2 * len(keept) - 1
for f in kept: nage[next(int(t[0]) for t in tips if t[1] == f)] = newage[f]
for v in par:
    if ch[v][0] >= 0: assert all(nage[v] > nage[c] for c in ch[v]), v

# constraints restricted to the kept taxa
kn = {t[1] for t in keept}; seen = set(); ncons = []; dropped = []
for c in cons:
    m = [name[int(x)] for x in c[2:]]; mk = [x for x in m if x in kn]
    if len(mk) < 2 or frozenset(mk) in seen or len(mk) == len(kn): dropped.append(c[0]); continue
    seen.add(frozenset(mk)); ncons.append((c[0], mk))
tid = {t[1]: new[int(t[0])] for t in keept}
# check: each constraint holds on the pruned starting tree
memo = {}
def under(v):
    if v not in memo: memo[v] = {name[v]} if ch[v][0] < 0 else under(ch[v][0]) | under(ch[v][1])
    return memo[v]
for nm, m in ncons:
    s = set(m); v = next(int(t[0]) for t in tips if t[1] == m[0])
    while not s <= under(v): v = par[v]
    assert under(v) == s, nm

os.makedirs(f'{OUT}/ffbd'); os.makedirs(f'{OUT}/revbayes')
nf = len(kept); nl = sum(t[2] == 'E' for t in keept)
H = []
for l in head:
    k = l.split(' ', 1)[0]
    H.append(f'm {nf}' if k == 'm' else f'n {nl}' if k == 'n' else l)
out = H + [f'tips {len(keept)}']
for t in keept:
    a = newage.get(t[1], float(t[3]))
    out.append(f'{tid[t[1]]} {t[1]} {t[2]} {a!r} {a!r}' if t[2] == 'F' else f'{tid[t[1]]} {t[1]} {t[2]} {t[3]} {t[4]}')
out.append(f'initial_tree {len(new)}')
for v in sorted(new, key=new.get):
    c = ch[v]; cc = (-1, -1) if c[0] < 0 else (new[c[0]], new[c[1]])
    out.append(f'{new[v]} {new[par[v]] if par[v] >= 0 else -1} {cc[0]} {cc[1]} {nage[v]!r} 0')
out.append(f'constraints {len(ncons)}')
out += [f'{nm} {len(m)} ' + ' '.join(str(tid[x]) for x in m) for nm, m in ncons]
out.append(f'extant_nodes {len(ext)}')
out += [f'{new[int(v)]} {nm}' for v, nm in ext]
out += tail
open(f'{OUT}/ffbd/input.txt', 'w').write('\n'.join(out) + '\n')

with open(f'{OUT}/revbayes/taxa.tsv', 'w') as f:
    f.write('taxon\tmin_age\tmax_age\n')
    for t in keept:
        if t[2] == 'F': a = newage[t[1]]; f.write(f'{t[1]}\t{a - 1e-4:.6f}\t{a + 1e-4:.6f}\n')
        else: f.write(f'{t[1]}\t0.000000\t0.000000\n')
def nwk(v):
    s = name[v] if ch[v][0] < 0 else '(' + ','.join(nwk(c) for c in ch[v]) + ')'
    return s + (f':{nage[par[v]] - nage[v]:.10f}' if par[v] >= 0 else '')
open(f'{OUT}/revbayes/initial.nwk', 'w').write(nwk(root) + ';\n')
with open(f'{OUT}/revbayes/constraints.Rev', 'w') as f:
    f.write(f'### CLADE CONSTRAINTS restricted to the kept taxa (scripts/prune_set.py {SRC} seed {SEED})\n')
    for nm, m in ncons: f.write(f'{nm} = clade(' + ','.join(f'"{x}"' for x in m) + ')\n')
    f.write('constraints = v(' + ','.join(nm for nm, _ in ncons) + ')\n')
for fn in ('backbone.nwk', 'extant_nodes.Rev'): shutil.copy(f'{SRC}/revbayes/{fn}', f'{OUT}/revbayes/{fn}')
with open(f'{OUT}/model.tsv', 'w') as f:
    for l in open(f'{SRC}/model.tsv'):
        k = l.split('\t', 1)[0]
        if k.startswith('constraint_') or k == 'fossil_list': continue
        f.write(l)
    for nm, m in ncons: f.write(f'constraint_{nm}\t{",".join(m)}\n')
    f.write(f'fossil_list\t{",".join(t[1] for t in keept if t[2] == "F")}\n')
with open(f'{OUT}/kept_fossils.tsv', 'w') as f:
    f.write('fossil\tage\tfossils_with_this_age\n')
    for a, x in sorted(keep.items()): f.write(f'{x}\t{newage[x]:.6f}\t{len(by[a])}\n')
srt = sorted(newage.values())
print(f'wrote {OUT}: {nl} living, {nf} fossils (of {len(fos)}; {len(by)} distinct ages), {len(ncons)} constraints '
      f'({len(dropped)} dropped), jitter {"yes" if J else "none needed"}, smallest age gap {min(b - a for a, b in zip(srt, srt[1:])):.4f} Ma, '
      f'start root age {nage[root]:.4f}')
