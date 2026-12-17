#!/usr/bin/env python3
"""Keep the characters of a quarter of the living species (and of every fossil) in a simulated morphology matrix, as in real data
where only some living species are scored; characters that become constant are dropped (the model uses variable characters).

  python3 scripts/tipdate_subset_morph.py IN_MORPH.nex OUT_MORPH.nex SEED [--fraction 0.25]
Living species are named L.., fossils F.. (scripts/sim_te.py). At least 3 living species are kept.
"""
import argparse, random
ap = argparse.ArgumentParser(); ap.add_argument('inp'); ap.add_argument('out'); ap.add_argument('seed', type=int)
ap.add_argument('--fraction', type=float, default=0.25); a = ap.parse_args()
L = open(a.inp).read().splitlines()
i = [k for k, l in enumerate(L) if l.strip().lower() == 'matrix'][0]; j = [k for k, l in enumerate(L) if l.strip() == ';'][0]
rows = [l.split() for l in L[i + 1:j]]
liv = [n for n, _ in rows if n.startswith('L')]
keep = set(random.Random(a.seed).sample(liv, max(3, round(len(liv) * a.fraction))))
rows = [(n, s) for n, s in rows if not n.startswith('L') or n in keep]
cols = [c for c in range(len(rows[0][1])) if len({s[c] for _, s in rows if s[c] in '01'}) > 1]
rows = [(n, ''.join(s[c] for c in cols)) for n, s in rows]; w = max(len(n) for n, _ in rows)
out = ['#NEXUS', 'begin data;', f'  dimensions ntax={len(rows)} nchar={len(cols)};', '  format datatype=standard symbols="01" missing=? gap=-;',
       '  matrix'] + [f'    {n.ljust(w)} {s}' for n, s in rows] + ['  ;', 'end;']
open(a.out, 'w').write('\n'.join(out) + '\n')
print(f'{len(keep)} of {len(liv)} living species kept, {sum(n.startswith("F") for n, _ in rows)} fossils, {len(cols)} characters')
