#!/usr/bin/env python3
"""build_set.py OUT FFBD_INPUT RB_DIR LAMBDA MU PSI: tests 3a, 3b and 3c on a published data set, from its fFBD input.

One model for every program: no sequence data; lambda, mu, psi fixed; rho as in the input; the root (cond root) or the
origin (cond origin) fixed at the input's init_cond_age, so the input's starting tree is valid; the tree of living
species fixed; the input's clade constraints; each fossil with the age range of the input (windows: test 3a; one age,
the midpoint +- 1e-4: test 3b, input dna_set_pt_ffbd/input.txt).

Writes
  OUT/ffbd/input.txt        mode control (tests 3a, 3b)
  OUT/ffbd/input_fast.txt   mode fast, same model; run with --no-data --fix-fbd --timescale-move both --clock K (test 3c)
  OUT/revbayes/             taxa.tsv (taxon min_age max_age), constraints.Rev, backbone.nwk, initial.nwk, extant_nodes.Rev
                            (copied from RB_DIR, the RevBayes files built with the fFBD input by the converter)
  OUT/mrbayes/set.nex       cond root only (MrBayes 3.2.7 has no origin)
  OUT/model.tsv             fixed values, living members of every living node (node_<name>, node_root), constraints
"""
import os, shutil, sys

OUT, INP, RB = sys.argv[1:4]
LAM, MU, PSI = map(float, sys.argv[4:7])
L = [l.rstrip('\n') for l in open(INP)]
hdr = {}
i = 0
while not L[i].startswith('tips '):
    k, _, v = L[i].partition(' '); hdr[k] = v; i += 1
head = L[:i]
nt = int(L[i].split()[1]); tips = [l.split() for l in L[i + 1:i + 1 + nt]]; i += 1 + nt
assert L[i].startswith('initial_tree'); nr = int(L[i].split()[1]); rows = [l.split() for l in L[i + 1:i + 1 + nr]]; i += 1 + nr
assert L[i].startswith('constraints'); nc = int(L[i].split()[1]); cons = [l.split() for l in L[i + 1:i + 1 + nc]]; i += 1 + nc
assert L[i].startswith('extant_nodes'); ne = int(L[i].split()[1]); ext = [l.split() for l in L[i + 1:i + 1 + ne]]; i += 1 + ne
tail = L[i:]
COND = hdr['cond']; AGE = float(hdr['init_cond_age']); RHO = float(hdr['rho'])
name = {int(t[0]): t[1] for t in tips}; kind = {int(t[0]): t[2] for t in tips}
win = {t[1]: (float(t[3]), float(t[4])) for t in tips if t[2] == 'F'}
living = [t[1] for t in tips if t[2] == 'E']; fossils = [t[1] for t in tips if t[2] == 'F']
ch = {int(r[0]): [int(r[2]), int(r[3])] for r in rows}
root = next(int(r[0]) for r in rows if int(r[1]) == -1)
memo = {}
def liv(v):
    if v not in memo:
        memo[v] = ({name[v]} if kind[v] == 'E' else set()) if ch[v][0] < 0 else liv(ch[v][0]) | liv(ch[v][1])
    return memo[v]
clades = {frozenset(liv(v)) for v in ch if len(liv(v)) >= 2}
ext_nodes = [(nm, sorted(liv(int(v)))) for v, nm in ext]
constraints = [(c[0], [name[int(x)] for x in c[2:]]) for c in cons]

def newhead(mode):
    o = []
    for l in head:
        k = l.split(' ', 1)[0]
        if k == 'mode': l = f'mode {mode}'
        elif k in ('root_prior', 'origin_prior'): l = f'{k} none'
        elif k == 'init_lambda': l = f'init_lambda {LAM}'
        elif k == 'init_mu': l = f'init_mu {MU}'
        elif k == 'init_psi': l = f'init_psi {PSI}'
        o.append(l)
    return o
body = L[len(head):len(L) - len(tail)]
os.makedirs(f'{OUT}/ffbd', exist_ok=True)
open(f'{OUT}/ffbd/input.txt', 'w').write('\n'.join(newhead('control') + body + ['branches 0', 'terms 0']) + '\n')
open(f'{OUT}/ffbd/input_fast.txt', 'w').write('\n'.join(newhead('fast') + body + tail) + '\n')

os.makedirs(f'{OUT}/revbayes', exist_ok=True)
with open(f'{OUT}/revbayes/taxa.tsv', 'w') as f:
    f.write('taxon\tmin_age\tmax_age\n')
    for t in tips:     # a point age gets +-1e-4 My, as in the RevBayes point-age sets (else rounding puts the start tip outside)
        lo, hi = float(t[3]), float(t[4])
        if t[2] == 'F' and hi - lo < 2e-4: lo, hi = 0.5 * (lo + hi) - 1e-4, 0.5 * (lo + hi) + 1e-4
        f.write(f'{t[1]}\t{lo:.6f}\t{hi:.6f}\n')
for fn in ('constraints.Rev', 'backbone.nwk', 'initial.nwk', 'extant_nodes.Rev'): shutil.copy(f'{RB}/{fn}', f'{OUT}/revbayes/{fn}')
# the RevBayes taxon windows must be the fFBD ones
rbw = {}
for l in open(f'{RB}/fbd_taxa.tsv').read().split('\n')[1:]:
    p = l.split('\t')
    if len(p) == 3 and float(p[1]) > 0: rbw[p[0]] = (float(p[2]), float(p[1]))
for f_ in fossils:
    if f_ in rbw: assert abs(rbw[f_][0] - win[f_][0]) < 2e-4 and abs(rbw[f_][1] - win[f_][1]) < 2e-4, (f_, rbw[f_], win[f_])

if COND == 'root':
    os.makedirs(f'{OUT}/mrbayes', exist_ok=True)
    names = living + fossils
    mb = ['#NEXUS', 'begin data;', f'  dimensions ntax={len(names)} nchar=1;', '  format datatype=dna missing=? gap=-;', '  matrix']
    mb += [f'    {t} A' for t in names] + ['  ;', 'end;', '', 'begin mrbayes;', '  set autoclose=yes nowarn=yes;']
    cn = []
    hard = set()
    for nm, m in constraints:
        s = frozenset(m)
        comp = frozenset(names) - s
        if comp in hard: raise SystemExit(f'{nm}: complement of another hard constraint (MrBayes drops it)')
        hard.add(s); mb.append(f'  constraint {nm} hard = ' + ' '.join(m) + ';'); cn.append(nm)
    # every living node: a partial constraint (its living members : the other living species), fossils free
    for k, c in enumerate(sorted(clades, key=lambda c: (len(c), sorted(c)))):
        if len(c) == len(living): continue
        out = [t for t in living if t not in c]
        mb.append(f'  constraint ext_{k} partial = ' + ' '.join(sorted(c)) + ' : ' + ' '.join(out) + ';'); cn.append(f'ext_{k}')
    mb += [(f'  calibrate {f} = fixed({0.5 * (win[f][0] + win[f][1]):.6f});' if win[f][1] - win[f][0] < 1e-3 else
            f'  calibrate {f} = uniform({win[f][0]:.6f}, {win[f][1]:.6f});') for f in fossils]
    mb += ['  prset topologypr = constraints(' + ','.join(cn) + ');',
           '  prset brlenspr = clock:fossilization;',
           f'  prset treeagepr = fixed({AGE:g});',
           f'  prset speciationpr = fixed({LAM - MU:g}) extinctionpr = fixed({MU / LAM:g}) fossilizationpr = fixed({PSI / (MU + PSI):g});',
           f'  prset sampleprob = {RHO:g} samplestrat = random;',
           '  prset nodeagepr = calibrated clockratepr = fixed(1.0) clockvarpr = strict;',
           'end;']
    open(f'{OUT}/mrbayes/set.nex', 'w').write('\n'.join(mb) + '\n')

with open(f'{OUT}/model.tsv', 'w') as f:
    f.write('key\tvalue\n')
    for k, v in [('lambda', LAM), ('mu', MU), ('psi', PSI), ('rho', RHO), ('conditioning', COND), (f'{COND}_age', AGE),
                 ('mrbayes_net_div', LAM - MU), ('mrbayes_turnover', MU / LAM), ('mrbayes_sampling_prop', PSI / (MU + PSI))]:
        f.write(f'{k}\t{v}\n')
    if COND == 'root': f.write(f'root_age\t{AGE}\n')
    for nm, m in constraints: f.write(f'constraint_{nm}\t{",".join(m)}\n')
    for nm, m in ext_nodes: f.write(f'node_{nm}\t{",".join(m)}\n')
    f.write(f'node_root\t{",".join(living)}\n')
    f.write(f'fossil_list\t{",".join(fossils)}\n')
print(f'wrote {OUT}: cond {COND} {AGE}, {len(living)} living, {len(fossils)} fossils, {len(constraints)} constraints, {len(ext_nodes)} living nodes')
