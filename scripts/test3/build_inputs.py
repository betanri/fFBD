#!/usr/bin/env python3
"""build_inputs.py OUTDIR [ROOT_AGE]: test 3a inputs for the bears, for fFBD, RevBayes 1.3.2 and MrBayes 3.2.7.

One model for all three programs:
  - no sequence data; fixed lambda 0.1, mu 0.05, psi 0.05, rho 1; root (MRCA of all sampled taxa) fixed at ROOT_AGE (45 Ma);
  - the tree of the 8 living bears fixed; fossils move inside their clades and may be sampled ancestors (r = 0);
  - every fossil keeps its uniform age window (RevBayes FBD tutorial, after Heath et al. 2014);
  - clade constraints (fossils as members): ailuropodinae, ingroup_total, ursinae. The two first are the two sides of the
    root, so every fossil is in a clade below the root (needed by the root-conditioned model in fFBD and MrBayes).
Writes OUTDIR/ffbd/input.txt, OUTDIR/revbayes/{taxa.tsv,constraints.Rev,backbone.nwk,initial.nwk,extant_nodes.Rev},
OUTDIR/mrbayes/bears3a.nex (no mcmc command; run.nex files are made by make_mb.py) and OUTDIR/model.tsv.
"""
import os, sys

OUT = sys.argv[1]
ROOT = float(sys.argv[2]) if len(sys.argv) > 2 else 45.0
LAM, MU, PSI, RHO = 0.1, 0.05, 0.05, 1.0

living = ['Ailuropoda_melanoleuca', 'Helarctos_malayanus', 'Melursus_ursinus', 'Tremarctos_ornatus',
          'Ursus_americanus', 'Ursus_arctos', 'Ursus_maritimus', 'Ursus_thibetanus']
# fossil: (min, max) age window, as in fast_fbd_test/data/bears_taxa.tsv and examples/bears_input.txt
win = {'Agriarctos_spp': (4.9, 7.75), 'Ailurarctos_lufengensis': (5.8, 8.2), 'Arctodus_simus': (0.012, 2.588),
       'Ballusia_elmensis': (13.7, 22.8), 'Indarctos_arctoides': (4.9, 9.7), 'Indarctos_punjabiensis': (4.9, 9.7),
       'Indarctos_vireti': (7.75, 8.7), 'Kretzoiarctos_beatrix': (11.2, 11.8), 'Parictis_montanus': (33.9, 37.2),
       'Ursavus_brevirhinus': (15.97, 16.9), 'Ursavus_primaevus': (13.65, 15.97), 'Ursus_abstrusus': (1.8, 5.3),
       'Ursus_spelaeus': (0.027, 0.25), 'Zaragocyon_daamsi': (20.0, 22.8)}
fossils = sorted(win)
# starting ages: window midpoints, two Indarctos moved apart so that no two fossils start at the same age
start = {f: 0.5 * (a + b) for f, (a, b) in win.items()}
start['Indarctos_arctoides'] = 7.25; start['Indarctos_punjabiensis'] = 7.35

A, H, M, T, UA, UR, UM, UT = living
panda_f = ['Agriarctos_spp', 'Ailurarctos_lufengensis', 'Indarctos_arctoides', 'Indarctos_punjabiensis',
           'Indarctos_vireti', 'Kretzoiarctos_beatrix']
ursinae_f = ['Ursus_abstrusus', 'Ursus_spelaeus']
ingroup_f = ['Arctodus_simus', 'Ballusia_elmensis', 'Parictis_montanus', 'Ursavus_brevirhinus', 'Ursavus_primaevus',
             'Zaragocyon_daamsi'] + ursinae_f
assert sorted(panda_f + ingroup_f) == fossils
constraints = [('ailuropodinae', [A] + panda_f),
               ('ingroup_total', [H, M, T, UA, UR, UM, UT] + ingroup_f),
               ('ursinae', [H, M, UA, UR, UM, UT] + ursinae_f)]
# living-species nodes (name, living members), as in the published bears input
ext_nodes = [('americanus_thibetanus', [UA, UT]), ('arctos_maritimus', [UR, UM]), ('helarctos_group', [H, UA, UT]),
             ('ursus_helarctos', [H, UA, UR, UM, UT]), ('ursinae', [H, M, UA, UR, UM, UT]),
             ('ingroup', [H, M, T, UA, UR, UM, UT]), ('root', living)]

# ---- starting tree: nodes are [age, name, children]; fossils as side branches (ladders) on chosen branches
def leaf(n, a=0.0): return [a, n, []]
def node(a, *ch): return [a, '', list(ch)]
def ladder(sub, fs, top):   # attach fossils fs as side branches on the branch above sub (below age top)
    fs = sorted(fs, key=lambda f: start[f]); cur = sub
    for i, f in enumerate(fs):
        hi = start[fs[i + 1]] if i + 1 < len(fs) else top
        assert sub[0] < start[f] < hi
        cur = node(start[f] + 0.5 * (hi - start[f]), cur, leaf(f, start[f]))
    return cur
am_th = node(3.0, leaf(UA), leaf(UT)); ar_ma = node(2.5, leaf(UR), leaf(UM))
helg = node(4.0, leaf(H), am_th); ush = node(5.0, helg, ar_ma)
urs = node(8.0, ladder(leaf(M), ursinae_f, 8.0), ush)
ing = node(20.0, ladder(leaf(T), ['Arctodus_simus', 'Ursavus_primaevus', 'Ursavus_brevirhinus', 'Ballusia_elmensis'], 20.0), urs)
ing = ladder(ing, ['Zaragocyon_daamsi', 'Parictis_montanus'], ROOT)
tree = node(ROOT, ladder(leaf(A), panda_f, ROOT), ing)

def nwk(n, pa=None):
    s = '(' + ','.join(nwk(c, n[0]) for c in n[2]) + ')' if n[2] else n[1]
    return s + (f':{pa - n[0]:.6f}' if pa is not None else ';')
def tipset(n): return {n[1]} if not n[2] else set().union(*map(tipset, n[2]))
backbone = node(ROOT, leaf(A), node(20.0, leaf(T), node(8.0, leaf(M), node(5.0, node(4.0, leaf(H), node(3.0, leaf(UA), leaf(UT))), node(2.5, leaf(UR), leaf(UM))))))

for sub in ('ffbd', 'revbayes', 'mrbayes'): os.makedirs(f'{OUT}/{sub}', exist_ok=True)

# ---- fFBD input (mode control: no clock, no data)
names = living + fossils; ids = {t: i for i, t in enumerate(names)}; N = len(names)
rows = {}; nxt = [N]
def number(n, p):
    if n[2]: i = nxt[0]; nxt[0] += 1; ch = [number(c, i) for c in n[2]]
    else: i = ids[n[1]]; ch = [-1, -1]
    rows[i] = (p, ch, n[0]); n.append(i); return i
number(tree, -1)
def walk(n):
    yield n
    for c in n[2]: yield from walk(c)
def mrca_living(mem):
    best = None
    for n in walk(tree):
        if n[2] and set(mem) <= tipset(n) and (best is None or len(tipset(n)) < len(tipset(best))): best = n
    return best[3]
o = ['FFBD 1', 'cond root', 'mode control', f'n {len(living)}', f'm {len(fossils)}', f'rho {RHO:g}', 'root_prior none',
     'origin_prior none', f'init_lambda {LAM}', f'init_mu {MU}', f'init_psi {PSI}', f'init_cond_age {ROOT}', 'init_clock 0.01',
     f'tips {N}']
o += [f'{ids[t]} {t} E 0 0' for t in living] + [f'{ids[f]} {f} F {win[f][0]} {win[f][1]}' for f in fossils]
o += [f'initial_tree {len(rows)}'] + [f'{i} {p} {c[0]} {c[1]} {a:.10f} 0' for i, (p, c, a) in sorted(rows.items())]
o += [f'constraints {len(constraints)}'] + [f'{nm} {len(m)} ' + ' '.join(str(ids[x]) for x in m) for nm, m in constraints]
o += [f'extant_nodes {len(ext_nodes)}'] + [f'{mrca_living(m)} {nm}' for nm, m in ext_nodes]
o += ['branches 0', 'terms 0']
open(f'{OUT}/ffbd/input.txt', 'w').write('\n'.join(o) + '\n')

# ---- RevBayes
rb = f'{OUT}/revbayes'
open(f'{rb}/taxa.tsv', 'w').write('taxon\tmin_age\tmax_age\n' + ''.join(f'{t}\t0.0\t0.0\n' for t in living) +
                                  ''.join(f'{f}\t{win[f][0]}\t{win[f][1]}\n' for f in fossils))
open(f'{rb}/constraints.Rev', 'w').write(''.join(f'cl_{nm} = clade(' + ','.join(f'"{x}"' for x in m) + ')\n' for nm, m in constraints) +
                                         'constraints = v(' + ','.join(f'cl_{nm}' for nm, _ in constraints) + ')\n')
open(f'{rb}/backbone.nwk', 'w').write(nwk(backbone) + '\n')
open(f'{rb}/initial.nwk', 'w').write(nwk(tree) + '\n')
open(f'{rb}/extant_nodes.Rev', 'w').write(''.join(f'age_{nm} := tmrca(fbd_tree, clade(' + ','.join(f'"{x}"' for x in m) + '))\n' for nm, m in ext_nodes))

# ---- MrBayes data and model (one site, ignored with mcmc data=no)
mb = ['#NEXUS', 'begin data;', f'  dimensions ntax={N} nchar=1;', '  format datatype=dna missing=? gap=-;', '  matrix']
mb += [f'    {t} A' for t in names] + ['  ;', 'end;', '', 'begin mrbayes;', '  set autoclose=yes nowarn=yes;']
cn = []
# MrBayes drops a second hard constraint that is the complement of the first ("duplicate"), although on a rooted tree
# it is not implied. So the panda side is a partial constraint (its MRCA excludes Tremarctos): with ingroup_total hard,
# this makes both sides of the root clades.
for nm, m in constraints:
    if nm == 'ailuropodinae': mb.append(f'  constraint {nm} partial = ' + ' '.join(m) + ' : Tremarctos_ornatus;')
    else: mb.append(f'  constraint {nm} hard = ' + ' '.join(m) + ';')
    cn.append(nm)
for nm, m in ext_nodes:
    if nm in ('ursinae', 'ingroup', 'root'): continue    # implied by the hard constraints
    out = [t for t in living if t not in m]
    mb.append(f'  constraint ext_{nm} partial = ' + ' '.join(m) + ' : ' + ' '.join(out) + ';'); cn.append('ext_' + nm)
mb += [f'  calibrate {f} = uniform({win[f][0]}, {win[f][1]});' for f in fossils]
mb += ['  prset topologypr = constraints(' + ','.join(cn) + ');',
       '  prset brlenspr = clock:fossilization;',
       f'  prset treeagepr = fixed({ROOT});',
       f'  prset speciationpr = fixed({LAM - MU:g}) extinctionpr = fixed({MU / LAM:g}) fossilizationpr = fixed({PSI / (MU + PSI):g});',
       f'  prset sampleprob = {RHO:g} samplestrat = random;',
       '  prset nodeagepr = calibrated clockratepr = fixed(1.0) clockvarpr = strict;',
       'end;']
open(f'{OUT}/mrbayes/bears3a.nex', 'w').write('\n'.join(mb) + '\n')

with open(f'{OUT}/model.tsv', 'w') as f:
    f.write('key\tvalue\n')
    for k, v in [('lambda', LAM), ('mu', MU), ('psi', PSI), ('rho', RHO), ('root_age', ROOT), ('conditioning', 'root (MRCA of all sampled taxa)'),
                 ('mrbayes_net_div', LAM - MU), ('mrbayes_turnover', MU / LAM), ('mrbayes_sampling_prop', PSI / (MU + PSI))]: f.write(f'{k}\t{v}\n')
    for nm, m in constraints: f.write(f'constraint_{nm}\t{",".join(m)}\n')
    for nm, m in ext_nodes: f.write(f'node_{nm}\t{",".join(m)}\n')
print('wrote', OUT)
