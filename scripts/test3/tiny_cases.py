#!/usr/bin/env python3
"""tiny_cases.py OUTDIR: inputs for fFBD, RevBayes and MrBayes for the two small cases of exact_win.cpp (fossil age windows,
exact answer known). Living tree (((A,B),C),(D,E)) with root fixed at 20, lambda 0.1, mu 0.05, psi 0.05, rho 0.5.
Each case gets OUTDIR/CASE/{ffbd/input.txt, revbayes/*, mrbayes/run.nex, model.tsv}, the same layout as the bears."""
import os, sys
OUT = sys.argv[1]
LAM, MU, PSI, RHO, ROOT = 0.1, 0.05, 0.05, 0.5, 20.0
W = {'F1': (3, 7), 'F2': (5, 9), 'F3': (10, 14), 'F4': (1, 5), 'F5': (4, 8), 'F6': (6, 10)}
cases = {'four_win': (['F1', 'F2', 'F3', 'F4'], [('ABC', list('ABC') + ['F1', 'F2', 'F3', 'F4'])], {'C': ['F1', 'F2', 'F3', 'F4']}),
         'six_win': (['F1', 'F2', 'F3', 'F4', 'F5', 'F6'], [('ABC', list('ABC') + ['F1', 'F2', 'F3', 'F4']), ('DE', ['D', 'E', 'F5', 'F6'])],
                     {'C': ['F1', 'F2', 'F3', 'F4'], 'D': ['F5', 'F6']})}
ext = [('AB', 'AB'), ('ABC', 'ABC'), ('DE', 'DE'), ('root', 'ABCDE')]
NA = {'AB': 9.0, 'ABC': 14.0, 'DE': 10.0}

def leaf(n, a=0.0): return [a, n, []]
def node(a, *ch): return [a, '', list(ch)]
def nwk(n, pa=None):
    s = '(' + ','.join(nwk(c, n[0]) for c in n[2]) + ')' if n[2] else n[1]
    return s + (f':{pa - n[0]:.6f}' if pa is not None else ';')
def walk(n):
    yield n
    for c in n[2]: yield from walk(c)
def tipset(n): return {n[1]} if not n[2] else set().union(*map(tipset, n[2]))

for cname, (F, C, att) in cases.items():
    D = f'{OUT}/{cname}'
    for s in ('ffbd', 'revbayes', 'mrbayes'): os.makedirs(f'{D}/{s}', exist_ok=True)
    st = {f: 0.5 * sum(W[f]) for f in F}
    def lad(t, top):
        cur = leaf(t); fs = sorted(att.get(t, []), key=lambda f: st[f])
        for i, f in enumerate(fs):
            hi = st[fs[i + 1]] if i + 1 < len(fs) else top
            cur = node(st[f] + 0.5 * (hi - st[f]), cur, leaf(f, st[f]))
        return cur
    tree = node(ROOT, node(NA['ABC'], node(NA['AB'], lad('A', 9), lad('B', 9)), lad('C', 14)), node(NA['DE'], lad('D', 10), lad('E', 10)))
    back = node(ROOT, node(14, node(9, leaf('A'), leaf('B')), leaf('C')), node(10, leaf('D'), leaf('E')))
    names = list('ABCDE') + F; ids = {t: i for i, t in enumerate(names)}; N = len(names)
    rows = {}; nxt = [N]
    def number(n, p):
        if n[2]: i = nxt[0]; nxt[0] += 1; ch = [number(c, i) for c in n[2]]
        else: i = ids[n[1]]; ch = [-1, -1]
        rows[i] = (p, ch, n[0]); n.append(i); return i
    number(tree, -1)
    def mrca(m):
        best = None
        for n in walk(tree):
            if n[2] and set(m) <= tipset(n) and (best is None or len(tipset(n)) < len(tipset(best))): best = n
        return best[3]
    o = ['FFBD 1', 'cond root', 'mode control', 'n 5', f'm {len(F)}', f'rho {RHO}', 'root_prior none', 'origin_prior none',
         f'init_lambda {LAM}', f'init_mu {MU}', f'init_psi {PSI}', f'init_cond_age {ROOT}', 'init_clock 0.05', f'tips {N}']
    o += [f'{ids[t]} {t} E 0 0' for t in 'ABCDE'] + [f'{ids[f]} {f} F {W[f][0]} {W[f][1]}' for f in F]
    o += [f'initial_tree {len(rows)}'] + [f'{i} {p} {c[0]} {c[1]} {a:.10f} 0' for i, (p, c, a) in sorted(rows.items())]
    o += [f'constraints {len(C)}'] + [f'c_{nm} {len(m)} ' + ' '.join(str(ids[x]) for x in m) for nm, m in C]
    o += [f'extant_nodes {len(ext)}'] + [f'{mrca(m)} {nm}' for nm, m in ext] + ['branches 0', 'terms 0']
    open(f'{D}/ffbd/input.txt', 'w').write('\n'.join(o) + '\n')
    rb = f'{D}/revbayes'
    open(f'{rb}/taxa.tsv', 'w').write('taxon\tmin_age\tmax_age\n' + ''.join(f'{t}\t0.0\t0.0\n' for t in 'ABCDE') + ''.join(f'{f}\t{W[f][0]:.1f}\t{W[f][1]:.1f}\n' for f in F))
    open(f'{rb}/constraints.Rev', 'w').write(''.join(f'cl_{nm} = clade(' + ','.join(f'"{x}"' for x in m) + ')\n' for nm, m in C) + 'constraints = v(' + ','.join(f'cl_{nm}' for nm, _ in C) + ')\n')
    open(f'{rb}/backbone.nwk', 'w').write(nwk(back) + '\n'); open(f'{rb}/initial.nwk', 'w').write(nwk(tree) + '\n')
    open(f'{rb}/extant_nodes.Rev', 'w').write(''.join(f'age_{nm} := tmrca(fbd_tree, clade(' + ','.join(f'"{x}"' for x in m) + '))\n' for nm, m in ext))
    L = ['#NEXUS', 'begin data;', f'  dimensions ntax={N} nchar=1;', '  format datatype=dna missing=? gap=-;', '  matrix'] + [f'    {t} A' for t in names]
    L += ['  ;', 'end;', 'begin mrbayes;', '  set autoclose=yes nowarn=yes;']
    cn = []
    for nm, m in C:   # MrBayes drops a hard constraint that is the complement of an earlier one ("duplicate"): later ones are partial
        if not cn: L.append(f'  constraint c_{nm} hard = ' + ' '.join(m) + ';')
        else: L.append(f'  constraint c_{nm} partial = ' + ' '.join(m) + ' : ' + [t for t in 'ABCDE' if t not in m][0] + ';')
        cn.append('c_' + nm)
    for nm, inn in (('AB', 'AB'), ('DE', 'DE')):
        if any(nm == x[0] for x in C): continue
        L.append(f'  constraint e_{nm} partial = ' + ' '.join(inn) + ' : ' + ' '.join(t for t in 'ABCDE' if t not in inn) + ';'); cn.append('e_' + nm)
    L += [f'  calibrate {f} = uniform({W[f][0]}, {W[f][1]});' for f in F]
    L += ['  prset topologypr = constraints(' + ','.join(cn) + ');', '  prset brlenspr = clock:fossilization;', f'  prset treeagepr = fixed({ROOT});',
          f'  prset speciationpr = fixed({LAM - MU:g}) extinctionpr = fixed({MU / LAM:g}) fossilizationpr = fixed({PSI / (MU + PSI):g});',
          f'  prset sampleprob = {RHO:g} samplestrat = random;', '  prset nodeagepr = calibrated clockratepr = fixed(1.0) clockvarpr = strict;', 'end;']
    open(f'{D}/mrbayes/{cname}.nex', 'w').write('\n'.join(L) + '\n')
    with open(f'{D}/model.tsv', 'w') as f:
        f.write(f'key\tvalue\nroot_age\t{ROOT}\n')
        for nm, m in C: f.write(f'constraint_{nm}\t' + ','.join(m) + '\n')
        for nm, m in ext: f.write(f'node_{nm}\t' + ','.join(m) + '\n')
print('wrote', OUT)
