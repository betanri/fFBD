#!/usr/bin/env python3
"""mb_exact_cases.py OUTDIR: MrBayes 3.2.7 inputs for two small cases of test 3b that have an exact answer
(fFBD_nni_wt/scripts/revbayes_moves: make.py, exact.cpp, exact.tsv). Living tree (((A,B),C),(D,E)), root fixed at 20,
lambda 0.1, mu 0.05, psi 0.05, rho 0.5, one age per fossil. A check that MrBayes is given the same model as fFBD
(rho, root conditioning, rate parameterization) before the bears runs of test 3a."""
import os, sys
OUT = sys.argv[1]; os.makedirs(OUT, exist_ok=True)
cases = {'four': ({'F1': 5., 'F2': 7., 'F3': 12., 'F4': 3.}, [('ABC', 'ABC', ['F1', 'F2', 'F3', 'F4'])]),
         'six': ({'F1': 5., 'F2': 7., 'F3': 12., 'F4': 3., 'F5': 6., 'F6': 8.},
                 [('ABC', 'ABC', ['F1', 'F2', 'F3', 'F4']), ('DE', 'DE', ['F5', 'F6'])])}
LAM, MU, PSI, RHO, ROOT = 0.1, 0.05, 0.05, 0.5, 20.0
for c, (F, C) in cases.items():
    names = list('ABCDE') + list(F)
    L = ['#NEXUS', 'begin data;', f'  dimensions ntax={len(names)} nchar=1;', '  format datatype=dna missing=? gap=-;', '  matrix']
    L += [f'    {t} A' for t in names] + ['  ;', 'end;', 'begin mrbayes;', '  set autoclose=yes nowarn=yes;']
    cn = []
    for nm, liv, fs in C:
        # MrBayes drops a hard constraint that is the complement of an earlier one ("duplicate"): later ones are partial
        if not cn: L.append(f'  constraint c_{nm} hard = ' + ' '.join(list(liv) + fs) + ';')
        else: L.append(f'  constraint c_{nm} partial = ' + ' '.join(list(liv) + fs) + ' : ' + [t for t in 'ABCDE' if t not in liv][0] + ';')
        cn.append('c_' + nm)
    # living tree (((A,B),C),(D,E)): partial constraints with fossils free
    for nm, inn in (('AB', 'AB'), ('DE', 'DE'), ('ABC', 'ABC')):
        if any(nm == x[0] for x in C): continue
        out = [t for t in 'ABCDE' if t not in inn]
        L.append(f'  constraint e_{nm} partial = ' + ' '.join(inn) + ' : ' + ' '.join(out) + ';'); cn.append('e_' + nm)
    L += [f'  calibrate {f} = fixed({a});' for f, a in F.items()]
    L += ['  prset topologypr = constraints(' + ','.join(cn) + ');', '  prset brlenspr = clock:fossilization;',
          f'  prset treeagepr = fixed({ROOT});',
          f'  prset speciationpr = fixed({LAM - MU:g}) extinctionpr = fixed({MU / LAM:g}) fossilizationpr = fixed({PSI / (MU + PSI):g});',
          f'  prset sampleprob = {RHO:g} samplestrat = random;',
          '  prset nodeagepr = calibrated clockratepr = fixed(1.0) clockvarpr = strict;',
          '  set seed=7 swapseed=7;',
          f'  mcmcp data=no ngen=20000000 samplefreq=500 printfreq=5000000 nruns=2 nchains=1 mcmcdiagn=no file={c};',
          '  mcmc;', 'end;']
    open(f'{OUT}/{c}.nex', 'w').write('\n'.join(L) + '\n')
    with open(f'{OUT}/{c}.model.tsv', 'w') as f:
        f.write(f'root_age\t{ROOT}\n')
        for nm, liv, fs in C: f.write(f'constraint_{nm}\t' + ','.join(list(liv) + fs) + '\n')
        for nm, m in (('AB', 'AB'), ('ABC', 'ABC'), ('DE', 'DE'), ('root', 'ABCDE')): f.write(f'node_{nm}\t' + ','.join(m) + '\n')
print('wrote', OUT)
