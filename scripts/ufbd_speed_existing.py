"""Run times of UFBD and fFBD from the runs already done (different hardware; the same-node test is speed_compare.py).
UFBD: wall seconds in each run's done file (cluster node, 4 chains on 4 cores, stopped by its own rule).
fFBD: ffbd.done of the test 5/6a pipeline (one laptop core, Apple M3 Max: 10 stepping-stone runs for 5 clocks + 2 chains of 500M)."""
import os, sys, statistics as st
# usage: ufbd_speed_existing.py TIMES_DIR WORK_DIR
# TIMES_DIR holds times_6b.txt, times_t5.txt, times_emp.txt (from the UFBD done files); WORK_DIR is the test 5/6a fFBD work folder
H, W = sys.argv[1], sys.argv[2]
def block(name, fn, key):
    u = {}
    for l in open(f'{H}/{fn}'):
        p = l.split(); u[key(p[0])] = int(p[2])
    out = [f'{name}']
    for ck in ('ucln', 'gbm'):
        v = [x / 60 for k, x in u.items() if k[-1] == ck]
        out.append(f'  UFBD {ck:4s} (4 cores): n {len(v)}, median {st.median(v):.1f} min, mean {st.mean(v):.1f}, longest {max(v) / 60:.1f} h')
    f = [float(open(f'{W}/ffbd_{k[0]}/{k[1]}/{k[2]}/ffbd.done').read().split()[0]) / 60 for k in u if k[-1] == 'ucln']
    out.append(f'  fFBD, 5 clocks compared + 2 chains (1 core): n {len(f)}, median {st.median(f):.1f} min, mean {st.mean(f):.1f}, longest {max(f):.1f} min')
    um = {ck: st.median([x / 60 for k, x in u.items() if k[-1] == ck]) for ck in ('ucln', 'gbm')}
    out.append(f'  median wall-time ratio UFBD / fFBD: {um["ucln"] / st.median(f):.1f} (ucln), {um["gbm"] / st.median(f):.1f} (gbm)')
    return '\n'.join(out)
k6 = lambda s: (s.split('/')[1], 'main', s.split('/')[2], s.split('/')[3])
k5 = lambda s: tuple(s.split('/')[1:5])
print('Run times from the runs already done. UFBD on cluster nodes (OSCER), fFBD on one laptop core (Apple M3 Max); hardware differs.\n')
print(block('Test 6b, 80 simulated data sets (DNA, Hessian from baseml)', 'times_6b.txt', k6))
print(block('Test 5 (5c/5g), simulated phylograms with a diagonal Hessian', 'times_t5.txt', k5))
print('\nPublished data sets (UFBD: 4 chains on 4 cores; fFBD: one chain of 2 billion proposals per core, test 4a runs)')
for l in open(f'{H}/times_emp.txt'): print('  UFBD', l.strip())
print('  fFBD bears, vipers, vipers 13 partitions, cetaceans: 282 to 370 s per chain of 2 billion proposals (exponential clock)')
print('\nLarge tree (1,153 living species, 599 fossils): UFBD ucln did not converge in about 4 days (max R-hat 1.13, min bulk ESS 26 at 9.8 million generations; second resume running); fFBD about 30 min per chain of 11 billion proposals on one laptop core, every node ESS > 1,000 (test 8a).')
