"""Speed of fFBD against UFBD on the same cluster nodes, data sets and chain count.
usage: speed_compare.py RUNS_DIR OUT_PREFIX
RUNS_DIR: the cluster run folders (each run: c1..c4 .log, done)
Inputs beside this script: times_6b.txt and times_emp.txt (UFBD wall seconds from its done files).
UFBD stops by its own rule (R-hat <= 1.01, bulk and tail ESS >= 400 for every parameter).
fFBD runs a fixed length (500 million proposals per chain on simulated sets, 2 billion on published ones),
so its node ages are checked against the same rule: max split R-hat and min bulk ESS over node-age columns,
4 chains pooled after 10% burn-in (sims) or 5% (published; the 100 million burn-in is already removed)."""
import sys, glob, os, re, statistics as st
import numpy as np, pandas as pd

H = os.path.dirname(os.path.abspath(__file__)); R, OUT = sys.argv[1], sys.argv[2]

def ess(x):
    x = np.asarray(x, float); n = len(x)
    if n < 10 or x.std() == 0: return float('nan')
    x = x - x.mean(); f = np.fft.rfft(x, 2 * n); ac = np.fft.irfft(f * np.conj(f))[:n]; ac /= ac[0]
    s, t = 0.0, 1
    while t + 1 < n:
        p = ac[t] + ac[t + 1]
        if p < 0: break
        s += p; t += 2
    return n / (1 + 2 * s - 0) if s > 0 else float(n)

def rhat(chains):
    h = [c[i * len(c) // 2:(i + 1) * len(c) // 2] for c in chains for i in (0, 1)]; n = min(len(c) for c in h)
    h = np.array([c[:n] for c in h]); m = h.mean(1); W = h.var(1, ddof=1).mean(); B = n * m.var(ddof=1)
    return float(np.sqrt(((n - 1) / n * W + B / n) / W)) if W > 0 else float('nan')

rows = []
for d in sorted(glob.glob(f'{R}/*')):
    name = os.path.basename(d); done = f'{d}/done'
    if not os.path.exists(done): continue
    ds, ck = name.rsplit('_', 1); sec = int(open(done).read().split()[1])
    L = [pd.read_csv(f, sep='\t') for f in sorted(glob.glob(f'{d}/c?.log'))]
    if len(L) < 4: continue
    b = 0.05 if ds.startswith('emp_') else 0.10
    L = [x.iloc[int(len(x) * b):] for x in L]
    cols = [c for c in L[0].columns if c.startswith('age_') or c in ('root_age_tree',)]
    es = [sum(ess(x[c]) for x in L) for c in cols]; rh = [rhat([x[c].values for x in L]) for c in cols]
    rows.append(dict(ds=ds, clock=ck, ffbd_sec=sec, min_ess=np.nanmin(es), max_rhat=np.nanmax(rh), n_ages=len(cols)))
F = pd.DataFrame(rows)

u = []
for l in open(f'{H}/times_6b.txt'):
    p = l.split(); _, lev, ds, ck, _ = p[0].split('/'); u.append(dict(ds=ds, uclock=ck, ufbd_sec=int(p[2]), ufbd_done=True))
for l in open(f'{H}/times_emp.txt'):
    p = l.split(); ds, ck = p[0].split('/')
    if p[1] == 'seconds': u.append(dict(ds='emp_' + ds, uclock=ck, ufbd_sec=int(p[2]), ufbd_done=True))
    else: u.append(dict(ds='emp_' + ds, uclock=ck, ufbd_sec=float('nan'), ufbd_done=False, ufbd_note=' '.join(p[2:])))
U = pd.DataFrame(u); U['clock'] = U.uclock.map({'ucln': 'ln', 'gbm': 'acln'})
M = U.merge(F, on=['ds', 'clock'], how='left'); M['ratio'] = M.ufbd_sec / M.ffbd_sec
M.to_csv(f'{OUT}_runs.tsv', sep='\t', index=False)

def grp(ds): return 'published' if ds.startswith('emp_') else ('sim dense' if 'dense' in ds else 'sim sparse')
M['group'] = M.ds.map(grp)
with open(f'{OUT}.txt', 'w') as o:
    def p(*a): print(*a); print(*a, file=o)
    p('Speed: UFBD 0.1.7 and fFBD on the same cluster (OSCER normal nodes), 4 chains on 4 cores each, same data sets.')
    p('UFBD stops by its rule (R-hat <= 1.01, ESS >= 400); fFBD runs a fixed length and is checked by the same numbers on its node ages.\n')
    for g in ('sim sparse', 'sim dense'):
        for uc in ('ucln', 'gbm'):
            x = M[(M.group == g) & (M.uclock == uc) & M.ffbd_sec.notna()]
            if not len(x): continue
            p(f'{g:10s} UFBD {uc:4s} vs fFBD {x.clock.iloc[0]:4s}: n {len(x)}; median minutes UFBD {x.ufbd_sec.median() / 60:.1f}, fFBD {x.ffbd_sec.median() / 60:.1f}; '
              f'median ratio {x.ratio.median():.1f}x (range {x.ratio.min():.1f} to {x.ratio.max():.0f}); fFBD faster in {(x.ratio > 1).sum()} of {len(x)}; '
              f'fFBD meets R-hat<=1.01 and ESS>=400 in {((x.max_rhat <= 1.01) & (x.min_ess >= 400)).sum()} of {len(x)}')
    p('')
    for _, r in M[M.group == 'published'].sort_values(['ds', 'uclock']).iterrows():
        us = f'{r.ufbd_sec / 3600:.2f} h' if r.ufbd_done else f'not finished at 47.5 h ({r.get("ufbd_note", "")})'
        fs = f'{r.ffbd_sec / 60:.1f} min (max R-hat {r.max_rhat:.3f}, min ESS {r.min_ess:.0f})' if pd.notna(r.ffbd_sec) else 'pending'
        p(f'{r.ds[4:]:14s} UFBD {r.uclock:4s}: {us:70s} fFBD {r.clock:4s}: {fs}')

    p('')
    p('Scaled to UFBD\'s standard: fFBD time x max(1, 400 / min ESS), assuming ESS grows in proportion to chain length')
    p('(this cannot fix chains that disagree; R-hat is reported as is).')
    for g in ('sim sparse', 'sim dense'):
        for uc in ('ucln', 'gbm'):
            x = M[(M.group == g) & (M.uclock == uc) & M.ffbd_sec.notna()].copy()
            if not len(x): continue
            x['need'] = x.ffbd_sec * np.maximum(1, 400 / x.min_ess); x['r2'] = x.ufbd_sec / x.need
            p(f'{g:10s} UFBD {uc:4s}: fFBD median min ESS {x.min_ess.median():.0f}, median max R-hat {x.max_rhat.median():.3f}; '
              f'scaled fFBD median {x.need.median() / 60:.1f} min; median ratio {x.r2.median():.1f}x (range {x.r2.min():.2f} to {x.r2.max():.0f}); '
              f'fFBD faster in {(x.r2 > 1).sum()} of {len(x)}')
