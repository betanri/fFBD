#!/usr/bin/env python3
"""Node ages of full-DNA FBD (RevBayes) against fFBD on the same data set (tests 4a and 7a).
  compare_dna_ffbd.py DNA_BURN DNA1.log,DNA2.log FFBD1.log,FFBD2.log OUT.tsv
DNA_BURN: burn-in of the DNA chains, in generations; 10% of each fFBD log is dropped. Compares the columns age_n*."""
import sys
import numpy as np, pandas as pd

burn, dna, ff, out = int(sys.argv[1]), sys.argv[2].split(','), sys.argv[3].split(','), sys.argv[4]


def load(files, burn=None, frac=0.0):
    ds = []
    for f in files:
        d = pd.read_csv(f, sep='\t', comment='#')
        if burn is not None:
            d = d[d[d.columns[0]] >= burn]
        ds.append(d.iloc[int(len(d) * frac):])
    return pd.concat(ds), ds


def hpd(x, p=0.95):
    x = np.sort(x); n = len(x); k = int(np.floor(p * n)); w = x[k:] - x[:n - k]; i = np.argmin(w)
    return x[i], x[i + k]


D, Dl = load(dna, burn=burn)
F, Fl = load(ff, frac=0.1)
rows = []
for c in [c for c in D.columns if c.startswith('age_n') and c in F.columns]:
    a, b = D[c].values, F[c].values
    (al, ah), (bl, bh) = hpd(a), hpd(b)
    two = lambda l: 100 * abs(np.median(l[0][c]) / np.median(l[1][c]) - 1) if len(l) > 1 else np.nan
    rows.append(dict(node=c, dna_med=np.median(a), dna_lo=al, dna_hi=ah, ffbd_med=np.median(b), ffbd_lo=bl, ffbd_hi=bh,
                     diff_pct=100 * (np.median(b) / np.median(a) - 1), ffbd_med_in_dna=al <= np.median(b) <= ah,
                     overlap=not (bh < al or ah < bl), width_ratio=(bh - bl) / (ah - al), dna_chains_diff_pct=two(Dl), ffbd_chains_diff_pct=two(Fl)))
r = pd.DataFrame(rows)
r.to_csv(out, sep='\t', index=False, float_format='%.3f')
print(f'DNA samples {len(D)}, nodes {len(r)}')
print(f'fFBD against DNA: median {r.diff_pct.median():+.1f}%, mean absolute {r.diff_pct.abs().mean():.1f}%, largest {r.diff_pct.abs().max():.1f}%')
print(f'noise: DNA chains differ by {r.dna_chains_diff_pct.median():.1f}% at the median (largest {r.dna_chains_diff_pct.max():.1f}%), fFBD chains by {r.ffbd_chains_diff_pct.median():.1f}%')
print(f'fFBD median inside the DNA 95% interval: {r.ffbd_med_in_dna.sum()} of {len(r)}; intervals overlap: {r.overlap.sum()} of {len(r)}; width fFBD / DNA {r.width_ratio.median():.2f}')
