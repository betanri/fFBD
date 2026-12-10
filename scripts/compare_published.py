"""Compare fFBD node ages with published node ages on the same topology.
   compare_published.py PUBLISHED_AGES.tsv CLADES.tsv OUT.tsv LOG [LOG ...]
   PUBLISHED_AGES.tsv: n_tips height_median height_mean hpd_lo hpd_hi posterior tips (comma-separated; one row per node of the published tree)
   CLADES.tsv: node n_tips tips (fFBD extant nodes); LOG: fFBD .log files (post burn-in), pooled after checking agreement."""
import sys, csv, statistics as st
pub_f, cl_f, out_f, logs = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]
def hpd(x, p=0.95):
    x = sorted(x); n = len(x); k = int(round(p * n))
    i = min(range(n - k + 1), key=lambda j: x[j + k - 1] - x[j]); return x[i], x[i + k - 1]
def ess(x):
    n = len(x); m = st.fmean(x); v = st.pvariance(x)
    if v == 0: return float('nan')
    s = 0.0
    for lag in range(1, n // 2):
        r = sum((x[i] - m) * (x[i + lag] - m) for i in range(n - lag)) / (n * v)
        if r < 0.05: break
        s += r
    return n / (1 + 2 * s)
cols = {}
for lf in logs:
    rows = list(csv.reader(open(lf), delimiter='\t'))
    h = rows[0]
    for j, c in enumerate(h):
        if c.startswith('age_n') or c in ('root_age_tree', 'cond_age'):
            cols.setdefault(c, []).append([float(r[j]) for r in rows[1:] if len(r) == len(h)])
clade = {}
for r in list(csv.reader(open(cl_f), delimiter='\t'))[1:]:
    clade[frozenset(r[2].split(','))] = 'age_' + r[0]
pub = list(csv.reader(open(pub_f), delimiter='\t'))[1:]
alltips = max((frozenset(r[6].split(',')) for r in pub), key=len)
out = []
for r in pub:
    T = frozenset(r[6].split(','))
    if len(T) < 2: continue
    c = 'root_age_tree' if T == alltips and 'root_age_tree' in cols and clade.get(T) is None else clade.get(T)
    if c is None or c not in cols: continue
    ch = cols[c]; pooled = [v for x in ch for v in x]
    med = st.median(pooled); lo, hi = hpd(pooled)
    meds = [st.median(x) for x in ch]
    out.append(dict(n_tips=len(T), pub_median=float(r[1]), pub_lo=float(r[3]), pub_hi=float(r[4]), pub_post=float(r[5]),
                    ffbd_median=med, ffbd_lo=lo, ffbd_hi=hi, seed_diff_pct=100 * (max(meds) - min(meds)) / med,
                    ess_min=min(ess(x) for x in ch), node=c))
with open(out_f, 'w') as f:
    w = csv.DictWriter(f, fieldnames=list(out[0].keys()), delimiter='\t'); w.writeheader(); w.writerows(out)
n = len(out)
d = [100 * (o['ffbd_median'] - o['pub_median']) / o['pub_median'] for o in out]
inpub = sum(o['pub_lo'] <= o['ffbd_median'] <= o['pub_hi'] for o in out)
overlap = sum(o['ffbd_lo'] <= o['pub_hi'] and o['pub_lo'] <= o['ffbd_hi'] for o in out)
wid = [(o['ffbd_hi'] - o['ffbd_lo']) / (o['pub_hi'] - o['pub_lo']) for o in out if o['pub_hi'] > o['pub_lo']]
root = max(out, key=lambda o: o['n_tips'])
print('nodes compared %d' % n)
print('median difference %+.1f%% (mean abs %.1f%%, range %+.1f to %+.1f%%)' % (st.median(d), st.fmean(abs(x) for x in d), min(d), max(d)))
print('fFBD median inside published 95%% HPD: %d of %d; HPDs overlap: %d of %d' % (inpub, n, overlap, n))
print('HPD width fFBD / published, median %.2f' % st.median(wid))
print('root: published %.2f (%.2f-%.2f), fFBD %.2f (%.2f-%.2f)' % (root['pub_median'], root['pub_lo'], root['pub_hi'], root['ffbd_median'], root['ffbd_lo'], root['ffbd_hi']))
print('seeds: largest median difference %.2f%%; smallest ESS %.0f' % (max(o['seed_diff_pct'] for o in out), min(o['ess_min'] for o in out)))
