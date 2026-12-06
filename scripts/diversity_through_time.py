#!/usr/bin/env python3
"""Expected diversity through time from an fFBD run with rate shifts (for example --rate-diffusion), and whether
diversity is rising or declining at present.

  diversity_through_time.py RUN.log --shifts T1,T2,...    [--burnin 0.1]

--shifts: the shift times of the run, youngest first (fFBD prints them at the start of the run: "rate shifts at ...").
Interval k runs from shift k-1 to shift k (interval 1 from the present); the oldest interval ends at the root or origin
(cond_age in the log). In each interval the expected number of lineages, sampled or not, grows by
exp((speciation - extinction) x duration). For every posterior sample the curve is scaled to its highest value.
Prints, at each shift time and at the present, the median and 95% interval of diversity / highest diversity, and
P(decline) = the share of samples where diversity at present is below its highest value.
Standard library only.
"""
import sys, re, statistics as st

def read_log(path, burnin=0.1):
    L = [l.rstrip("\n").split("\t") for l in open(path) if l.strip()]
    h = {n: i for i, n in enumerate(L[0])}; R = L[1:]; R = R[int(len(R) * burnin):]
    return h, R

def curves(h, R, shifts):
    """per sample: list of diversity / highest diversity at [oldest end, shift K, ..., shift 1, present]"""
    K = len(shifts) + 1
    def col(base, k):
        for n in (f"{base}[{k}]", f"{base}_{k}", f"{base}{k}"):
            if n in h: return h[n]
        raise SystemExit(f"column {base}[{k}] not in the log")
    cl = [col("speciation_rate", k) for k in range(1, K + 1)]; cm = [col("extinction_rate", k) for k in range(1, K + 1)]
    out = []
    for r in R:
        T0 = float(r[h["cond_age"]]); edges = [0.0] + list(shifts) + [T0]
        logn = [0.0]
        for k in range(K, 0, -1):                       # oldest interval first
            dur = edges[k] - edges[k - 1]
            logn.append(logn[-1] + (float(r[cl[k - 1]]) - float(r[cm[k - 1]])) * dur)
        top = max(logn); out.append([pow(2.718281828459045, x - top) for x in logn])
    return out

def q(v, p):
    v = sorted(v); return v[min(len(v) - 1, int(p * len(v)))]

if __name__ == "__main__":
    a = sys.argv[1:]
    if not a or "--shifts" not in a: sys.exit(__doc__)
    shifts = [float(x) for x in a[a.index("--shifts") + 1].split(",")]
    burn = float(a[a.index("--burnin") + 1]) if "--burnin" in a else 0.1
    h, R = read_log(a[0], burn); C = curves(h, R, shifts)
    times = ["oldest end"] + ["%g" % t for t in reversed(shifts)] + ["0 (present)"]
    print("time_Ma\tdiversity_over_highest_median\tlower_95\tupper_95")
    for j, t in enumerate(times):
        v = [c[j] for c in C]; print(f"{t}\t{st.median(v):.3f}\t{q(v, 0.025):.3f}\t{q(v, 0.975):.3f}")
    pd = sum(c[-1] < 1 for c in C) / len(C)
    print(f"P(decline: diversity at present below its highest value) = {pd:.2f}")
