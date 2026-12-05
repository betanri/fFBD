#!/usr/bin/env python3
"""Recovery study for rate diffusion through time (ffbd --rate-diffusion).

Trees are simulated forward (sim_study.py) with speciation and extinction rates that change through time in 10 intervals of 10 Myr
(root at 100 Ma, psi 0.01, half of the living species sampled). Trees of any size from 4 to 1,500 living species are kept: keeping only
mid-sized trees, as test 4b does, biases the rates of every fit (see VALIDATION.md, test 4b). Each tree is fitted three ways, on the same 9 fixed shift times:
  const      constant rates (no shifts)
  skyline    one lambda and one mu per interval, independent Exp(10) priors (--rate-shifts ... --shift-rates lambda,mu)
  diffusion  the same intervals with --rate-diffusion lambda,mu
Scores: error and 95% coverage of the interval rates and of the node ages, and the trend of each rate through time (the slope of
ln rate on age over the 10 intervals, computed for every posterior sample): its error, its 95% coverage, and how often its 95%
interval excludes zero (a trend is detected).

  diffusion_study.py run OUTDIR NREP [--gens G] [--jobs J] [--scenarios a,b]   simulate, fit, score -> OUTDIR/runs.tsv, summary.txt, rates.tsv
  diffusion_study.py rescore OUTDIR NREP      score finished runs again (no simulation, no fitting)
  diffusion_study.py summarize OUTDIR
Standard library only.
"""
import math, os, subprocess, sys, statistics as st
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
SHIFTS = [10.0 * k for k in range(1, 10)]
def lin(a, b): return [a + (b - a) * i / 9 for i in range(10)]   # interval 1 (youngest) .. 10 (oldest)
SCEN = {   # (lambda per interval, mu per interval), youngest first
    "constant":          ([0.10] * 10, [0.06] * 10),
    "speciation_falls":  (lin(0.06, 0.16), [0.06] * 10),
    "extinction_rises":  ([0.10] * 10, lin(0.09, 0.02)),
    "one_sharp_shift":   ([0.07] * 5 + [0.15] * 5, [0.06] * 10),
}
FITS = {"const": [], "skyline": ["--rate-shifts", ",".join("%g" % t for t in SHIFTS), "--shift-rates", "lambda,mu"]}
FITS["diffusion"] = FITS["skyline"] + ["--rate-diffusion", "lambda,mu"]
PSI = 0.01

def sh(cmd):
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode: raise RuntimeError(" ".join(cmd) + "\n" + r.stderr[-500:] + r.stdout[-500:])
    return r.stdout

def one(out, scen, rep, gens):
    d = f"{out}/{scen}/r{rep}"; os.makedirs(d, exist_ok=True)
    lam, mu = SCEN[scen]
    if not os.path.exists(d + "/in.txt"):
        code = ("import sys; sys.path.insert(0, %r); import sim_study as S; S.N_MIN, S.N_MAX, S.F_MIN = 4, 1500, 1; S.SHIFTS = %r; S.RATES = %r; S.simulate(%r, %d)"
                % (HERE, SHIFTS, [(l, m, PSI) for l, m in zip(lam, mu)], d, 1000 * (1 + list(SCEN).index(scen)) + rep))
        open(d + "/sim.out", "w").write(sh([sys.executable, "-c", code]))
        sh([sys.executable, HERE + "/ffbd_convert.py", "--set", d, "--out", d + "/in.txt", "--terms-file", "fast_terms_exact.Rev", "--root-prior", "soft", "90", "110", "2", "0.95"])
    for fit, extra in FITS.items():
        if os.path.exists(f"{d}/{fit}.done"): continue
        sh([ROOT + "/ffbd", "run", d + "/in.txt", "--prefix", f"{d}/{fit}", "--clock", "exp", "--seed", str(rep + 1), "--gens", str(gens), "--burnin", str(gens // 10),
            "--print", str(gens // 2000), "--tree-print", str(gens // 100)] + extra)
        open(f"{d}/{fit}.done", "w").close()
    return score(d, scen, rep)

def q(v, p): v = sorted(v); return v[min(len(v) - 1, int(p * len(v)))]

MID = [5.0 + 10.0 * i for i in range(10)]; MBAR = st.mean(MID); SXX = sum((x - MBAR) ** 2 for x in MID)
def slope(v):
    """least-squares slope of ln rate on age (per Myr, age grows into the past), turned so that a positive value is a rate that rises towards the present"""
    lv = [math.log(x) for x in v]; lb = st.mean(lv)
    return -sum((x - MBAR) * (y - lb) for x, y in zip(MID, lv)) / SXX

def score(d, scen, rep):
    truth = dict(l.split("\t") for l in open(d + "/truth.tsv").read().splitlines()[1:])
    lam, mu = SCEN[scen]; rows = []
    for fit in FITS:
        L = [l.rstrip("\n").split("\t") for l in open(f"{d}/{fit}.log")]; h = {n: i for i, n in enumerate(L[0])}; R = L[1 + len(L) // 10:]   # drop 10% more
        col = lambda n: [float(r[h[n]]) for r in R]
        res = {"scenario": scen, "rep": rep, "fit": fit}
        for nm, tv in (("speciation_rate", lam), ("extinction_rate", mu)):
            err = cov = wid = 0.0; meds = []
            for i in range(10):
                v = col(f"{nm}[{i + 1}]" if f"{nm}[{i + 1}]" in h else nm)
                md = st.median(v); lo, hi = q(v, 0.025), q(v, 0.975); meds.append(md)
                err += abs(math.log(md / tv[i])) / 10; cov += (lo <= tv[i] <= hi) / 10; wid += math.log(hi / lo) / 10
            res[nm + "_err"] = err; res[nm + "_cov"] = cov; res[nm + "_width"] = wid; res[nm + "_medians"] = ",".join("%.5g" % x for x in meds)
            if fit != "const":
                cols = [h[f"{nm}[{i + 1}]"] for i in range(10)]; sl = [slope([float(r[c]) for c in cols]) for r in R]; ts = slope(tv)
                lo, hi = q(sl, 0.025), q(sl, 0.975)
                res[nm + "_trend_true"] = ts; res[nm + "_trend"] = st.median(sl); res[nm + "_trend_lo"] = lo; res[nm + "_trend_hi"] = hi
            else:
                for k in ("_trend_true", "_trend", "_trend_lo", "_trend_hi"): res[nm + k] = ""
        ages = [(n, float(t)) for n, t in truth.items() if n.startswith("age_") and n in h and not n.startswith("age_FOSSIL")]
        e = c = w = 0.0
        for n, t in ages:
            v = col(n); md = st.median(v); lo, hi = q(v, 0.025), q(v, 0.975)
            e += abs(md - t) / 100.0; c += lo <= t <= hi; w += (hi - lo)
        res["nodes"] = len(ages); res["fossils"] = sum(1 for l in open(d + "/fbd_taxa.tsv") if l.startswith("FOSSIL")); res["age_err"] = e / len(ages); res["age_cov"] = c / len(ages); res["age_width"] = w / len(ages)
        for n in ("diffusion_speciation", "drift_speciation", "diffusion_extinction", "drift_extinction"):
            res[n] = "%.5g" % st.median(col(n)) if n in h else ""
        rows.append(res)
    return rows

def summarize(out):
    L = [l.rstrip("\n").split("\t") for l in open(out + "/runs.tsv")]; H = L[0]; rows = [dict(zip(H, r)) for r in L[1:]]
    txt = ["Rate diffusion through time: recovery study (scripts/diffusion_study.py)", "",
           "Rate error = mean over the 10 intervals of |ln(posterior median / true rate)|; coverage = share of intervals (or nodes) whose 95% interval",
           "holds the truth; width = mean ln(upper / lower) of the 95% interval. Age error = mean |median - true| / 100 Myr.", ""]
    txt.append("scenario\tfit\ttrees\tspeciation_err\tspeciation_cov\tspeciation_width\textinction_err\textinction_cov\textinction_width\tage_err\tage_cov\tage_width_Myr")
    rt = ["scenario\tfit\trate\t" + "\t".join(f"interval_{i + 1}" for i in range(10))]
    tr = ["", "Trend of each rate through time = slope of ln rate on time, per Myr (positive: the rate rises towards the present), from the 10 interval values",
          "of every posterior sample. error = mean |posterior median - true|; width = mean width of the 95% interval; covered = trees whose 95% interval",
          "holds the true trend; rise / fall = trees whose 95% interval lies wholly above / below zero.", "",
          "scenario\tfit\trate\ttrees\ttrue_trend\tmean_estimate\terror\twidth\tcovered\trise_detected\tfall_detected"]
    for scen in SCEN:
        lam, mu = SCEN[scen]
        got = [r for r in rows if r["scenario"] == scen]
        if not got: continue
        rt.append(f"{scen}\ttruth\tspeciation\t" + "\t".join("%.4g" % x for x in lam)); rt.append(f"{scen}\ttruth\textinction\t" + "\t".join("%.4g" % x for x in mu))
        for fit in FITS:
            g = [r for r in got if r["fit"] == fit]; m = lambda k: st.mean(float(r[k]) for r in g)
            txt.append(f"{scen}\t{fit}\t{len(g)}\t" + "\t".join("%.3f" % m(k) for k in ("speciation_rate_err", "speciation_rate_cov", "speciation_rate_width", "extinction_rate_err", "extinction_rate_cov", "extinction_rate_width")) + "\t%.4f\t%.3f\t%.2f" % (m("age_err"), m("age_cov"), m("age_width")))
            for nm, lab in (("speciation_rate", "speciation"), ("extinction_rate", "extinction")):
                M = [[float(x) for x in r[nm + "_medians"].split(",")] for r in g]
                rt.append(f"{scen}\t{fit}\t{lab}\t" + "\t".join("%.4g" % st.mean(c) for c in zip(*M)))
        for fit in ("skyline", "diffusion"):
            g = [r for r in got if r["fit"] == fit]
            for nm, lab in (("speciation_rate", "speciation"), ("extinction_rate", "extinction")):
                F = lambda k: [float(r[nm + k]) for r in g]
                tt, md, lo, hi = F("_trend_true"), F("_trend"), F("_trend_lo"), F("_trend_hi")
                tr.append(f"{scen}\t{fit}\t{lab}\t{len(g)}\t{tt[0] + 0.0:+.4f}\t{st.mean(md):+.4f}\t{st.mean(abs(a - b) for a, b in zip(md, tt)):.4f}\t{st.mean(b - a for a, b in zip(lo, hi)):.4f}"
                          f"\t{sum(a <= t <= b for a, b, t in zip(lo, hi, tt))}\t{sum(a > 0 for a in lo)}\t{sum(b < 0 for b in hi)}")
        g = [r for r in got if r["fit"] == "diffusion"]
        txt.append(f"{scen}\t(diffusion fit: median over trees of the posterior medians)\tsigma_speciation %.3f\tdrift_speciation %+.4f\tsigma_extinction %.3f\tdrift_extinction %+.4f" % tuple(st.median(float(r[k]) for r in g) for k in ("diffusion_speciation", "drift_speciation", "diffusion_extinction", "drift_extinction")))
        txt.append("")
    txt += tr
    open(out + "/summary.txt", "w").write("\n".join(txt) + "\n"); open(out + "/rates.tsv", "w").write("\n".join(rt) + "\n")
    print("\n".join(txt))

if __name__ == "__main__":
    if len(sys.argv) < 3: sys.exit(__doc__)
    out = sys.argv[2]
    if sys.argv[1] == "summarize": summarize(out); sys.exit(0)
    nrep = int(sys.argv[3]); a = sys.argv[4:]
    if sys.argv[1] == "rescore":
        res = [score(f"{out}/{s}/r{r}", s, r) for s in SCEN for r in range(1, nrep + 1) if all(os.path.exists(f"{out}/{s}/r{r}/{f}.done") for f in FITS)]
        keys = list(res[0][0].keys())
        with open(out + "/runs.tsv", "w") as f:
            f.write("\t".join(keys) + "\n")
            for rows in res:
                for r in rows: f.write("\t".join(str(r[k]) for k in keys) + "\n")
        summarize(out); sys.exit(0)
    opt = lambda k, dflt: a[a.index(k) + 1] if k in a else dflt
    gens = int(opt("--gens", "50000000")); jobs = int(opt("--jobs", "8")); scens = opt("--scenarios", ",".join(SCEN)).split(",")
    tasks = [(s, r) for s in scens for r in range(1, nrep + 1)]
    with ThreadPoolExecutor(jobs) as ex: res = list(ex.map(lambda t: one(out, t[0], t[1], gens), tasks))
    keys = list(res[0][0].keys())
    with open(out + "/runs.tsv", "w") as f:
        f.write("\t".join(keys) + "\n")
        for rows in res:
            for r in rows: f.write("\t".join(str(r[k]) for k in keys) + "\n")
    summarize(out)
