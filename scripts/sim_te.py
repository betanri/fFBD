#!/usr/bin/env python3
"""Simulate total-evidence data sets for test 10b: an FBD tree with fossils (sampled ancestors included), DNA for living species
under an exponential relaxed clock (one gene, codon positions with their own GTR+G4 and rate), and binary morphology (Mk+G4,
variable characters only) under a strict clock for all taxa (or, with --morph-sigma S > 0, an uncorrelated lognormal clock:
each branch's morphological rate is morph_rate x exp(S z - S^2/2), z ~ Normal(0, 1), mean morph_rate; fFBD --morph-clock ln). The model is the one of scripts/te_fbd.Rev, so fFBD and RevBayes
can be scored against the truth.

  sim_te.py OUTDIR SEED [--origin 40 --lam 0.12 --mu 0.04 --psi 0.04 --nliv 15 40 --nfos 8 30 --bp 1500 --nchar 80]
Writes OUTDIR/: taxa.tsv (taxon, min, max; fossils with point ages +-1e-4), dna.fasta, dna_parts.nex, morph.nex,
true_time.nwk (rooted, fossils included, sampled ancestors as zero-length tips), true_params.tsv, rb_constraints none.
"""
import argparse, random, math, subprocess, pathlib, sys

ap = argparse.ArgumentParser()
ap.add_argument("out"); ap.add_argument("seed", type=int)
ap.add_argument("--origin", type=float, default=40.0); ap.add_argument("--lam", type=float, default=0.16)
ap.add_argument("--mu", type=float, default=0.08); ap.add_argument("--psi", type=float, default=0.04)
ap.add_argument("--nliv", type=int, nargs=2, default=[15, 40]); ap.add_argument("--nfos", type=int, nargs=2, default=[8, 30])
ap.add_argument("--bp", type=int, default=1500); ap.add_argument("--nchar", type=int, default=80)
ap.add_argument("--dna-rate", type=float, default=0.01); ap.add_argument("--morph-rate", type=float, default=0.05)
ap.add_argument("--morph-sigma", type=float, default=0.0, help="sd of the log morphological rate of a branch (0: strict clock)")
ap.add_argument("--early", type=float, default=1.0, help="morphological rate is multiplied by this factor in the first part of the group's history (1: constant)")
ap.add_argument("--early-frac", type=float, default=0.3, help="length of that first part, as a share of the root age")
ap.add_argument("--early-trend", action="store_true", help="the factor falls steadily (exponentially in time) from --early at the root to 1 today, in place of one early period")
ap.add_argument("--iqtree", default="iqtree3")
a = ap.parse_args()
R = random.Random(a.seed)
O = pathlib.Path(a.out); O.mkdir(parents=True, exist_ok=True)
T = a.origin


class N:
    def __init__(self, t, kind, name=None):
        self.t, self.kind, self.name, self.ch, self.rate, self.mrate = t, kind, name, [], 1.0, 1.0   # t: time from origin (forward)


def lineage(t0, depth=0):
    """simulate one lineage from time t0; returns the node at which it ends (split, extinction, fossil, extant)"""
    if depth > 3000: raise RecursionError
    tot = a.lam + a.mu + a.psi
    t = t0 + R.expovariate(tot)
    if t >= T: return N(T, "extant")
    u = R.random() * tot
    if u < a.lam:
        n = N(t, "split"); n.ch = [lineage(t, depth + 1), lineage(t, depth + 1)]; return n
    if u < a.lam + a.mu: return N(t, "extinct")
    n = N(t, "fossilnode"); n.ch = [N(t, "fossil"), lineage(t, depth + 1)]; return n


def prune(n):
    """keep only sampled tips (extant, fossil); collapse unary nodes. Returns the node or None"""
    if not n.ch: return n if n.kind in ("extant", "fossil") else None
    k = [c for c in (prune(c) for c in n.ch) if c is not None]
    if not k: return None
    if len(k) == 1: return k[0]
    n.ch = k; return n


def tips(n): return [n] if not n.ch else [x for c in n.ch for x in tips(c)]


for attempt in range(100000):
    try: root0 = lineage(0.0)
    except RecursionError: continue
    root = prune(root0)
    if root is None or not root.ch: continue
    tp = tips(root); liv = [x for x in tp if x.kind == "extant"]; fos = [x for x in tp if x.kind == "fossil"]
    if not (a.nliv[0] <= len(liv) <= a.nliv[1] and a.nfos[0] <= len(fos) <= a.nfos[1]): continue
    if root.kind != "split" or any(not any(x.kind == "extant" for x in tips(c)) for c in root.ch): continue
    break
else: sys.exit("no tree")

# names: living L01.., fossils F01.. ordered by age
for i, x in enumerate(liv, 1): x.name = f"L{i:02d}"   # tree order (tips(root)): the same names for the same seed
for i, x in enumerate(sorted(fos, key=lambda x: x.t), 1): x.name = f"F{i:02d}"
age = lambda n: T - n.t
# exponential relaxed clock: one rate per branch of the full sampled tree (mean dna_rate)
def setrates(n):
    for c in n.ch: c.rate = R.expovariate(1.0 / a.dna_rate); setrates(c)
setrates(root)
# morphological clock: strict (mrate 1), or lognormal with mean 1 (--morph-sigma); drawn after the DNA rates so that the DNA of a
# seed is the same with and without it
def setmrates(n):
    for c in n.ch: c.mrate = math.exp(a.morph_sigma * R.gauss(0.0, 1.0) - 0.5 * a.morph_sigma ** 2) if a.morph_sigma > 0 else 1.0; setmrates(c)
setmrates(root)
def early(n):   # fast early change: average multiplier of each branch over its duration (drawn from no random numbers: same tree, DNA and clock for every factor)
    end = root.t + a.early_frac * (T - root.t)
    for c in n.ch:
        L = c.t - n.t
        if a.early_trend:   # mean of F^u over the branch, u = age / root age
            k = math.log(a.early); H = T - root.t; u1, u0 = (T - n.t) / H, (T - c.t) / H; c.mrate *= math.exp(k * u0) if L <= 0 else (math.exp(k * u1) - math.exp(k * u0)) / (k * (u1 - u0))
        else: f = 1.0 if L <= 0 else max(0.0, min(c.t, end) - n.t) / L; c.mrate *= 1 + (a.early - 1) * f
        early(c)
if a.early != 1: early(root)

def nwk(n, par_t, mode):
    """mode time: branch = time; dna: rate*time; morph: morph_rate*time"""
    L = n.t - par_t
    bl = L if mode == "time" else (n.rate * L if mode == "dna" else a.morph_rate * n.mrate * L)
    if not n.ch: return f"{n.name}:{bl:.10f}"
    return "(" + ",".join(nwk(c, n.t, mode) for c in n.ch) + f"):{bl:.10f}"

def nwk_root(n, mode): return "(" + ",".join(nwk(c, n.t, mode) for c in n.ch) + ");"

def living_only(n):
    """copy of the tree with living tips only, DNA branch lengths summed over collapsed nodes"""
    if not n.ch: return (n.name, 0.0) if n.kind == "extant" else None
    k = []
    for c in n.ch:
        r = living_only(c)
        if r is None: continue
        s, extra = r
        k.append((s, extra + c.rate * (c.t - n.t)))
    if not k: return None
    if len(k) == 1: return (k[0][0], k[0][1])   # unary: pass the length up (handled by caller adding this node's branch)
    return ("(" + ",".join(f"{s}:{l:.10f}" for s, l in k) + ")", 0.0)

open(O / "true_time.nwk", "w").write(nwk_root(root, "time") + "\n")
lo = living_only(root); open(O / "true_dna_living.nwk", "w").write(lo[0] + ";\n")
open(O / "true_morph.nwk", "w").write(nwk_root(root, "morph") + "\n")

# DNA: 3 codon positions, own GTR+G4 and relative rates (Dirichlet(1,1,1) * 3, sorted so 3rd is fastest)
pr = sorted([R.expovariate(1) for _ in range(3)]); s = sum(pr); pr = [3 * x / s for x in pr]
pr = [pr[1], pr[0], pr[2]]
nc = a.bp // 3; cols = []
params = [f"origin\t{T}", f"lambda\t{a.lam}", f"mu\t{a.mu}", f"psi\t{a.psi}", f"dna_rate\t{a.dna_rate}", f"morph_rate\t{a.morph_rate}", f"morph_sigma\t{a.morph_sigma}", f"early\t{a.early}", f"early_frac\t{a.early_frac}",
          f"n_living\t{len(liv)}", f"n_fossils\t{len(fos)}", f"root_age\t{age(root):.6f}",
          "n_sampled_ancestors\t"]   # filled in below, once the sampled ancestors are known
seqs = {}
for p in range(3):
    ex = [round(R.uniform(0.5, 3), 3) for _ in range(5)] + [1]
    fr = [R.uniform(0.15, 0.35) for _ in range(4)]; fs = sum(fr); fr = [x / fs for x in fr]
    alpha = round(R.uniform(0.3, 1.5), 3)
    m = f"GTR{{{','.join(map(str, ex[:5]))}}}+F{{{','.join(f'{x:.4f}' for x in fr)}}}+G4{{{alpha}}}"
    tre = O / f"dna_p{p+1}.nwk"
    # scale the tree by the partition rate
    import re
    tre.write_text(re.sub(r":([0-9.eE+-]+)", lambda mm: f":{float(mm.group(1)) * pr[p]:.10f}", lo[0] + ";") + "\n")
    subprocess.run([a.iqtree, "--alisim", str(O / f"dna_p{p+1}"), "-t", str(tre), "-m", m, "--length", str(nc),
                    "-seed", str(a.seed * 10 + p), "-af", "fasta", "-redo", "-quiet"], check=True, capture_output=True)
    cur = None; d = {}
    for ln in open(O / f"dna_p{p+1}.fa"):
        ln = ln.strip()
        if ln.startswith(">"): cur = ln[1:]; d[cur] = []
        elif cur: d[cur].append(ln)
    for k, v in d.items(): seqs.setdefault(k, [None] * 3)[p] = "".join(v)
    params += [f"part{p+1}_rate\t{pr[p]:.6f}", f"part{p+1}_model\t{m}"]
with open(O / "dna.fasta", "w") as f:
    for k in sorted(seqs):
        s1, s2, s3 = seqs[k]; f.write(f">{k}\n" + "".join(s1[i] + s2[i] + s3[i] for i in range(nc)) + "\n")
L3 = nc * 3
open(O / "dna_parts.nex", "w").write(f"#nexus\nbegin sets;\n  charset gene1_pos1 = 1-{L3}\\3;\n  charset gene1_pos2 = 2-{L3}\\3;\n"
                                     f"  charset gene1_pos3 = 3-{L3}\\3;\nend;\n")

# morphology: simulate 4x the characters, keep the first nchar variable ones
alpha_m = 1.0
subprocess.run([a.iqtree, "--alisim", str(O / "morph_sim"), "-t", str(O / "true_morph.nwk"), "-m", f"JC2+G4{{{alpha_m}}}",
                "--length", str(a.nchar * 6), "-seed", str(a.seed * 10 + 7), "-af", "fasta", "-redo", "-quiet"], check=True, capture_output=True)
cur = None; d = {}
for ln in open(O / "morph_sim.fa"):
    ln = ln.strip()
    if ln.startswith(">"): cur = ln[1:]; d[cur] = []
    elif cur: d[cur].append(ln)
d = {k: "".join(v) for k, v in d.items()}
names = sorted(d); Lm = len(d[names[0]])
keep = [j for j in range(Lm) if len({d[k][j] for k in names}) > 1][: a.nchar]
if len(keep) < a.nchar: sys.exit("too few variable characters")
with open(O / "morph.nex", "w") as f:
    f.write(f"#NEXUS\nbegin data;\n  dimensions ntax={len(names)} nchar={a.nchar};\n  format datatype=standard symbols=\"01\" missing=? gap=-;\n  matrix\n")
    for k in names: f.write(f"    {k} {''.join(d[k][j] for j in keep)}\n")
    f.write("  ;\nend;\n")
params += [f"morph_alpha\t{alpha_m}"]

# sampled ancestors: fossil tips whose parent is a fossil node with a surviving continuation (zero pendant length)
par = {}
def pp(n):
    for c in n.ch: par[id(c)] = n; pp(c)
pp(root)
sa = [x.name for x in fos if id(x) in par and par[id(x)].t == x.t]
params[12] = f"n_sampled_ancestors\t{len(sa)}"   # params[9] is root_age
params.append("sampled_ancestors\t" + ",".join(sorted(sa)))
with open(O / "taxa.tsv", "w") as f:
    f.write("taxon\tmin_age\tmax_age\n")
    for x in sorted(liv, key=lambda x: x.name): f.write(f"{x.name}\t0\t0\n")
    for x in sorted(fos, key=lambda x: x.name): f.write(f"{x.name}\t{age(x) - 1e-4:.6f}\t{age(x) + 1e-4:.6f}\n")
open(O / "true_params.tsv", "w").write("\n".join(params) + "\n")
for p in O.glob("dna_p[123]*"): p.unlink()
for p in O.glob("morph_sim*"): p.unlink()
print(f"{O}: {len(liv)} living, {len(fos)} fossils ({len(sa)} sampled ancestors), root {age(root):.2f} Ma")
