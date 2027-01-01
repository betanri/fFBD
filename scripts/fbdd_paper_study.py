#!/usr/bin/env python3
"""RISE_AND_FALL.md tests R2 and R3: fFBD's rate diffusion on the dated trees of Quintero et al. (2025), each tree held fixed,
against the paper's cross-lineage average rates through time.

  fbdd_paper_study.py convert ARCHIVE GROUP TREE OUT.txt     one of the paper's trees as an fFBD input
  fbdd_paper_study.py run ARCHIVE OUTDIR [--trees 10] [--jobs 4] [--groups a,b] [--gens 4000000]
  fbdd_paper_study.py summary OUTDIR                         tables and figures, written to OUTDIR

ARCHIVE is the folder empirical/fbd of the paper's unpacked archive (doi 10.5281/zenodo.15535408).
The paper's rates are in validation/rate_diffusion_paper_read_by_eye.tsv and its rise or decline of diversity in
validation/rate_diffusion_paper_diversity_read_by_eye.tsv (both read by eye from its figures).
Groups without living species cannot be run by fFBD and are skipped. Lungfishes were not run.
"""
import glob, os, re, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
sys.setrecursionlimit(100000)
HERE = os.path.dirname(os.path.abspath(__file__))
FFBD = os.path.join(os.path.dirname(HERE), "ffbd")
PAPER = os.path.join(os.path.dirname(HERE), "validation", "rate_diffusion_paper_read_by_eye.tsv")
PAPER_DIV = os.path.join(os.path.dirname(HERE), "validation", "rate_diffusion_paper_diversity_read_by_eye.tsv")
SKIP = {"dipnoi"}
# sampling fraction where the authors' script gives it per tip (their Table S1)
RHO = {"crocodylomorpha": 0.55, "folivora": 0.28, "hominini": 1.0, "spheniscidae": 0.95, "sphenodontidae": 1.0}
NO_MOVES = "node_slide,fossil_age,regraft_local,regraft_global,collapse_expand,root_slide,origin_slide,regraft_clade"
TH = 0.3   # change = ln(youngest / oldest): rise above +TH, fall below -TH, flat in between


class Nd:
    def __init__(s): s.ch = []; s.name = ""; s.bl = 0.0; s.par = None


def read_newick(nwk):
    pos = 0
    def parse():
        nonlocal pos
        nd = Nd()
        if nwk[pos] == "(":
            pos += 1
            while True:
                c = parse(); c.par = nd; nd.ch.append(c)
                if nwk[pos] == ",": pos += 1; continue
                assert nwk[pos] == ")"; pos += 1; break
        j = pos
        while j < len(nwk) and nwk[j] not in ",():;": j += 1
        nd.name = nwk[pos:j]; pos = j
        if pos < len(nwk) and nwk[pos] == ":":
            j = pos + 1
            while j < len(nwk) and nwk[j] not in ",();": j += 1
            nd.bl = float(nwk[pos + 1:j]); pos = j
        return nd
    return parse()


def convert(E, clade, idx, out):
    """Write tree idx (1-based) of a group as an fFBD input whose starting tree is that dated tree.
    Returns (living, fossils, root age, rho, 'root' or 'origin'), or None if the group has no living species."""
    script = open(f"{E}/run_241218/{clade}/ir.jl").read()
    m = re.search(r"\bne\s*=\s*(-?[0-9.eE-]+)", script); ne = float(m.group(1)) if m else 1e-8   # tips younger than ne are living
    forced = re.findall(r'fossilize!\(\w+,\s*"([^"]+)"\)', script)                              # tips the authors treat as fossils
    m = re.search(r'Dict\(""\s*=>\s*([0-9.eE/+-]+)\)', script)
    rho = eval(m.group(1)) if m else RHO[clade]
    fn = [f for f in os.listdir(f"{E}/clades/{clade}") if f.endswith(".trees")][0]
    trees = [t.strip() for t in open(f"{E}/clades/{clade}/{fn}").read().split(";") if t.strip()]
    if idx > len(trees): return None
    root = read_newick(trees[idx - 1])
    # a named node with one child is a sampled ancestor: make it a fossil tip on a zero-length branch
    def fix(nd):
        nonlocal root
        for c in list(nd.ch): fix(c)
        if len(nd.ch) == 1:
            if nd.name:
                t = Nd(); t.name = nd.name; t.bl = 0.0; t.par = nd; nd.ch.append(t); nd.name = ""
            else:
                c = nd.ch[0]; c.bl += nd.bl; c.par = nd.par
                if nd.par: nd.par.ch[nd.par.ch.index(nd)] = c
                else: root = c
        assert len(nd.ch) in (0, 1, 2), "polytomy"
    fix(root); root.bl = 0.0
    def setd(nd, d):
        nd.d = d
        for c in nd.ch: setd(c, d + c.bl)
    setd(root, 0.0)
    allnd = []
    def coll(nd):
        allnd.append(nd)
        for c in nd.ch: coll(c)
    coll(root)
    H = max(x.d for x in allnd)
    for x in allnd: x.age = H - x.d
    tips = [x for x in allnd if not x.ch]
    for x in tips: x.living = (x.age < ne) and x.name not in forced
    liv = [x for x in tips if x.living]; fos = [x for x in tips if not x.living]
    for x in liv: x.age = 0.0
    for x in fos:   # a fossil the authors place at the present: fFBD needs a fossil age above 0
        if x.age < 1e-4: x.age = 1e-4
    if not liv: return None
    n, mF = len(liv), len(fos); N = n + mF
    for i, x in enumerate(liv + fos): x.id = i
    inner = [x for x in allnd if x.ch]
    inner.sort(key=lambda x: x is not root)
    for i, x in enumerate(inner): x.id = N + i
    def nliv(nd):
        nd.nl = (1 if nd.living else 0) if not nd.ch else sum(nliv(c) for c in nd.ch)
        return nd.nl
    nliv(root)
    eps = 1e-9
    for x in inner:   # a parent must not be younger than its children
        x.age = max([x.age] + [c.age for c in x.ch])
    def bump(nd):
        for c in nd.ch: bump(c)
        if nd.ch:
            need = max(c.age + (0.0 if (not c.ch and not c.living and c.bl == 0.0) else eps) for c in nd.ch)
            if nd.age < need: nd.age = need
    bump(root)
    def tipset(nd):
        nd.ts = [nd.id] if not nd.ch else sorted(tipset(nd.ch[0]) + tipset(nd.ch[1]))
        return nd.ts
    tipset(root)
    # every clade of the paper's tree that holds a fossil becomes a constraint (fFBD needs each fossil inside one)
    cons = [x for x in inner if x is not root and any(t >= n for t in x.ts)]
    # a fossil that hangs directly from the root has no clade below the root: condition on the origin instead,
    # placed just above the root
    origin = any(not c.ch and not c.living for c in root.ch)
    cond_age = root.age * (1 + 1e-6) + 1e-6 if origin else root.age
    with open(out, "w") as o:
        w = 1e-6
        o.write(f"FFBD 1\ncond {'origin' if origin else 'root'}\nmode control\nn {n}\nm {mF}\nrho {rho}\nroot_prior uniform 0 {max(10.0, 20 * root.age):.6f}\n")
        o.write(f"origin_prior uniform 0 {max(10.0, 20 * root.age):.6f}\n" if origin else "origin_prior none\n")
        o.write(f"init_lambda 0.1\ninit_mu 0.05\ninit_psi 0.05\ninit_cond_age {cond_age!r}\ninit_clock 0.001\ntips {N}\n")
        for x in liv: o.write(f"{x.id} {x.name} E 0 0\n")
        for x in fos: o.write(f"{x.id} {x.name} F {max(0.0, x.age - w)!r} {x.age + w!r}\n")
        o.write(f"initial_tree {2 * N - 1}\n")
        for x in liv + fos:
            sa = 1 if (not x.living and x.par.age == x.age) else 0
            o.write(f"{x.id} {x.par.id} -1 -1 {x.age!r} {sa}\n")
        for x in inner:
            o.write(f"{x.id} {x.par.id if x.par else -1} {x.ch[0].id} {x.ch[1].id} {x.age!r} 0\n")
        o.write(f"constraints {len(cons)}\n")
        for k, x in enumerate(cons): o.write(f"c{k + 1} {len(x.ts)} " + " ".join(map(str, x.ts)) + "\n")
        ext = [x for x in inner if all(c.nl > 0 for c in x.ch)]
        o.write(f"extant_nodes {len(ext)}\n")
        for k, x in enumerate(ext): o.write(f"{x.id} n{k + 1}\n")
        o.write("branches 0\nterms 0\n")
    return n, mF, f"{root.age:.4f}", rho, "origin" if origin else "root"


def opt(args, name, default):
    return args[args.index(name) + 1] if name in args else default


def run(E, out, args):
    ntrees, jobs, gens = int(opt(args, "--trees", 10)), int(opt(args, "--jobs", 4)), int(opt(args, "--gens", 4000000))
    groups = opt(args, "--groups", None); groups = groups.split(",") if groups else sorted(os.listdir(f"{E}/clades"))
    os.makedirs(f"{out}/inputs", exist_ok=True); os.makedirs(f"{out}/runs", exist_ok=True)
    todo = []
    for i in range(1, ntrees + 1):
        for c in groups:
            if c in SKIP or not os.path.isdir(f"{E}/clades/{c}"): continue
            inp = f"{out}/inputs/{c}_{i}.txt"
            info = convert(E, c, i, inp)
            if info is None: continue
            open(inp + ".info", "w").write(" ".join(map(str, info)) + "\n")
            todo += [(c, i, pr, s, float(info[2])) for pr in ("default", "wide") for s in (1, 2)]
    def one(job):
        c, i, pr, s, H = job; pre = f"{out}/runs/{c}_t{i}_{pr}_s{s}"
        if os.path.exists(pre + ".done"): return
        cmd = [FFBD, "run", f"{out}/inputs/{c}_{i}.txt", "--prefix", pre, "--mode", "control", "--no-moves", NO_MOVES, "--seed", str(s),
               "--gens", str(gens), "--burnin", str(gens // 10), "--print", "2000", "--tree-print", str(gens),
               "--rate-shifts", "grid:9", "--shift-window", f"0,{0.9 * H}", "--shift-rates", "lambda,mu,psi", "--rate-diffusion", "lambda,mu"]
        if pr == "wide": cmd += ["--diffusion-prior", f"{(0.9 * H) ** 0.5},1"]   # drift ~ Normal(0, sd 1), as in the paper
        with open(pre + ".out", "w") as o:
            if subprocess.call(cmd, stdout=o, stderr=subprocess.STDOUT) == 0: open(pre + ".done", "w").close()
    with ThreadPoolExecutor(jobs) as ex: list(ex.map(one, todo))
    print(len(todo), "runs;", len(glob.glob(f"{out}/runs/*.done")), "finished")


def summary(out):
    import numpy as np
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    paper = {}
    for ln in open(PAPER):
        if ln[0] == "#" or ln.startswith("group"): continue
        p = ln.split(); paper[p[0]] = [float(x) for x in p[1:]]
    cls = lambda v: "rise" if v > TH else "fall" if v < -TH else "flat"
    rank = lambda x: np.argsort(np.argsort(x)).astype(float)
    spearman = lambda a, b: float(np.corrcoef(rank(np.array(a)), rank(np.array(b)))[0, 1])
    BASE = (("spec", "speciation_rate", 0), ("ext", "extinction_rate", 3))
    tables = {}; curves = {}
    for pr in ("default", "wide"):
        rows = []
        for c in sorted(paper):
            done = sorted(glob.glob(f"{out}/runs/{c}_t*_{pr}_s*.done"))
            if not done: continue
            S = {}; trees = set()   # only the rate columns: trees of one group can differ in their other columns
            for f in done:
                trees.add(re.search(r"_t(\d+)_", os.path.basename(f)).group(1))
                a = np.genfromtxt(f[:-5] + ".log", names=True, delimiter="\t"); names = a.dtype.names
                for _, base, _ in BASE:
                    for k in range(1, 11):
                        n = [n for n in names if re.fullmatch(rf"{base}_?{k}_?", n)][0]
                        S.setdefault((base, k), []).append(a[n])
            col = lambda base, k: np.concatenate(S[(base, k)])
            H = float(np.mean([float(open(f"{out}/inputs/{c}_{t}.txt.info").read().split()[2]) for t in trees]))
            r = {"group": c, "trees": len(trees), "runs": len(done)}
            for w, base, j in BASE:
                old, mid, new = col(base, 10), 0.5 * (col(base, 5) + col(base, 6)), col(base, 1)   # interval 1 is the youngest
                ch = np.log(new / old); q = np.percentile(ch, [50, 2.5, 97.5])
                po, pm, pn = paper[c][j:j + 3]; pch = float(np.log(pn / po))
                same = "yes" if cls(q[0]) == cls(pch) else ("opposite" if {cls(q[0]), cls(pch)} == {"rise", "fall"} else "no")
                r.update({f"{w}_ffbd_old": np.median(old), f"{w}_ffbd_mid": np.median(mid), f"{w}_ffbd_present": np.median(new),
                          f"{w}_paper_old": po, f"{w}_paper_mid": pm, f"{w}_paper_present": pn,
                          f"{w}_ffbd_change": q[0], f"{w}_ffbd_lo": q[1], f"{w}_ffbd_hi": q[2], f"{w}_paper_change": pch,
                          f"{w}_ffbd_dir": cls(q[0]), f"{w}_ffbd_credible": "yes" if (q[1] > 0 or q[2] < 0) else "no",
                          f"{w}_paper_dir": cls(pch), f"{w}_same_dir": same})
                if pr == "default":
                    X = np.column_stack([col(base, k) for k in range(1, 11)])
                    curves[(c, w)] = (H, np.percentile(X, [50, 2.5, 97.5], axis=0))
            rows.append(r)
        if not rows: continue
        tables[pr] = rows; keys = list(rows[0].keys())
        with open(f"{out}/rate_diffusion_vs_paper{'' if pr == 'default' else '_wide'}.tsv", "w") as o:
            o.write("\t".join(keys) + "\n")
            for r in rows: o.write("\t".join(f"{r[k]:.4g}" if isinstance(r[k], float) else str(r[k]) for k in keys) + "\n")
        print(f"== prior {pr}: {len(rows)} groups")
        for w, lab in (("spec", "speciation"), ("ext", "extinction")):
            f = lambda k: [float(r[f"{w}_{k}"]) for r in rows]
            same = sum(r[f"{w}_same_dir"] == "yes" for r in rows); opp = sum(r[f"{w}_same_dir"] == "opposite" for r in rows)
            cred = [r for r in rows if r[f"{w}_ffbd_credible"] == "yes"]
            csame = sum((r[f"{w}_ffbd_change"] > 0) == (r[f"{w}_paper_change"] > 0) for r in cred)
            inside = sum(r[f"{w}_ffbd_lo"] <= r[f"{w}_paper_change"] <= r[f"{w}_ffbd_hi"] for r in rows)
            ratio = np.median(np.array(f("ffbd_present")) / np.array(f("paper_present")))
            print(f"  {lab}: same direction {same}/{len(rows)}, opposite {opp}; rank correlation of the change {spearman(f('ffbd_change'), f('paper_change')):.2f}; "
                  f"credible change {len(cred)}, same sign as the paper {csame}; paper inside the 95% interval {inside}/{len(rows)}; "
                  f"present-day rate: rank correlation {spearman(f('ffbd_present'), f('paper_present')):.2f}, median fFBD/paper {ratio:.2f}")
    diversity(out, spearman)
    if "default" not in tables: return
    rows = tables["default"]; groups = [r["group"] for r in rows]
    SPEC, EXT, INK, MUTED = "#1f6fb2", "#c2571a", "#222222", "#777777"
    # figures drawn 7.1 in wide, with the text sizes of the other figures of the repository
    LAB, TICK, TITLE, NOTE = 8, 7.5, 8.5, 6.5
    plt.rcParams.update({"font.size": TICK, "axes.labelsize": LAB, "axes.titlesize": TITLE, "xtick.labelsize": TICK, "ytick.labelsize": TICK,
                         "legend.fontsize": TICK, "axes.linewidth": 0.6})
    # figure 1: change in each group, fFBD against the paper
    fig, axs = plt.subplots(1, 2, figsize=(7.1, 4.75))
    for ax, (w, lab, colr) in zip(axs, (("spec", "Speciation", SPEC), ("ext", "Extinction", EXT))):
        x = np.array([r[f"{w}_paper_change"] for r in rows]); y = np.array([r[f"{w}_ffbd_change"] for r in rows])
        lo = np.array([r[f"{w}_ffbd_lo"] for r in rows]); hi = np.array([r[f"{w}_ffbd_hi"] for r in rows])
        lim = (-4.4, 5.6)
        ax.axhline(0, color=MUTED, lw=0.5); ax.axvline(0, color=MUTED, lw=0.5)
        ax.plot(lim, lim, color=MUTED, lw=0.8, ls="--"); ax.text(5.5, 4.45, "equal", color=MUTED, fontsize=NOTE, ha="right", va="top")
        cred = np.array([r[f"{w}_ffbd_credible"] == "yes" for r in rows])
        ax.vlines(x, np.clip(lo, *lim), np.clip(hi, *lim), color=colr, lw=0.9, alpha=0.35)
        ax.plot(x[~cred], y[~cred], "o", ms=4.6, mfc="white", mec=colr, mew=1.1, label="fFBD: change not credible")
        ax.plot(x[cred], y[cred], "o", ms=4.6, color=colr, mec="white", mew=0.6, label="fFBD: credible change\n(95% interval away from 0)")
        # labels: groups with a credible change or far from the rest; each put where it covers no other label or point (or the least)
        boxes = [(xi - 0.2, yi - 0.2, xi + 0.2, yi + 0.2) for xi, yi in zip(x, y)] + [(4.3, 3.8, 5.6, 4.5)]
        cover = lambda b: sum(max(0, min(b[2], c[2]) - max(b[0], c[0])) * max(0, min(b[3], c[3]) - max(b[1], c[1])) for c in boxes)
        for r, xi, yi, cr in sorted(zip(rows, x, y, cred), key=lambda t: -abs(t[1] - t[2])):
            if not (cr or abs(xi - yi) > 1.5 or abs(xi) > 2.5): continue
            wd, ht = 0.2 * len(r["group"]), 0.46; best = None
            for dy in (0.14, 0.6, 1.1, 1.6, 2.2, 2.8):
                for dx, sy, ha, va in ((0.24, 1, "left", "bottom"), (-0.24, 1, "right", "bottom"), (0.24, -1, "left", "top"), (-0.24, -1, "right", "top")):
                    x0 = xi + dx if ha == "left" else xi + dx - wd; y0 = yi + sy * dy if va == "bottom" else yi + sy * dy - ht
                    b = (x0, y0, x0 + wd, y0 + ht); c = cover(b)
                    if lim[0] + 0.1 < b[0] and b[2] < lim[1] - 0.1 and lim[0] + 0.1 < b[1] and b[3] < lim[1] - 0.1 and (best is None or c < best[0] - 1e-9):
                        best = (c, b, dx, sy * dy, ha, va)
                if best and best[0] == 0: break
            _, b, dx, dy, ha, va = best
            boxes.append(b); ax.text(xi + dx, yi + dy, r["group"], ha=ha, va=va, fontsize=NOTE, color=INK)
            if abs(dy) > 0.2: ax.plot([xi, xi + dx * 0.7], [yi + 0.17 * np.sign(dy), yi + dy], color=MUTED, lw=0.4)
        ax.set_xlim(*lim); ax.set_ylim(*lim); ax.set_aspect("equal"); ax.set_xticks(range(-4, 5, 2)); ax.set_yticks(range(-4, 5, 2)); ax.tick_params(length=2.5)
        ax.set_title(f"{lab}: rank correlation {spearman(x, y):.2f}", loc="left", pad=6)
        ax.set_xlabel("Change in the paper\n(average of its lineages; read by eye)"); ax.set_ylabel("Change in fFBD (median, 95% interval)")
        ax.grid(alpha=0.15); ax.legend(loc="upper left", bbox_to_anchor=(-0.02, -0.27), borderaxespad=0, frameon=False, handletextpad=0.4)
        for s in ("top", "right"): ax.spines[s].set_visible(False)
    fig.suptitle("Change of the rate from the oldest to the youngest time, as ln(youngest / oldest):\nabove 0 the rate rose towards the present",
                 fontsize=TITLE, x=0.02, ha="left")
    fig.subplots_adjust(left=0.09, right=0.985, top=0.84, bottom=0.285, wspace=0.3)
    fig.savefig(f"{out}/rate_diffusion_vs_paper.png", dpi=300); plt.close(fig)
    # figure 2: rates through time in every group
    import matplotlib.ticker

    class Plain(matplotlib.ticker.LogFormatterSciNotation):   # the ticks a log axis labels, written as plain numbers
        def __call__(self, v, pos=None): return ("%g" % v) if super().__call__(v, pos) else ""
    nc = 3; nr = -(-len(groups) // nc)
    for w, j, colr, lab in (("spec", 0, SPEC, "Speciation rate"), ("ext", 3, EXT, "Extinction rate")):
        fig, axs = plt.subplots(nr, nc, figsize=(7.1, 1.28 * nr + 0.9)); axs = axs.ravel()
        for ax in axs[len(groups):]: ax.axis("off")
        for ax, c in zip(axs, groups):
            H, q = curves[(c, w)]; edges = np.append(np.arange(10) * 0.1 * H, H); xs = np.repeat(edges, 2)[1:-1]
            ax.fill_between(xs, np.repeat(q[1], 2), np.repeat(q[2], 2), color=colr, alpha=0.2, lw=0)
            ax.plot(xs, np.repeat(q[0], 2), color=colr, lw=1.4)
            ax.plot([H, H / 2, 0], paper[c][j:j + 3], "o-", color="black", ms=3.2, lw=0.8, mfc="white")
            ax.set_yscale("log"); ax.set_xlim(H, 0); ax.set_title(c, pad=3); ax.tick_params(length=2.5); ax.tick_params(which="minor", length=1.5); ax.grid(alpha=0.2)
            ax.yaxis.set_major_formatter(Plain()); ax.yaxis.set_minor_formatter(Plain(labelOnlyBase=False))
        fig.supxlabel("Time before present (Myr)", fontsize=LAB); fig.supylabel(lab + " (per Myr, log scale)", fontsize=LAB)
        fig.suptitle(f"{lab}: fFBD rate diffusion on the paper's trees (line, 95% band)\nand the paper's average over lineages, read by eye (circles)",
                     fontsize=TITLE, x=0.02, ha="left")
        fig.tight_layout(h_pad=0.7, w_pad=0.8); fig.savefig(f"{out}/rate_diffusion_vs_paper_{'speciation' if w == 'spec' else 'extinction'}.png", dpi=300); plt.close(fig)
def diversity(out, spearman):
    """Rise or decline of expected diversity (scripts/diversity_through_time.py) against the paper's classes."""
    import numpy as np
    sys.path.insert(0, HERE)
    from diversity_through_time import read_log, curves
    paper = {}
    for ln in open(PAPER_DIV):
        if ln[0] == "#" or ln.startswith("group"): continue
        g, c, r = ln.split(); paper[g] = (c, float(r))
    for pr in ("default", "wide"):
        rows = []
        for g in sorted(paper):
            R = []
            for f in sorted(glob.glob(f"{out}/runs/{g}_t*_{pr}_s*.done")):
                t = re.search(r"_t(\d+)_", os.path.basename(f)).group(1)
                H = float(open(f"{out}/inputs/{g}_{t}.txt.info").read().split()[2])
                h, L = read_log(f[:-5] + ".log", 0.0)          # fFBD's log already starts after the burn-in
                R += [c[-1] for c in curves(h, L, [0.1 * H * k for k in range(1, 10)])]
            if not R: continue
            R = np.array(R)
            rows.append((g, paper[g][0], paper[g][1], float(np.median(R)), float(np.mean(R < 1)), float(np.mean(R < 0.8))))
        if not rows: continue
        with open(f"{out}/diversity_vs_paper{'' if pr == 'default' else '_wide'}.tsv", "w") as o:
            o.write("group\tpaper_class\tpaper_present_over_peak\tffbd_present_over_peak_median\tffbd_prob_decline\tffbd_prob_drop_over_20pct\tffbd_class\n")
            for r in rows:
                o.write("\t".join([r[0], r[1], f"{r[2]:.2f}", f"{r[3]:.3f}", f"{r[4]:.2f}", f"{r[5]:.2f}", "decline" if r[4] > 0.5 else "rise"]) + "\n")
        agree = sum((r[4] > 0.5) == (r[1] == "decline") for r in rows)
        dec = [r for r in rows if r[1] == "decline"]; ris = [r for r in rows if r[1] == "rise"]
        print(f"== diversity, prior {pr}: class agrees in {agree}/{len(rows)}; paper decline -> decline {sum(r[4] > 0.5 for r in dec)}/{len(dec)}; "
              f"paper rise -> rise {sum(r[4] <= 0.5 for r in ris)}/{len(ris)}; rank correlation of present / peak "
              f"{spearman([r[2] for r in rows], [r[3] for r in rows]):.2f}")


if __name__ == "__main__":
    a = sys.argv[1:]
    if len(a) >= 5 and a[0] == "convert":
        info = convert(a[1], a[2], int(a[3]), a[4])
        if info is None: sys.exit(f"{a[2]}: no such tree, or no living species (fFBD cannot take it)")
        print(*info)
    elif len(a) >= 3 and a[0] == "run": run(a[1], a[2], a[3:])
    elif len(a) == 2 and a[0] == "summary": summary(a[1])
    else: sys.exit(__doc__)
