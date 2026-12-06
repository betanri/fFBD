#!/usr/bin/env python3
"""Fossil placement under the three rate models of the rate-diffusion recovery study (test 9b; diffusion_study.py).

For each fossil, its placement is the set of living species of the smallest clade that holds the fossil and at least one
living species. Placement is correct in a posterior tree when that set is the same as in the true tree (initial.nwk).
Scores per fit: mean posterior probability of the true placement over fossils, and the share of fossils whose most
probable placement is the true one.

  diffusion_placement.py OUTDIR      (OUTDIR as given to diffusion_study.py run)
Standard library only.
"""
import os, sys, statistics as st
from collections import Counter
sys.setrecursionlimit(100000)
FITS = ("const", "skyline", "diffusion")
NAMES = {"const": "constant rates", "skyline": "independent intervals", "diffusion": "diffusion"}

def placements(nwk):
    """fossil name -> frozenset of living species of the smallest clade holding it and a living species"""
    stack, par, kids, names, i, n = [0], {0: None}, {0: []}, {}, 0, 1
    while i < len(nwk):
        ch = nwk[i]
        if ch == "(":
            par[n] = stack[-1]; kids[n] = []; kids[stack[-1]].append(n); stack.append(n); n += 1; i += 1
        elif ch in ",":
            i += 1
        elif ch == ")":
            stack.pop(); i += 1
            while i < len(nwk) and nwk[i] not in ",();": i += 1     # skip label / length of the closed clade
        elif ch == ";":
            break
        else:
            j = i
            while j < len(nwk) and nwk[j] not in ",();": j += 1     # name and branch length
            name = nwk[i:j].split(":")[0]
            par[n] = stack[-1]; kids[n] = []; kids[stack[-1]].append(n); names[n] = name; n += 1; i = j
    living = {}
    def liv(v):
        s = frozenset([names[v]]) if (v in names and not names[v].startswith("FOSSIL")) else frozenset()
        for c in kids[v]: s |= liv(c)
        living[v] = s; return s
    liv(kids[0][0] if len(kids[0]) == 1 and 0 not in names else 0)
    out = {}
    for v, nm in names.items():
        if nm.startswith("FOSSIL"):
            u = par[v]
            while u is not None and not living.get(u): u = par[u]
            out[nm] = living.get(u, frozenset())
    return out

def main(outdir):
    res = {f: {"p": [], "map": []} for f in FITS}; per = []
    for scen in sorted(os.listdir(outdir)):
        sd = os.path.join(outdir, scen)
        if not os.path.isdir(sd): continue
        for rep in sorted(os.listdir(sd)):
            d = os.path.join(sd, rep)
            if not os.path.exists(d + "/initial.nwk"): continue
            truth = placements(open(d + "/initial.nwk").read().strip())
            row = [scen, rep, str(len(truth))]
            for f in FITS:
                if not os.path.exists(f"{d}/{f}.trees"): row.append(""); continue
                L = [l.rstrip("\n").split("\t") for l in open(f"{d}/{f}.trees")][1:]
                L = L[len(L) // 5:]                                   # drop the first 20% of the samples
                P = [placements(r[-1]) for r in L]
                ps = []
                for fos, t in truth.items():
                    c = Counter(p.get(fos) for p in P)
                    ps.append(c[t] / len(P)); res[f]["map"].append(c.most_common(1)[0][0] == t)
                res[f]["p"] += ps; row.append("%.3f" % st.mean(ps))
            per.append(row)
    print("scenario\trep\tfossils\t" + "\t".join(FITS))
    for r in per: print("\t".join(r))
    print("\nAll fossils pooled:")
    for f in FITS:
        print(f"  {NAMES[f]:22s} fossils {len(res[f]['p'])}  mean posterior probability of the true placement {st.mean(res[f]['p']):.3f}  "
              f"most probable placement true {st.mean(res[f]['map']):.3f}")
    a, b = res["const"]["p"], res["diffusion"]["p"]
    d = [y - x for x, y in zip(a, b)]
    print(f"  diffusion minus constant, per fossil: mean {st.mean(d):+.4f}; |difference| > 0.1 for {sum(abs(x) > 0.1 for x in d)} of {len(d)} fossils")

if __name__ == "__main__":
    if len(sys.argv) != 2: sys.exit(__doc__)
    main(sys.argv[1])
