"""Exact check of moving fossils (morph_free): tiny tree ((A,B),(C,D)) with fixed ages, one fossil F (age 5) with characters,
FBD rates, morphological rate and gamma shape fixed. The posterior of F's place (edge, sampled ancestor or tip) is computed by
numerical integration (FBD density x Mk likelihood) and compared with the fFBD samples (t1.trees)."""
import math, re, sys, numpy as np
from scipy.stats import gamma as G
from scipy.special import gammainc
lam, mu, psi, rho = 0.1, 0.05, 0.05, 1.0
A = math.sqrt((lam - mu - psi) ** 2 + 4 * lam * psi); B = ((1 - 2 * (1 - rho)) * lam + mu + psi) / A
def lnD(t): e = math.exp(-A * t); return 2 * math.log(2) - A * t - 2 * math.log(1 + B + e * (1 - B))
def lnE(t): e = math.exp(-A * t); r = (1 + B - e * (1 - B)) / (1 + B + e * (1 - B)); return math.log((lam + mu + psi - A * r) / (2 * lam))
K, alpha, rate, tF = 2, 1.0, 0.06, float(sys.argv[3]) if len(sys.argv) > 3 else 5.0
seq = {"A": "0011010011", "B": "0011011011", "C": "1100101100", "D": "1100100100", "F": sys.argv[4] if len(sys.argv) > 4 else "1110100100"}
q = G.ppf(np.arange(1, 4) / 4, alpha, scale=1 / alpha); cut = np.concatenate([[0], q, [np.inf]]); rc = 4 * np.diff(gammainc(alpha + 1, cut * alpha))
def P(t): e = np.exp(-K / (K - 1) * t); return np.full((K, K), (1 - e) / K) + np.eye(K) * e
def lnmk(tree):   # tree: (name, age) tip or (children list, age); Mk + gamma, variable characters (no missing data)
    def part(n, col, c):
        ch, ag = n
        if isinstance(ch, str):
            v = np.zeros(K); v[int(col[ch])] = 1; return v
        out = np.ones(K)
        for k in ch: out *= P((ag - k[1]) * rate * rc[c]) @ part(k, col, c)
        return out
    L = len(seq["A"]); s = 0
    for j in range(L):
        col = {k: v[j] for k, v in seq.items()}; s += math.log(np.mean([part(tree, col, c).sum() / K for c in range(4)]))
    zero = {k: "0" for k in seq}; pc = np.mean([part(tree, zero, c).sum() / K for c in range(4)])
    return s - L * math.log(1 - K * pc)
tA, tB, tC, tD = ("A", 0.0), ("B", 0.0), ("C", 0.0), ("D", 0.0)
def tree_with(edge, a, sa):   # F attached on the edge above `edge` at age a (sa: F is the node itself, a = 5)
    f = ("F", tF)
    def wrap(x): return ([x, f], a)
    AB = ([tA, tB], 4.0); CD = ([tC, tD], 8.0)
    if edge == "AB": AB = wrap(AB)
    if edge == "C": CD = ([wrap(tC), tD], 8.0)
    if edge == "D": CD = ([tC, wrap(tD)], 8.0)
    if edge == "CD": CD = wrap(CD)
    R = ([AB, CD], 10.0)
    if edge == "root": R = wrap(R)
    return R
rng_ = {"AB": (4, 10), "C": (0, 8), "D": (0, 8), "CD": (8, 10), "root": (10, 12)}
w = {}
for e, (lo, hi) in rng_.items():
    lo2 = max(lo, tF)
    if hi > lo2:   # fossil a tip: node p at a in (lo2, hi): D(a) lambda, the fossil's E(5), factor 2 (one more lineage orientation)
        xs = np.linspace(lo2, hi, 801)
        ys = np.array([math.exp(lnD(x) + math.log(lam) + lnE(tF) + math.log(2) + lnmk(tree_with(e, x, False))) for x in xs])
        w[(e, "tip")] = np.trapezoid(ys, xs)
    if lo < tF < hi:   # sampled ancestor: node p at 5, no lambda
        w[(e, "SA")] = math.exp(lnD(tF) + lnmk(tree_with(e, tF, True)))
Z = sum(w.values()); exact = {k: v / Z for k, v in w.items()}
# fFBD samples
def place(nw):
    m = re.search(r"F:([0-9.eE+-]+)", nw); bl = float(m.group(1)); sa = bl < 1e-9
    # sister of F: strip F from the newick and find the clade that was paired with it
    s = nw.strip().rstrip(";")
    for e, pat in (("AB", r"\(\(A:[^,]+,B:[^)]+\)[^,]*,F:|\(F:[^,]+,\(A:[^,]+,B:[^)]+\)"), ):
        pass
    i = s.index("F:"); depth = 0
    # find the enclosing pair: the parenthesis group that directly contains F
    st = []; grp = {}
    for k, ch in enumerate(s):
        if ch == "(": st.append(k)
        elif ch == ")": o = st.pop(); grp[o] = k
    enc = max(o for o, c in grp.items() if o < i < c and s[o:c + 1].count("(") - s[o + 1:c].count("(") == 1 and all(not (o < o2 < i < c2 < c) for o2, c2 in grp.items()))
    inner = s[enc + 1:grp[enc]]; tips = set(re.findall(r"([A-Z])\:", inner)) - {"F"}
    e = {frozenset("AB"): "AB", frozenset("C"): "C", frozenset("D"): "D", frozenset("CD"): "CD", frozenset("ABCD"): "root"}[frozenset(tips)]
    return (e, "SA" if sa else "tip")
cnt = {}; n = 0
for ln in open(sys.argv[1]):
    if ln.startswith("Iteration"): continue
    it, nw = ln.split("\t")[0], ln.rstrip("\n").split("\t")[-1]
    if int(it) < int(sys.argv[2]): continue
    k = place(nw); cnt[k] = cnt.get(k, 0) + 1; n += 1
print("place\texact\tfFBD\tdiff_in_SE")
for k in sorted(exact, key=lambda k: -exact[k]):
    p = cnt.get(k, 0) / n; se = math.sqrt(exact[k] * (1 - exact[k]) / n)
    print(f"{k[0]} {k[1]}\t{exact[k]:.4f}\t{p:.4f}\t{(p - exact[k]) / se:+.1f}")
print(f"{n} samples (not independent: the SE assumes they are, so differences of a few SE are expected)")
