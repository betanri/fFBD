#!/usr/bin/env python3
"""Build an fFBD tip-dating input (TIP_DATING.md).

Default (--fossils free): you give the tree of the living species from genomic data and a morphological matrix (fossils and
some living species). Not a total-evidence matrix: the DNA and the morphology are separate inputs.

  ffbd_tipdate.py --taxa TAXA.tsv --morph MORPH --out INPUT.txt --work DIR
                  ( --living-tree GENOMIC.nwk --living-boot BOOT.nwk        the genomic phylogram and its bootstrap trees
                  | --living-tree GENOMIC.nwk --dna DNA [--dna-parts P.nex]  its topology, lengths from the alignment
                  | --dna DNA [--dna-parts P.nex] --outgroup T1,T2,... )     ML tree of the DNA alone (IQ-TREE)
                  [--constraints CLADES.tsv] [--rules RULES.tsv] [--living-se SE.tsv] [--morph-states K]
                  [--cond origin --origin-prior MIN MAX | --cond root --root-prior uniform MIN MAX | offsetlognormal MIN MU SIGMA | beta MIN MAX A B]
                  [--rho 1] [--reps 100] [--threads 4] [--iqtree iqtree3] [--seed 1]

The tree of the living species stays fixed. fFBD reads the characters (exact Mk likelihood) and moves each fossil with
characters during the run, within the clades of --constraints (name, comma-separated taxa; use them for fossils with much
missing data). Date several genomic trees to include the uncertainty of the living species' topology.

Option (--fossils placed), from a combined matrix: fossils fixed where the total-evidence ML tree puts them
(--tree, --topology-constraint, --release-below); with --morph-likelihood profile or normal it does not read the characters
during the run. Use it only when run time is the bottleneck.

CLADES.tsv: name, comma-separated taxa (living species and fossils). A clade of fossils only (no living species) keeps those
fossils together as one clade; it must lie inside the constraint clades of its fossils (fossils with characters only).
RULES.tsv: fossil, rule (stem or crown), comma-separated living species whose MRCA is node X: the fossil sits on the stem of X
only, or inside crown X (README, Crown and stem rules). X must be a node of the tree of the living species (two species or more).
SE.tsv (with --living-tree, instead of --living-boot): one row per edge of the tree of the living species: the comma-separated
taxa on one side of the edge, and the standard error of its length.
TAXA.tsv: taxon, min_age, max_age (living species: 0 0). DNA, MORPH: FASTA, PHYLIP or NEXUS (polymorphic morphological cells become ?).
PARTS.nex: NEXUS charsets on the DNA columns (gene x codon position), as for IQ-TREE -p. Without it the DNA is one partition.

Steps of --fossils placed (each writes its files to --work):
 1. Topology. --tree gives the rooted total-evidence topology. Otherwise IQ-TREE estimates it from the combined matrix (DNA partitions
    + morphology, -B 1000), rooted on --outgroup. Support values (UFBoot) are read from the tree's node labels.
 2. Fossils. A fossil with characters is "placed" (fixed where the tree puts it; it may still be a sampled ancestor). With
    --release-below S, a fossil whose place has support below S (the clade it forms with its sister, or its sister clade) is
    released: it is taken out of the data blocks and placed by a clade constraint, the smallest clade above it with support >= S.
    Fossils without characters are placed by the clades of --constraints (name, comma-separated taxa), or anywhere (origin mode).
 3. Branch lengths, one block per kind of data. Each block is the topology pruned to the taxa with that data (placed fossils and
    living species). IQ-TREE estimates the branch lengths on the fixed block topology (-te), from the block's data only; the
    standard error of each unrooted edge is the SD of its length over --reps bootstrap replicates (columns resampled within
    each partition), with a floor of 1/L (L columns; for morphology, the variable characters).
 4. The fFBD input: all taxa, a valid starting tree, the constraints, the DNA block (sections extant_nodes, branches, terms), and
    the tip-dating sections (placed, dna_tips, morph_branches, morph_terms).
"""
import argparse, concurrent.futures as cf, math, os, pathlib, random, re, statistics, subprocess, sys

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--taxa", required=True); ap.add_argument("--dna"); ap.add_argument("--morph", required=True)
ap.add_argument("--out", required=True); ap.add_argument("--work", required=True)
ap.add_argument("--dna-parts"); ap.add_argument("--dna-model", default="GTR+G4"); ap.add_argument("--morph-model", default="MK+ASC+G4")
ap.add_argument("--tree"); ap.add_argument("--outgroup"); ap.add_argument("--topology-constraint")
ap.add_argument("--release-below", type=float, default=0.0); ap.add_argument("--constraints"); ap.add_argument("--name-clades")
ap.add_argument("--cond", default="origin"); ap.add_argument("--origin-prior", nargs=2, type=float); ap.add_argument("--root-prior", nargs="+")
ap.add_argument("--rho", type=float, default=1.0); ap.add_argument("--reps", type=int, default=100); ap.add_argument("--threads", type=int, default=4)
ap.add_argument("--iqtree", default="iqtree3"); ap.add_argument("--seed", type=int, default=1); ap.add_argument("--same-length", action="store_true")
ap.add_argument("--no-left-se", action="store_true", help="no left_se sections (Normal terms only; for comparison)")
ap.add_argument("--morph-states", type=int, default=0, help="number of states of the Mk model (exact likelihood; default: highest state + 1)")
ap.add_argument("--morph-likelihood", choices=["exact", "profile", "normal"], default="exact",
                help="exact (default): fFBD reads the characters (Mk + gamma, variable characters, as RevBayes); "
                     "profile = exact log-likelihood of each edge on a grid of lengths, other edges fixed; normal = Normal term with bootstrap error. "
                     "profile and normal are approximations, faster on large matrices: use them only when run time is the bottleneck (TIP_DATING.md)")
ap.add_argument("--fossils", choices=["free", "placed"], default="free",
                help="free (default): fossils with characters move during the run, placed by their characters and the FBD "
                     "prior on the fixed tree of living species, within the clades of --constraints (morph_free); placed: fixed where the "
                     "total-evidence tree puts them (exact likelihood only with --morph-likelihood exact; profile and normal need placed)")
ap.add_argument("--living-tree", help="tree of the living species from genomic data (--fossils free). With --living-boot it is the phylogram itself "
                     "(lengths and their errors from the bootstrap trees; no alignment needed); with --dna only its topology is used and the "
                     "lengths come from the alignment. Unless it is rooted, give --outgroup")
ap.add_argument("--rules", help="crown and stem rules (fossil, stem|crown, comma-separated living species defining node X)")
ap.add_argument("--living-se", help="standard errors of the edge lengths of --living-tree (one side of the edge, comma-separated taxa; SE), instead of --living-boot")
ap.add_argument("--living-boot", help="bootstrap trees of --living-tree (one newick per line, same taxa): the error of each edge is the SD of its length")
ap.add_argument("--init-lambda", type=float, default=0.1); ap.add_argument("--init-mu", type=float, default=0.05); ap.add_argument("--init-psi", type=float, default=0.05)
a = ap.parse_args()
FREE = a.fossils == "free"
if FREE and a.morph_likelihood != "exact": sys.exit("--fossils free needs --morph-likelihood exact (use --fossils placed for profile or normal)")
if a.living_tree and not FREE: sys.exit("--living-tree needs --fossils free")
if a.living_tree and not (a.living_boot or a.living_se or a.dna): sys.exit("--living-tree needs --living-boot (the phylogram and its bootstrap trees), --living-se or --dna")
if a.living_tree and (a.living_boot or a.living_se) and a.dna: sys.exit("--living-tree with --living-boot or --living-se needs no --dna")
if a.living_boot and a.living_se: sys.exit("give --living-boot or --living-se, not both")
LIVING_PHY = bool(a.living_boot or a.living_se)
W = pathlib.Path(a.work); W.mkdir(parents=True, exist_ok=True)
MISSING = set("?-NnXx")


# ---------------- trees ----------------
class Node:
    __slots__ = ("ch", "name", "len", "par", "sup", "id")
    def __init__(self, name=None):
        self.ch, self.name, self.len, self.par, self.sup, self.id = [], name, 0.0, None, None, -1


def parse_nwk(s):
    s = re.sub(r"\[[^\]]*\]", "", s.strip()).rstrip(";")
    i = 0
    def node():
        nonlocal i
        n = Node()
        if s[i] == "(":
            i += 1
            while True:
                c = node(); c.par = n; n.ch.append(c)
                if s[i] == ",": i += 1; continue
                if s[i] == ")": i += 1; break
                raise ValueError(s[i:i + 30])
        m = re.match(r"[^,():;]+", s[i:])
        if m:
            lab = m.group(0).strip(); i += len(m.group(0))
            if n.ch:
                try: n.sup = float(lab.split("/")[-1])
                except ValueError: pass
            else: n.name = lab.strip("'\"")
        if i < len(s) and s[i] == ":":
            i += 1; m = re.match(r"[-0-9.eE+]+", s[i:]); n.len = float(m.group(0)); i += len(m.group(0))
        return n
    return node()


def tips(n):
    return [n.name] if not n.ch else [t for c in n.ch for t in tips(c)]


def nodes_post(n):
    out = []
    def rec(x):
        for c in x.ch: rec(c)
        out.append(x)
    rec(n); return out


def nwk(n, lens=False):
    if not n.ch: s = n.name
    else: s = "(" + ",".join(nwk(c, lens) for c in n.ch) + ")" + (f"{n.sup:g}" if lens and n.sup is not None and n.par is not None else "")
    return s + (f":{n.len:.10g}" if lens and n.par is not None else "")


def copy_prune(n, keep):
    """copy of the subtree of n restricted to the tips in keep (unary nodes removed); None if empty"""
    if not n.ch:
        if n.name in keep: c = Node(n.name); return c
        return None
    kids = [k for k in (copy_prune(c, keep) for c in n.ch) if k is not None]
    if not kids: return None
    if len(kids) == 1: return kids[0]
    x = Node(); x.sup = n.sup
    for k in kids: k.par = x; x.ch.append(k)
    return x


def root_on(t, out, only=None):
    """root an (unrooted) tree on the branch above the MRCA of the outgroup set. only: the taxa that define the sides of the root
    (the living species, when the tree also holds fossils, which may sit on either side)"""
    out = set(out)
    # make the root an internal node away from the outgroup first: pick a tip not in the outgroup and reroot there, then find the clade
    allt = set(tips(t))
    if not out <= allt: sys.exit("outgroup taxa not in the tree: " + ",".join(sorted(out - allt)))
    def reroot(t, target):          # new root on the branch above target; returns the new root
        # supports live on the child end of each edge; edges on the path to the old root change direction, so each
        # takes the support stored on its old child end
        r = Node(); old_par = target.par; old_len = target.len
        old_par.ch.remove(target); r.ch = [target]; target.par = r; target.len = old_len / 2
        child, cur, carry_len, carry_sup = r, old_par, old_len / 2, target.sup
        while cur is not None:
            nxt, nlen, nsup = cur.par, cur.len, cur.sup
            if nxt is not None: nxt.ch.remove(cur)
            cur.par = child; child.ch.append(cur); cur.len = carry_len; cur.sup = carry_sup
            carry_len, carry_sup, child, cur = nlen, nsup, cur, nxt
        for x in nodes_post(r):         # the old root may be left with one child
            if x is not r and len(x.ch) == 1:
                c = x.ch[0]; p = x.par; c.len += x.len; c.par = p; p.ch[p.ch.index(x)] = c
                if c.ch and c.sup is None: c.sup = x.sup
        return r
    only = allt if only is None else set(only) & allt
    tip0 = next(x for x in nodes_post(t) if not x.ch and x.name in only - out)
    t = reroot(t, tip0)                 # now the outgroup is a clade on one side
    for x in nodes_post(t):
        if set(tips(x)) & only == out:
            return reroot(t, x)
    for x in nodes_post(t):             # the outgroup may be the complement of a clade
        if set(tips(x)) & only == only - out:
            return reroot(t, x)
    sys.exit("outgroup is not a clade of the tree")


# ---------------- alignments ----------------
def read_aln(p):
    txt = open(p).read()
    d = {}
    if txt.lstrip().upper().startswith("#NEXUS"):
        m = re.search(r"matrix(.*?);", txt, re.I | re.S)
        for ln in m.group(1).splitlines():
            ln = ln.strip()
            if not ln or ln.startswith("["): continue
            parts = ln.split(None, 1)
            if len(parts) < 2: continue
            nm = parts[0].strip("'\""); d[nm] = d.get(nm, "") + parts[1].replace(" ", "").replace("\t", "")
    elif txt.lstrip().startswith(">"):
        for b in txt.split(">")[1:]:
            n, s = b.split("\n", 1); d[n.split()[0]] = re.sub(r"\s", "", s)
    else:
        lines = txt.splitlines()[1:]
        for ln in lines:
            if ln.strip(): n, s = ln.split(None, 1); d[n] = d.get(n, "") + re.sub(r"\s", "", s)
    # polymorphic or uncertain cells, (01) or {01}, become missing
    return {k: re.sub(r"[\(\{][^\)\}]*[\)\}]", "?", v) for k, v in d.items()}


def has_data(seq):
    return any(c not in MISSING for c in seq)


def read_charsets(p, L):
    """1-based columns of each charset in a NEXUS partition file; without one, all columns form one partition"""
    if not p: return [("all", list(range(L)))]
    out = []
    for m in re.finditer(r"charset\s+(\S+)\s*=\s*([^;]+);", open(p).read(), re.I):
        cols = []
        for item in m.group(2).split():
            item = item.split(":")[-1]
            mm = re.match(r"(\d+)(?:-(\d+))?(?:\\(\d+))?$", item)
            if not mm: sys.exit("cannot read charset item " + item)
            lo = int(mm.group(1)); hi = int(mm.group(2) or lo); st = int(mm.group(3) or 1)
            cols += [c - 1 for c in range(lo, hi + 1, st)]
        out.append((m.group(1), sorted(cols)))
    return out


def ranges(cols):
    """0-based column list -> NEXUS charset items (1-based, a-b\\k for runs with a constant step)"""
    out, i, c = [], 0, [x + 1 for x in cols]
    while i < len(c):
        j = i + 1; st = c[j] - c[i] if j < len(c) else 1
        while j + 1 < len(c) and c[j + 1] - c[j] == st: j += 1
        if j < len(c) and j > i: out.append(f"{c[i]}-{c[j]}" + (f"\\{st}" if st > 1 else "")); i = j + 1
        else: out.append(str(c[i])); i += 1
    return " ".join(out)


def write_phylip(p, seqs, names):
    L = len(seqs[names[0]])
    with open(p, "w") as f:
        f.write(f"{len(names)} {L}\n")
        for k in names: f.write(f"{k} {seqs[k]}\n")


def write_morph_nexus(p, seqs, names):
    L = len(seqs[names[0]]); sym = sorted({c for k in names for c in seqs[k] if c not in MISSING})
    with open(p, "w") as f:
        f.write(f"#NEXUS\nBEGIN DATA;\n DIMENSIONS NTAX={len(names)} NCHAR={L};\n FORMAT DATATYPE=STANDARD SYMBOLS=\"{' '.join(sym)}\" MISSING=? GAP=-;\nMATRIX\n")
        for k in names: f.write(f"{k} {seqs[k].replace('-', '?')}\n")
        f.write(";\nEND;\n")


def iq(args, log):
    r = subprocess.run([a.iqtree] + args, capture_output=True, text=True)
    if r.returncode != 0:
        open(log, "w").write(r.stdout + r.stderr); sys.exit(f"IQ-TREE failed, see {log}")


# ---------------- 0. inputs ----------------
taxa = {}
for i, ln in enumerate(open(a.taxa)):
    p = ln.rstrip("\n").split("\t")
    if i == 0 and not re.match(r"^[-0-9.eE+]+$", p[1]): continue
    taxa[p[0]] = (float(p[1]), float(p[2]))
living = sorted(t for t, (lo, hi) in taxa.items() if hi <= 0.0)
fossils = sorted(t for t, (lo, hi) in taxa.items() if hi > 0.0)
dna = read_aln(a.dna) if a.dna else {}
mor = read_aln(a.morph)
for d, nm in ((dna, "DNA"), (mor, "morphology")):
    extra = set(d) - set(taxa)
    if extra: sys.exit(f"{nm} taxa not in --taxa: {sorted(extra)[:5]}")
dna_t = {k for k, v in dna.items() if has_data(v)}
LT = None
if a.living_tree:   # the tree of the living species from genomic data
    LT = parse_nwk(open(a.living_tree).read())
    if set(tips(LT)) - set(taxa): sys.exit("--living-tree has taxa that are not in --taxa: " + ",".join(sorted(set(tips(LT)) - set(taxa))[:5]))
    if LIVING_PHY: dna_t = set(tips(LT))   # the phylogram stands for their DNA (living species, and fossils with ancient DNA)
    elif (dna_t & set(fossils)) - set(tips(LT)):
        sys.exit("fossils with DNA must be in --living-tree: " + ",".join(sorted((dna_t & set(fossils)) - set(tips(LT)))[:5]))
mor_t = {k for k, v in mor.items() if has_data(v)}
data_t = dna_t | mor_t
nodata_f = [f for f in fossils if f not in data_t]
missing_l = [t for t in living if t not in data_t]
if missing_l: sys.exit("living species without data: " + ",".join(missing_l))
print(f"taxa: {len(living)} living, {len(fossils)} fossils ({len([f for f in fossils if f in mor_t])} with characters, "
      f"{len([f for f in fossils if f in dna_t])} with DNA, {len(nodata_f)} without data)")
Ld = len(next(iter(dna.values()))) if dna else 0
parts = read_charsets(a.dna_parts, Ld) if dna else []

# ---------------- 1. topology ----------------
if FREE and not a.tree and LT is None:
    # the tree of the living species from their DNA alone (never from a combined DNA + morphology matrix): IQ-TREE, partitioned
    if not a.dna or not a.outgroup: sys.exit("--fossils free without --tree or --living-tree: give --dna and --outgroup (the living species' tree is estimated from the DNA alone)")
    lv_dna = sorted(dna_t)   # living species and fossils with (ancient) DNA
    write_phylip(W / "living_dna.phy", {k: dna[k] for k in lv_dna}, lv_dna)
    with open(W / "living_parts.nex", "w") as f:
        f.write("#nexus\nbegin sets;\n" + "".join(f"  charset {nm} = " + ranges(cols) + ";\n" for nm, cols in parts)
                + "  charpartition all = " + ", ".join(f"{a.dna_model}: {nm}" for nm, _ in parts) + ";\nend;\n")
    print("tree of the living species from the DNA alone (IQ-TREE, partitioned) ...", flush=True)
    iq(["-s", str(W / "living_dna.phy"), "-p", str(W / "living_parts.nex"), "-pre", str(W / "living_dna"), "-seed", str(a.seed), "-nt", str(a.threads),
        "-redo", "-quiet"], W / "living_dna.err")
    LT = parse_nwk(open(W / "living_dna.treefile").read())
    og = [t for t in a.outgroup.split(",") if t in set(tips(LT))]
    if not og: sys.exit("--outgroup: none of these living species has DNA")
    LT = root_on(LT, og); (W / "living_dna_rooted.nwk").write_text(nwk(LT, True) + ";\n")
    if set(living) - set(tips(LT)): sys.exit("--fossils free: living species without DNA are not in the genomic tree: " + ",".join(sorted(set(living) - set(tips(LT)))[:5]))
if a.tree:
    master = parse_nwk(open(a.tree).read())
    if len(master.ch) != 2: sys.exit("--tree must be rooted (two children at the root)")
    if FREE: print("--tree: the start tree; the tree of the living species is taken from it and stays fixed, so it must come from genomic data "
                   "(use --living-tree, or --dna alone, otherwise)", flush=True)
elif LT is not None:
    # start tree: the genomic tree (fixed during the run) plus each fossil with characters where a morphology-only ML tree puts it
    # (IQ-TREE on the taxa with characters, their living species constrained to the genomic tree); fossils then move during the run
    if not a.outgroup and len(LT.ch) != 2: sys.exit("--living-tree is unrooted: give --outgroup")
    if a.outgroup and len(LT.ch) != 2: LT = root_on(LT, [t for t in a.outgroup.split(",") if t in set(tips(LT))])
    elif a.outgroup and not any(set(tips(c)) == {t for t in a.outgroup.split(",")} & set(tips(LT)) for c in LT.ch):
        print("NOTE: --living-tree is already rooted (two children at the root) on another branch than --outgroup; its own root is used. "
              "Unroot it to root it on --outgroup", flush=True)
    mt_ = sorted(t for t in mor_t if t in taxa); Lm0 = len(next(iter(mor.values())))
    var = [j for j in range(Lm0) if len({mor[k][j] for k in mt_} - MISSING) > 1]
    mseq = {k: "".join(mor[k][j] for j in var) for k in mt_}
    write_morph_nexus(W / "start_morph.nex", mseq, mt_)
    lvm = [t for t in tips(LT) if t in set(mt_)]
    def un(n): return n.name if not n.ch else "(" + ",".join(un(c) for c in n.ch) + ")"
    bb = copy_prune(LT, set(lvm)); gopt = []
    if bb is not None and len(lvm) >= 4: (W / "start_backbone.nwk").write_text(un(bb) + ";\n"); gopt = ["-g", str(W / "start_backbone.nwk")]
    mm = a.morph_model.replace("+ASC", "")
    if {c for v in mseq.values() for c in v if c not in MISSING} <= set("01"): mm = mm.replace("MK", "JC2")
    print("start tree: fossils placed by their characters (IQ-TREE, morphology only, living species on the genomic tree) ...", flush=True)
    iq(["-s", str(W / "start_morph.nex"), "-st", "MORPH", "-m", mm, "-pre", str(W / "start"), "-seed", str(a.seed),
        "-nt", str(a.threads), "-redo", "-quiet", "-fast"] + gopt, W / "start.err")
    mtree = parse_nwk(open(W / "start.treefile").read())
    side = min((set(tips(c)) for c in LT.ch), key=len) & set(lvm)
    if side and side != set(lvm): mtree = root_on(mtree, sorted(side), lvm)
    master = copy_prune(LT, set(tips(LT)))
    for x in nodes_post(mtree):
        if x.ch or x.name in set(tips(LT)) or x.name not in fossils: continue
        u = x
        while u.par is not None and not (set(tips(u.par)) - set(tips(u))) & set(lvm): u = u.par
        S = ((set(tips(u.par)) - set(tips(u))) & set(lvm)) if u.par is not None else set(lvm)
        tgt = next(y for y in nodes_post(master) if S <= set(tips(y)))
        p = Node(); g = Node(x.name); g.par = p
        if tgt.par is None: p.ch = [tgt, g]; tgt.par = p; master = p
        else: q = tgt.par; q.ch[q.ch.index(tgt)] = p; p.par = q; p.ch = [tgt, g]; tgt.par = p
    (W / "start_rooted.nwk").write_text(nwk(master) + ";\n")
else:
    if not a.outgroup: sys.exit("give --tree or --outgroup")
    names = sorted(data_t)
    if dna:
        dseq = {k: (dna[k] if k in dna else "?" * Ld) for k in names}
        write_phylip(W / "combined_dna.phy", dseq, names)
    mseq = {k: (mor[k] if k in mor else "?" * len(next(iter(mor.values())))) for k in names}
    write_morph_nexus(W / "combined_morph.nex", mseq, names)
    with open(W / "combined_parts.nex", "w") as f:
        f.write("#nexus\nbegin sets;\n")
        cp = []
        for nm, cols in parts:
            f.write(f"  charset {nm} = {(W / 'combined_dna.phy').resolve()}: " + ranges(cols) + ";\n"); cp.append(f"{a.dna_model}: {nm}")
        f.write(f"  charset morph = {(W / 'combined_morph.nex').resolve()}: *;\n"); msym = {c for v in mseq.values() for c in v if c not in MISSING}   # IQ-TREE reads 0/1 characters as binary data (Mk = JC2 there)
        cp.append((a.morph_model.replace('+ASC', '').replace("MK", "JC2") if msym <= set("01") else a.morph_model.replace('+ASC', '')) + ": morph")
        f.write("  charpartition all = " + ", ".join(cp) + ";\nend;\n")
    args = ["-p", str(W / "combined_parts.nex"), "-B", "1000", "-o", a.outgroup.split(",")[0], "-pre", str(W / "combined"), "-seed", str(a.seed),
            "-nt", str(a.threads), "-redo", "-quiet"]
    if a.topology_constraint: args += ["-g", a.topology_constraint]
    print("estimating the total-evidence topology with IQ-TREE (combined matrix, UFBoot) ...", flush=True)
    iq(args, W / "combined.err")
    master = root_on(parse_nwk(open(W / "combined.treefile").read()), a.outgroup.split(","))
    (W / "combined_rooted.nwk").write_text(nwk(master, True) + ";\n")
mt = set(tips(master))
if mt != data_t:
    sys.exit(f"tree taxa differ from the taxa with data: only in tree {sorted(mt - data_t)[:5]}, only with data {sorted(data_t - mt)[:5]}")
for x in nodes_post(master):
    if x.ch and len(x.ch) != 2: sys.exit("the tree must be binary")

# ---------------- 2. placed and released fossils ----------------
def sup(x):
    return 100.0 if (not x.ch or x.par is None or x.sup is None) else (x.sup * 100 if x.sup <= 1.0 and a.release_below > 1 else x.sup)
released, home = [], {}
place_rows = ["fossil\tstatus\tsister\tsupport_clade\tsupport_sister\thome_constraint"]
tipnode = {x.name: x for x in nodes_post(master) if not x.ch}
freec = [f for f in fossils if f in mt and f in mor_t] if FREE else []   # free fossils with characters (they move during the run)
if FREE and any(f in dna_t for f in freec): sys.exit("--fossils free: fossils with DNA are not supported (use --fossils placed)")
for f in fossils:
    if f not in mt: continue
    x = tipnode[f]; p = x.par; s = [c for c in p.ch if c is not x][0]
    sp, ss = sup(p), sup(s)
    if FREE:
        place_rows.append(f"{f}\tfree\t{','.join(sorted(tips(s)))}\t{sp:g}\t{ss:g}\t"); continue
    st = "placed"
    if a.release_below > 0 and (sp < a.release_below or ss < a.release_below) and f not in dna_t:
        st = "released"; released.append(f)
        h = p
        while h.par is not None and sup(h) < a.release_below: h = h.par
        home[f] = h
    place_rows.append(f"{f}\t{st}\t{','.join(sorted(tips(s)))}\t{sp:g}\t{ss:g}\t" + (",".join(sorted(tips(home[f]))) if f in home else ""))
for f in nodata_f: place_rows.append(f"{f}\tno_data\t\t\t\t")
(W / "fossil_placement.tsv").write_text("\n".join(place_rows) + "\n")
placed_f = [f for f in fossils if f in mt and f not in released and f not in freec]
anchors_all = set(living) | set(placed_f)
print(f"fossils: {len(placed_f)} placed, {len(freec)} free (placed by their characters during the run), {len(released)} released (support < {a.release_below:g}), {len(nodata_f)} without data")
placed_tree = copy_prune(master, anchors_all)

# ---------------- 3. branch lengths per block ----------------
def unrooted_nwk(t):
    a_, b_ = t.ch
    if not b_.ch: a_, b_ = b_, a_
    def w(n): return (n.name if not n.ch else "(" + ",".join(w(c) for c in n.ch) + ")")
    return "(" + ",".join([w(a_)] + [w(c) for c in b_.ch]) + ");\n"


def edge_lengths(path, ref, allb):
    t = parse_nwk(open(path).read()); d = {}
    for x in nodes_post(t):
        if x.par is None: continue
        side = frozenset(tips(x)); k = side if ref not in side else allb - side
        d[k] = d.get(k, 0.0) + x.len
    return d


MORPH_VAR = []


def block(name, seqs, taxa_b, charsets, model, morph):
    """ML branch lengths and bootstrap errors of one block on the placed topology pruned to taxa_b"""
    bd = W / name; (bd / "boot").mkdir(parents=True, exist_ok=True)
    tb = copy_prune(placed_tree, set(taxa_b)); names = sorted(taxa_b)
    allb = frozenset(names); ref = names[0]
    un = unrooted_nwk(tb)
    if (bd / "unrooted.nwk").exists() and (bd / "unrooted.nwk").read_text() != un:   # another topology: old replicates are stale
        for q in (bd / "boot").iterdir(): q.unlink()
    (bd / "block.nwk").write_text(nwk(tb) + ";\n"); (bd / "unrooted.nwk").write_text(un)
    if morph:   # only characters variable among the block's taxa (ascertainment-bias correction)
        L0 = len(seqs[names[0]])
        var = [j for j in range(L0) if len({seqs[k][j] for k in names} - MISSING) > 1]
        sq = {k: "".join(seqs[k][j] for j in var) for k in names}; charsets = [("morph", list(range(len(var))))]; MORPH_VAR[:] = var
        if {c for v in sq.values() for c in v if c not in MISSING} <= set("01"): model = model.replace("MK", "JC2")   # binary characters: Mk = JC2 in IQ-TREE
        writer = write_morph_nexus; ext = "nex"; extra = ["-st", "MORPH", "-m", model]
    else:
        sq = {k: seqs[k] for k in names}; writer = write_phylip; ext = "phy"
        extra = (["-p", str(bd / "parts.nex")] if len(charsets) > 1 else []) + (["-m", model] if model else [])
        if len(charsets) > 1:
            with open(bd / "parts.nex", "w") as f:
                f.write("#nexus\nbegin sets;\n" + "".join(f"  charset {nm} = " + ranges(cols) + ";\n" for nm, cols in charsets) + "end;\n")
    L = len(sq[names[0]])
    writer(bd / f"aln.{ext}", sq, names)
    iq(["-s", str(bd / f"aln.{ext}"), "-te", str(bd / "unrooted.nwk"), "-pre", str(bd / "ml"), "-seed", str(a.seed), "-nt", "1", "-redo", "-quiet"] + extra, bd / "ml.err")
    if not morph and (bd / "ml.best_scheme.nex").exists() and "MERGE" in (model or ""):
        extra = ["-p", str(bd / "ml.best_scheme.nex")]     # bootstrap replicates use the merged scheme and models chosen on the data
    ml = edge_lengths(bd / "ml.treefile", ref, allb)
    rnd = random.Random(a.seed)
    jobs = []
    for r in range(1, a.reps + 1):
        idx = list(range(L))
        for _, cols in charsets:
            draw = [rnd.choice(cols) for _ in cols]
            for c, dcol in zip(cols, draw): idx[c] = dcol
        rs = {k: "".join(sq[k][j] for j in idx) for k in names}
        if morph:   # a replicate may make a character invariant; drop those (ascertainment-bias correction)
            keep = [j for j in range(L) if len({rs[k][j] for k in names} - MISSING) > 1]
            rs = {k: "".join(v[j] for j in keep) for k, v in rs.items()}
        writer(bd / "boot" / f"b{r:04d}.{ext}", rs, names)
        jobs.append(["-s", str(bd / "boot" / f"b{r:04d}.{ext}"), "-te", str(bd / "unrooted.nwk"), "-pre", str(bd / "boot" / f"b{r:04d}"),
                     "-seed", str(a.seed + r), "-nt", "1", "-redo", "-quiet"] + extra)
    todo = [j for j in jobs if not pathlib.Path(j[j.index("-pre") + 1] + ".treefile").exists()]
    with cf.ThreadPoolExecutor(a.threads) as ex:
        list(ex.map(lambda j: iq(j, j[j.index("-pre") + 1] + ".err"), todo))
    boots = [edge_lengths(j[j.index("-pre") + 1] + ".treefile", ref, allb) for j in jobs]
    if a.same_length:
        tot = sum(ml.values()); boots = [{k: v * tot / sum(b.values()) for k, v in b.items()} for b in boots if all(k in b for k in ml)]
    # a replicate can lose a taxon (IQ-TREE drops a sequence that is all gaps after resampling): it then lacks the edges around
    # that taxon, and each edge's error uses the replicates that have it
    full = [b for b in boots if all(k in b for k in ml)]
    if len(full) < len(boots): print(f"block {name}: {len(boots) - len(full)} of {len(boots)} replicates lost a taxon; their other edges are used", flush=True)
    tots = [sum(b[k] for k in ml) for b in full]; cv = statistics.stdev(tots) / statistics.mean(tots) if len(tots) > 1 else float("nan")
    floor = 1.0 / L
    se = {}
    for k in ml:
        v = [b[k] for b in boots if k in b]
        if len(v) < 10: sys.exit(f"block {name}: edge {sorted(k)[:3]} in only {len(v)} replicates")
        se[k] = max(statistics.stdev(v), floor)
    nfl = sum(1 for k in ml if se[k] == floor)
    # Error below the ML length of a fossil's own edge (left_se): a sampled ancestor makes that edge's time 0, where the Normal
    # approximation can be far too lenient (data that separate the fossil from its ancestor). The exact log-likelihood drop D at
    # length 0 (IQ-TREE, all other lengths at their ML values) gives the left error obs / sqrt(2 D), used when below the bootstrap error.
    left = {}; zjobs = []
    mt = parse_nwk(open(bd / "ml.treefile").read())
    for t in names:
        if t in living: continue
        k = frozenset([t]) if t != ref else allb - {t}
        if k not in ml or ml[k] <= 1e-5: continue
        for x in nodes_post(mt):
            if not x.ch and x.name == t: old = x.len; x.len = 1e-6; z = nwk(mt, True) + ";\n"; x.len = old
        (bd / f"zero_{t}.nwk").write_text(z); zjobs.append((t, k))
    base = ["-s", str(bd / f"aln.{ext}"), "-blfix", "-nt", "1", "-redo", "-quiet", "-seed", str(a.seed)] + extra
    def lnl(pre):
        m = re.search(r"Log-likelihood of the tree:\s*(-?[0-9.]+)", open(pre + ".iqtree").read()); return float(m.group(1))
    if zjobs:
        runs = [("ml_fixed", str(bd / "ml.treefile"))] + [(f"zero_{t}", str(bd / f"zero_{t}.nwk")) for t, _ in zjobs]
        with cf.ThreadPoolExecutor(a.threads) as ex:
            list(ex.map(lambda r: iq(base + ["-te", r[1], "-pre", str(bd / r[0])], bd / (r[0] + ".err")), runs))
        l0 = lnl(str(bd / "ml_fixed"))
        for t, k in zjobs:
            D = l0 - lnl(str(bd / f"zero_{t}"))
            if D > 0:
                sl = ml[k] / math.sqrt(2 * D)
                if sl < se[k]: left[k] = sl
        print(f"block {name}: left error (likelihood at length 0) below the bootstrap error on {len(left)} of {len(zjobs)} fossil edges", flush=True)
    # Morphology: exact log-likelihood of each edge on a grid of lengths, all other lengths at their ML values and the gamma shape
    # fixed at its ML value (IQ-TREE -blfix). Replaces the Normal term: a morphological edge with ML length 0 is often almost flat
    # in likelihood (few characters, rate variation), which a Normal with the 1/L floor makes far too sharp (TIP_DATING.md).
    prof = {}
    if morph and a.morph_likelihood == "profile":
        mm = re.search(r"Gamma shape alpha:\s*([0-9.eE+-]+)", open(bd / "ml.iqtree").read())
        pm = model + (f"{{{float(mm.group(1)):.6g}}}" if mm and "+G" in model and "{" not in model else "")
        pextra = ["-st", "MORPH", "-m", pm]
        absg = [0.0, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0]
        mt = parse_nwk(open(bd / "ml.treefile").read()); nodes = [x for x in nodes_post(mt) if x.par is not None]
        keyof = {}
        for x in nodes:
            sd = frozenset(tips(x)); keyof[id(x)] = sd if ref not in sd else allb - sd
        (bd / "prof").mkdir(exist_ok=True)
        runs = [("base", None, None)]; grid = {}
        for k in ml:
            g = sorted(set(absg) | {round(ml[k] * f, 6) for f in (0.25, 0.5, 0.75, 1, 1.25, 1.5, 2, 3, 4)} | {0.0})
            grid[k] = g
            for gi, v in enumerate(g): runs.append((f"e{len(grid) - 1}_{gi}", k, v))
        trees_txt = {}
        for r in runs:
            nm, k, v = r
            if k is not None:
                x = next(x for x in nodes if keyof[id(x)] == k); old = x.len; x.len = max(v, 1e-6); trees_txt[nm] = nwk(mt, True) + ";\n"; x.len = old
            else: trees_txt[nm] = nwk(mt, True) + ";\n"
        def run1(r):
            nm = r[0]; pre = str(bd / "prof" / nm)
            if (bd / "prof" / f"{nm}.nwk").exists() and (bd / "prof" / f"{nm}.nwk").read_text() == trees_txt[nm] and pathlib.Path(pre + ".iqtree").exists():
                pass
            else:
                (bd / "prof" / f"{nm}.nwk").write_text(trees_txt[nm])
                iq(["-s", str(bd / f"aln.{ext}"), "-te", pre + ".nwk", "-blfix", "-nt", "1", "-redo", "-quiet", "-seed", str(a.seed), "-pre", pre] + pextra, pre + ".err")
            return float(re.search(r"Log-likelihood of the tree:\s*(-?[0-9.]+)", open(pre + ".iqtree").read()).group(1))
        with cf.ThreadPoolExecutor(a.threads) as ex:
            lls = list(ex.map(run1, runs))
        l0 = lls[0]; i = 1
        for k in ml:
            g = grid[k]; prof[k] = [(v, lls[i + gi] - l0) for gi, v in enumerate(g)]; i += len(g)
        print(f"block {name}: exact log-likelihood profiles of {len(prof)} edges ({len(runs)} IQ-TREE evaluations, model {pm})", flush=True)
    print(f"block {name}: {len(names)} taxa, {L} columns, {len(ml)} edges, {a.reps} replicates; total length CV {100 * cv:.1f}%; floor 1/L on {nfl} edges", flush=True)
    return tb, ml, se, ref, allb, L, left, prof

def tree_block(taxa_b):
    """DNA block from a given phylogram and its bootstrap trees (--living-tree, --living-boot): edge lengths and their SD"""
    tb = copy_prune(placed_tree, set(taxa_b)); names = sorted(taxa_b); allb = frozenset(names); ref = names[0]
    (W / "dna").mkdir(exist_ok=True); (W / "dna" / "block.nwk").write_text(nwk(tb) + ";\n")
    ml = edge_lengths(a.living_tree, ref, allb)
    if a.living_se:   # standard errors given per edge
        given = {}
        for ln in open(a.living_se):
            if not ln.strip() or ln.startswith("#"): continue
            sd, sv = ln.rstrip("\n").split("\t")[:2]
            if not re.match(r"^[-0-9.eE+]+$", sv): continue
            s_ = frozenset(sd.split(",")) & allb; k_ = s_ if ref not in s_ else allb - s_
            given[k_] = float(sv)
        se = {}
        for k in ml:
            if k not in given: sys.exit(f"--living-se: no standard error for the edge of {sorted(k)[:3]} ({len(k)} taxa)")
            se[k] = max(given[k], 1e-6)
        print(f"block dna (from --living-tree): {len(names)} taxa, {len(ml)} edges, standard errors from --living-se", flush=True)
        return tb, ml, se, ref, allb, 0, {}, {}
    boots = []
    for ln in open(a.living_boot):
        if ln.strip(): (W / "dna" / "_b.nwk").write_text(ln); boots.append(edge_lengths(W / "dna" / "_b.nwk", ref, allb))
    se = {}
    for k in ml:
        v = [b[k] for b in boots if k in b]
        if len(v) < 10: sys.exit(f"--living-boot: edge {sorted(k)[:3]} in only {len(v)} bootstrap trees (the bootstrap trees must have the topology of --living-tree for most edges)")
        se[k] = max(statistics.stdev(v), 1e-6)
    print(f"block dna (from --living-tree): {len(names)} taxa, {len(ml)} edges, {len(boots)} bootstrap trees", flush=True)
    return tb, ml, se, ref, allb, 0, {}, {}

blocks = {}
dna_block_t = sorted(t for t in dna_t if t in anchors_all)
mor_block_t = sorted(t for t in mor_t if t in anchors_all)
if dna_block_t: blocks["dna"] = tree_block(dna_block_t) if LIVING_PHY else block("dna", dna, dna_block_t, parts, a.dna_model, False)
if FREE:   # no morphology block: fFBD reads the characters on the morphology tree it rebuilds after each move
    mnames = sorted(t for t in mor_t if t in mt); L0 = len(next(iter(mor.values())))
    MORPH_VAR[:] = [j for j in range(L0) if len({mor[k][j] for k in mnames} - MISSING) > 1]
else: blocks["morph"] = block("morph", mor, mor_block_t, None, a.morph_model, True)

# ---------------- 4. full tree, constraints, starting ages ----------------
# constraints: by anchor sets (living + placed tips); a free fossil belongs to every constraint containing its home clade
ucons = {}
if a.constraints:
    for ln in open(a.constraints):
        if not ln.strip() or ln.startswith("#"): continue
        nm, mem = ln.rstrip("\n").split("\t")[:2]; ucons[nm] = set(mem.split(","))
cons = {}      # name -> anchor set
fcons = {}     # clades of fossils only: name -> fossils
free_home = {}  # free fossil -> anchor set of its home constraint (None: anywhere)
for f in released:
    anc = frozenset(t for t in tips(home[f]) if t in anchors_all); nm = f"home_{len(anc)}_{sorted(anc)[0]}"
    cons.setdefault(anc, nm); free_home[f] = anc
for nm, mem in ucons.items():
    anc = frozenset(t for t in mem if t in anchors_all)
    if not anc:   # a clade of fossils only (no living species): its fossils always form a clade
        bad = [f for f in mem if f not in freec and f not in nodata_f]
        if bad: sys.exit(f"constraint {nm}: a clade of fossils only may hold only fossils that move (not {','.join(sorted(bad)[:3])})")
        fcons[nm] = frozenset(mem); continue
    for f in mem:
        if (f in nodata_f or f in freec) and (free_home.get(f) is None or len(anc) < len(free_home[f])): free_home[f] = anc
    if anc: cons.setdefault(anc, nm)
for f in nodata_f + freec: free_home.setdefault(f, None)
# crown and stem rules: fossil -> (rule, anchor set of node X)
rules = {}
if a.rules:
    for ln in open(a.rules):
        if not ln.strip() or ln.startswith("#"): continue
        f, r, mem = ln.rstrip("\n").split("\t")[:3]
        if f == "fossil" and r == "rule": continue
        if r not in ("stem", "crown"): sys.exit(f"--rules: rule of {f} must be stem or crown, not {r}")
        if f not in freec and f not in nodata_f: sys.exit(f"--rules: {f} is not a fossil that moves")
        xs = frozenset(mem.split(",")) & set(living)
        if len(xs) < 2: sys.exit(f"--rules: node X of {f} needs two living species or more (for one species the clade constraint alone is the stem)")
        if f in rules: sys.exit(f"--rules: {f} has two rules")
        rules[f] = (r, xs)
fcl_of = {}    # fossil -> the largest clade of fossils only that holds it
for nm, mem in sorted(fcons.items(), key=lambda q: -len(q[1])):
    for f in mem: fcl_of.setdefault(f, nm)
for nm, mem in fcons.items():   # the fossils of a fossil clade share their home constraint
    hs = {free_home.get(f) for f in mem}
    if len(hs) > 1: sys.exit(f"constraint {nm}: its fossils have different home constraints")
# every constraint must be a clade of the placed tree
ptips = {frozenset(tips(x)) for x in nodes_post(placed_tree)}
for anc, nm in cons.items():
    if anc not in ptips: sys.exit(f"constraint {nm} is not a clade of the total-evidence tree (living and placed taxa)")
if a.cond == "root" and any(h is None for h in free_home.values()): sys.exit("root conditioning: every fossil without a place needs a constraint")

# full tree: the placed tree plus each free fossil on the stem of its home clade (in order of home size, smallest first)
full = copy_prune(placed_tree, anchors_all)
if FREE:   # fossils with characters start where the start tree puts them, unless that breaks a constraint (then on the stem of their home clade)
    full = copy_prune(master, anchors_all | set(freec)); moved = set()
    while True:
        viol = set(); ft = set(tips(full))
        for anc, nm in cons.items():
            memb = set(anc) | {g for g in freec if free_home.get(g) is not None and free_home[g] <= anc}
            xa = next(x for x in nodes_post(full) if anc <= set(tips(x))); tx = set(tips(xa))
            viol |= {g for g in tx - memb if g in freec} | {g for g in (memb & ft) - tx if g in freec}
        for g, (r, xs) in rules.items():   # stem: never inside crown X; crown: inside crown X
            if g not in ft: continue
            xx = next(x for x in nodes_post(full) if xs <= set(tips(x))); inside = g in set(tips(xx))
            if (r == "stem" and inside) or (r == "crown" and not inside): viol.add(g)
        for nm, mem in fcons.items():      # a fossil clade must be a clade
            mm = mem & ft
            if mm:
                xx = next(x for x in nodes_post(full) if mm <= set(tips(x)))
                if mm != mem or set(tips(xx)) != mm: viol |= mm
        for g in list(viol):               # a fossil clade moves as a whole
            if g in fcl_of: viol |= fcons[fcl_of[g]] & ft
        if not viol: break
        moved |= viol; full = copy_prune(full, ft - viol)
    if moved: print(f"start tree: {len(moved)} fossils moved to the stem of their constraint clade (their start place broke a constraint)", flush=True)
def fossil_unit(nm):
    """subtree of a clade of fossils only: its largest sub-clades of fossils only and its single fossils, as a ladder"""
    mem = fcons[nm]; subs = [q for q, m2 in fcons.items() if m2 < mem]
    top = [q for q in subs if not any(fcons[q] < fcons[r] for r in subs)]
    parts_ = [fossil_unit(q) for q in sorted(top)] + [Node(f) for f in sorted(mem - set().union(*[fcons[q] for q in top]) if top else mem)]
    u = parts_[0]
    for v in parts_[1:]:
        p = Node(); p.ch = [u, v]; u.par = p; v.par = p; u = p
    return u
todo, seen_u = [], set()
for f in sorted(g for g in free_home if g not in set(tips(full))):
    if f in fcl_of:
        if fcl_of[f] not in seen_u: seen_u.add(fcl_of[f]); todo.append((fcl_of[f], sorted(fcons[fcl_of[f]])))
    else: todo.append((None, [f]))
for nm, mem in sorted(todo, key=lambda q: (len(free_home[q[1][0]]) if free_home[q[1][0]] else 10 ** 9, q[1][0])):
    h = free_home[mem[0]]; rl = [rules[f] for f in mem if f in rules]
    if any(r == "crown" for r, _ in rl):   # inside crown X: on the stem of the larger daughter group of X
        xs = next(xs for r, xs in rl if r == "crown"); xx = next(x for x in nodes_post(full) if xs <= set(tips(x)))
        tgt = max(xx.ch, key=lambda c: len(set(tips(c)) & set(living)))
    elif h is None: tgt = full
    else:
        # the smallest node containing the home anchors (it may already hold free fossils of the same home)
        tgt = next(x for x in nodes_post(full) if h <= set(tips(x)))
    p = Node(); g = fossil_unit(nm) if nm else Node(mem[0]); g.par = p
    if tgt is full: p.ch = [tgt, g]; tgt.par = p; full = p
    else:
        q = tgt.par; q.ch[q.ch.index(tgt)] = p; p.par = q; p.ch = [tgt, g]; tgt.par = p
alltips = set(tips(full))
assert alltips == set(taxa), (alltips ^ set(taxa))
# indices: living 0..n-1, fossils n..N-1, internal N..2N-2
order = living + fossils; tid = {t: i for i, t in enumerate(order)}
n, N = len(living), len(order)
post = nodes_post(full); k = N
for x in post:
    if x.ch: x.id = k; k += 1
    else: x.id = tid[x.name]
assert k == 2 * N - 1
mid = {t: 0.5 * (lo + hi) for t, (lo, hi) in taxa.items()}
age = {}
oldest = max(taxa[f][1] for f in fossils) if fossils else 1.0
if a.cond == "origin": R0 = max(oldest * 1.05 + 0.5, a.origin_prior[0] * 0.95 if a.origin_prior else 0)
else:
    rp = a.root_prior
    R0 = max(oldest * 1.05 + 0.5, 0.5 * (float(rp[1]) + float(rp[2])) if rp and rp[0] == "uniform" else float(rp[2]) if rp and rp[0] == "offsetexp" else float(rp[1]) + math.exp(float(rp[2])) if rp and rp[0] == "offsetlognormal" else float(rp[1]) + (float(rp[2]) - float(rp[1])) * float(rp[3]) / (float(rp[3]) + float(rp[4])) if rp and rp[0] == "beta" else oldest * 1.2)
if a.cond == "origin" and a.origin_prior: R0 = min(R0, 0.98 * a.origin_prior[1])
depth = {}
for x in post: depth[x] = 0 if not x.ch else 1 + max(depth[c] for c in x.ch)
for x in post:
    if not x.ch: age[x] = mid[x.name]
    else: age[x] = max(max(age[c] for c in x.ch) + 0.01, R0 * depth[x] / depth[full])
if a.cond == "origin":
    cond_age = max(age[full] + 1.0, (a.origin_prior[0] + a.origin_prior[1]) / 2 if a.origin_prior else age[full] * 1.1)
    if a.origin_prior and not (a.origin_prior[0] <= cond_age <= a.origin_prior[1]): sys.exit(f"starting root age {age[full]:.2f} does not fit the origin prior")
else: cond_age = age[full]
byid = {x.id: x for x in post}


def mrca_full(ts):
    ts = set(ts)
    return next(x for x in post if ts <= set(tips(x)))


def data_branches(tb):
    """rooted branches of a block as (full-tree parent node id, child node id or -1 for a living tip), and their edge keys"""
    br = []; allb = frozenset(tips(tb)); ref = sorted(allb)[0]
    for x in nodes_post(tb):
        if x.par is None: continue
        pid = mrca_full(tips(x.par)).id
        cid = -1 if (not x.ch and x.name in living) else (tid[x.name] if not x.ch else mrca_full(tips(x)).id)
        side = frozenset(tips(x)); key = side if ref not in side else allb - side
        br.append((pid, cid, key))
    return br


def leaf_names(tb):
    """taxon at the lower end of each branch of a block (same order as data_branches), None for internal branches"""
    return [(x.name if not x.ch else None) for x in nodes_post(tb) if x.par is not None]


def raw_morph_cells(p):
    """morphological matrix as cells: one state, '?' (missing or gap), or the states of an ambiguous cell such as (01) or {01}"""
    txt = open(p).read(); d = {}
    m = re.search(r"matrix(.*?);", txt, re.I | re.S); body = m.group(1) if m and txt.lstrip().upper().startswith("#NEXUS") else None
    lines = body.splitlines() if body is not None else []
    if body is None:
        raise SystemExit("--morph-likelihood exact needs the morphological matrix in NEXUS format")
    for ln in lines:
        ln = ln.strip()
        if not ln or ln.startswith("["): continue
        parts = ln.split(None, 1)
        if len(parts) < 2: continue
        nm = parts[0].strip("'\""); d[nm] = d.get(nm, "") + re.sub(r"\s", "", parts[1])
    out = {}
    for nm, v in d.items():
        c = []; i = 0
        while i < len(v):
            if v[i] in "({": j = i + 1; k = v.index(")" if v[i] == "(" else "}", j); c.append(v[j:k].replace(",", "").replace(" ", "") or "?"); i = k + 1
            else: c.append("?" if v[i] in MISSING else v[i]); i += 1
        out[nm] = c
    return out


def terms(br, ml, se, left):
    keys = sorted(ml, key=lambda q: (len(q), sorted(q)))
    out = []
    for kk in keys:
        ids = [i for i, b in enumerate(br) if b[2] == kk]
        assert ids, kk
        out.append((ml[kk], se[kk], ids, left.get(kk)))
    assert sum(len(t[2]) for t in out) == len(br)
    return out


def btime(pid, cid):
    return age[byid[pid]] - (0.0 if cid < 0 else age[byid[cid]])

L_lines = []
# DNA block: the extant_nodes / branches / terms sections (the same data as in clade dating)
names_cl = {}
if a.name_clades:
    for ln in open(a.name_clades):
        if ln.strip() and not ln.startswith("#"): nm, mem = ln.rstrip("\n").split("\t")[:2]; names_cl[frozenset(mem.split(","))] = nm
init_clock = 0.01
if "dna" in blocks:
    tb, ml, se, ref, allb, Ldna, lft, _ = blocks["dna"]
    dbr = data_branches(tb); dterms = terms(dbr, ml, se, lft)
    ext_nodes = sorted({b[0] for b in dbr})
    def nm_of(v):
        ts = frozenset(t for t in tips(byid[v]) if t in allb)
        return names_cl.get(ts, "mrca_" + "_".join(sorted(ts)[:1] + sorted(ts)[-1:]) + f"_{len(ts)}")
    tt = sum(btime(p, c) for p, c, _ in dbr); init_clock = sum(q[0] for q in dterms) / tt
else:
    dbr, dterms, ext_nodes = [], [], []
if FREE:
    mbr, mterms, mkeys, profm, Lm = [], [], [], {}, len(MORPH_VAR)
    init_mrate = 1.0 / age[full]   # about one change per character from the root to the present; tuned during the burn-in
else:
    tbm, mlm, sem, refm, allbm, Lm, lftm, profm = blocks["morph"]
    mbr = data_branches(tbm); mterms = terms(mbr, mlm, sem, lftm)
    mkeys = sorted(mlm, key=lambda q: (len(q), sorted(q)))   # same order as terms()
    init_mrate = sum(q[0] for q in mterms) / sum(btime(p, c) for p, c, _ in mbr)

with open(a.out, "w") as f:
    w = f.write
    w("FFBD 1\n"); w(f"cond {a.cond}\nmode fast\nn {n}\nm {len(fossils)}\nrho {a.rho}\n")
    if a.cond == "origin": w("root_prior none\n" + (f"origin_prior uniform {a.origin_prior[0]} {a.origin_prior[1]}\n" if a.origin_prior else "origin_prior none\n"))
    else: w("root_prior " + " ".join(a.root_prior) + "\norigin_prior none\n")
    w(f"init_lambda {a.init_lambda}\ninit_mu {a.init_mu}\ninit_psi {a.init_psi}\ninit_cond_age {cond_age:.10g}\ninit_clock {init_clock:.10g}\n")
    w(f"tips {N}\n")
    for t in order: w(f"{tid[t]} {t} {'E' if t in living else 'F'} {taxa[t][0]:.10g} {taxa[t][1]:.10g}\n")
    w(f"initial_tree {2 * N - 1}\n")
    for i in range(2 * N - 1):
        x = byid[i]; c0 = x.ch[0].id if x.ch else -1; c1 = x.ch[1].id if x.ch else -1
        w(f"{i} {x.par.id if x.par is not None else -1} {c0} {c1} {age[x]:.10g} 0\n")
    # constraints: anchors plus the free fossils whose home clade they contain
    cl = []
    for anc, nm in sorted(cons.items(), key=lambda q: (len(q[0]), q[1])):
        mem = set(anc) | {g for g, h in free_home.items() if h is not None and h <= anc} | {g for g in released if free_home[g] <= anc}
        cl.append((nm, sorted(tid[t] for t in mem)))
    for nm, mem in fcons.items(): cl.append((nm, sorted(tid[t] for t in mem)))
    if fcons: cl.sort(key=lambda q: (len(q[1]), q[0]))   # clades of fossils only: every constraint after those it contains
    w(f"constraints {len(cl)}\n")
    for nm, mem in cl: w(f"{nm} {len(mem)} " + " ".join(map(str, mem)) + "\n")
    w(f"extant_nodes {len(ext_nodes)}\n")
    for v in ext_nodes: w(f"{v} {nm_of(v)}\n")
    w(f"branches {len(dbr)}\n")
    for i, (p, c, _) in enumerate(dbr): w(f"{i} {p} {c}\n")
    w(f"terms {len(dterms)}\n")
    for j, (o, s, ids, _) in enumerate(dterms): w(f"{j} {o:.10g} {s:.10g} {len(ids)} " + " ".join(map(str, ids)) + "\n")
    for rr in ("stem", "crown"):
        ent = [(tid[f], mrca_full(xs).id) for f, (r, xs) in sorted(rules.items()) if r == rr]
        if ent: w(f"{rr} {len(ent)}\n" + "".join(f"{f} {v}\n" for f, v in ent))
    w("tip_dating 1\n"); ftips = {tid[x] for x in fossils}
    w(f"placed {len(placed_f)} " + " ".join(str(tid[x]) for x in placed_f) + "\n")
    w(f"dna_tips {len(dna_block_t)} " + " ".join(str(tid[x]) for x in dna_block_t) + "\n")
    if dbr:   # the living tip at the lower end of each DNA tip branch (ffbd: one DNA rate per piece of a branch split by fossils, as RevBayes)
        ln_ = leaf_names(blocks["dna"][0]); tipb = [(i, tid[ln_[i]]) for i, (p, c, _) in enumerate(dbr) if c < 0]
        w(f"dna_tip_of {len(tipb)}\n" + "".join(f"{i} {t}\n" for i, t in tipb))
    if not FREE:
        w(f"morph_branches {len(mbr)}\n")
        for i, (p, c, _) in enumerate(mbr): w(f"{i} {p} {c}\n")
        w(f"morph_terms {len(mterms)}\n")
        for j, (o, s, ids, _) in enumerate(mterms): w(f"{j} {o:.10g} {s:.10g} {len(ids)} " + " ".join(map(str, ids)) + "\n")
    for sec, tl in (("left_se", dterms), ("morph_left_se", mterms)):
        brs = dbr if sec == "left_se" else mbr   # only a fossil's own branch (one branch, ending at the fossil): the edges a sampled ancestor sets to 0
        lv_ = [(j, q[3]) for j, q in enumerate(tl) if q[3] is not None and len(q[2]) == 1 and brs[q[2][0]][1] in ftips]
        if sec == "morph_left_se" and (profm or a.morph_likelihood == "exact"): lv_ = []   # the profile already gives the likelihood at length 0
        if lv_ and not a.no_left_se: w(f"{sec} {len(lv_)}\n" + "".join(f"{j} {v:.10g}\n" for j, v in lv_))
    if profm:
        w(f"morph_profile {len(mkeys)}\n")
        for j, kk in enumerate(mkeys): w(f"{j} {len(profm[kk])} " + " ".join(f"{x:.6g} {y:.6g}" for x, y in profm[kk]) + "\n")
    if a.morph_likelihood == "exact":   # the characters themselves (variable among the block's taxa), one row per tip branch; ambiguous cells kept
        cells = raw_morph_cells(a.morph)
        kst = a.morph_states or 1 + max(int(c, 36) for v in cells.values() for x in v for c in x if c.isalnum())
        if FREE:   # one row per taxon with characters, by tip id; fFBD rebuilds the morphology tree after each move
            w("morph_free 1\n"); rows = [(tid[nm], nm) for nm in sorted(mnames, key=lambda t: tid[t])]
        else:
            lv_names = leaf_names(tbm)
            rows = [(i, nm) for i, nm in enumerate(lv_names) if nm is not None]
        w(f"morph_mk {kst} 4 variable {len(rows)} {len(MORPH_VAR)}\n")
        for i, nm in rows: w(f"{i} " + "".join(cells[nm][j] if len(cells[nm][j]) == 1 else "(" + cells[nm][j] + ")" for j in MORPH_VAR) + "\n")
    w(f"morph_sites {Lm}\ninit_morph_rate {init_mrate:.10g}\n")
(W / "full_start.nwk").write_text(nwk(full) + ";\n")
for x in post:   # dated starting tree (time units) and the topology of the living species, for full total-evidence FBD in RevBayes
    x.len = (age[x.par] - age[x]) if x.par is not None else 0.0
(W / "full_start_dated.nwk").write_text(re.sub(r"\)[-0-9.eE+]+:", "):", nwk(full, True)) + ";\n")
lv = copy_prune(placed_tree, set(living))
for x in nodes_post(lv):
    x.sup = None; x.len = (age[mrca_full(tips(x.par))] - age[mrca_full(tips(x))]) if x.par is not None else 0.0
(W / "living_backbone.nwk").write_text(nwk(lv, True) + ";\n")
(W / "rb_taxa.tsv").write_text("taxon\tage\n" + "".join(f"{t}\t{mid[t]:.10g}\n" for t in order))
print(f"wrote {a.out}: {N} taxa ({n} living, {len(fossils)} fossils), DNA block {len(dbr)} branches / {len(dterms)} terms, "
      f"morphology block {len(mbr)} branches / {len(mterms)} terms, {len(cl)} constraints")
