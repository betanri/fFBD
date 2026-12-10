#!/usr/bin/env python3
# Map the fixed read-in extant topology (RevBayes node index) to the rooted extant branches of fish_fast.py, for dna_fbd.Rev.
# Writes SET_DIR/exact_brlens.Rev: ext_bl[node index] := rate x time on the fixed unrooted topology (the two root branches summed).
# Usage: exact_brlens.py SET_DIR     (reads SET_DIR/backbone.nwk and SET_DIR/topology_rev_index.nwk; if the second is missing,
# it is made by printing the backbone in RevBayes, which must then be on the PATH)
import sys, re, pathlib, subprocess
d = pathlib.Path(sys.argv[1])
if not (d / "topology_rev_index.nwk").exists():
    (d / "index.Rev").write_text(f'topology <- readTrees("{d}/backbone.nwk", treetype="non-clock")[1]\nprint(topology)\nq()\n')
    o = subprocess.run(["rb", str(d / "index.Rev")], capture_output=True, text=True).stdout
    (d / "topology_rev_index.nwk").write_text([l.strip() for l in o.splitlines() if l.strip().startswith("(") and "index=" in l][0] + "\n")
def parse(s):
    s = s.strip(); s = s[s.index("("):].rstrip(";")
    i = 0
    def node():
        nonlocal i
        n = {"ch": [], "name": None, "idx": None}
        if s[i] == "(":
            i += 1
            while True:
                n["ch"].append(node())
                if s[i] == ",": i += 1; continue
                assert s[i] == ")"; i += 1; break
        m = re.match(r"[^,():;\[]+", s[i:])
        if m:
            if not n["ch"]: n["name"] = m.group(0)
            i += len(m.group(0))
        if i < len(s) and s[i] == "[":
            j = s.index("]", i); mm = re.search(r"index=(\d+)", s[i:j]); n["idx"] = int(mm.group(1)) if mm else None; i = j + 1
        if i < len(s) and s[i] == ":":
            i += 1; m = re.match(r"[-0-9.eE+]+", s[i:]); i += len(m.group(0))
        return n
    return node()
def tips(n): return [n["name"]] if not n["ch"] else [t for c in n["ch"] for t in tips(c)]
rooted = parse(open(d / "backbone.nwk").read())
all_t = frozenset(tips(rooted)); ref = sorted(all_t)[0]; n = len(all_t)
key = lambda st: st if ref not in st else all_t - st
edge_ids = {}
i = 0
def walk(nd):
    global i
    for c in nd["ch"]:
        i += 1; edge_ids.setdefault(key(frozenset(tips(c))), []).append(i); walk(c)
walk(rooted)
assert i == 2 * n - 2 and len(edge_ids) == 2 * n - 3
tree = parse(open(d / "topology_rev_index.nwk").read())
nodes = []
def col(nd):
    nodes.append(nd)
    for c in nd["ch"]: col(c)
col(tree)
assert len(nodes) == 2 * n - 2, (len(nodes), n)
L = ["# node index of the fixed extant topology (unrooted) -> rate x time; the two root branches share one edge (scripts/exact_brlens.py)"]
done = set()
for nd in sorted(nodes, key=lambda x: x["idx"]):
    st = frozenset(tips(nd))
    if st == all_t:
        assert nd["idx"] == 2 * n - 2, nd["idx"]; continue
    ids = sorted(edge_ids[key(st)])
    L.append(f"ext_bl[{nd['idx']}] := abs(" + " + ".join(f"branch_rates[{b}] * branch_time[{b}]" for b in ids) + ")")
    done.add(key(st))
assert len(done) == 2 * n - 3
assert [x["idx"] for x in sorted(nodes, key=lambda x: x["idx"])] == list(range(1, 2 * n - 1))
open(d / "exact_brlens.Rev", "w").write("\n".join(L) + "\n")
print(d.name, "ok, edges", len(done))
