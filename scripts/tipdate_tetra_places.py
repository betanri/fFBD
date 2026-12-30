#!/usr/bin/env python3
"""Test 10c: where each Tetraodontiformes fossil goes in TD-fFBD runs, against the posterior trees of Troyer et al. (2022).

Place of a fossil = the living species (shared by both trees) below the first ancestor that has living species below it.
Prints, per fossil: number of living species of the most probable place and its probability, in TD-fFBD and in Troyer's trees, the
probability of Troyer's place in TD-fFBD, and whether the two places match.

  python3 scripts/tipdate_tetra_places.py TROYER.nwk RUN1.trees [RUN2.trees ...]   (TROYER.nwk: one tree per line; 25% burn-in per run)
"""
import sys, re, collections
def parse(s):
    s=re.sub(r"\[[^\]]*\]","",s.strip()).rstrip(";"); i=0
    def node():
        nonlocal i
        n={"ch":[],"name":None,"p":None}
        if s[i]=="(":
            i+=1
            while True:
                c=node(); c["p"]=n; n["ch"].append(c)
                if s[i]==",": i+=1; continue
                i+=1; break
        j=i
        while i<len(s) and s[i] not in ",():": i+=1
        n["name"]=s[j:i] or None
        if i<len(s) and s[i]==":":
            i+=1
            while i<len(s) and s[i] not in ",()": i+=1
        return n
    return node()
def leaves(n):
    if not n["ch"]: return [n]
    out=[]
    for c in n["ch"]: out+=leaves(c)
    return out
def places(t, shared):
    L=leaves(t); res={}
    for f in L:
        if not f["name"].startswith("FF_"): continue
        a=f["p"]
        while a is not None:
            liv=frozenset(x["name"] for x in leaves(a) if not x["name"].startswith("FF_") and x["name"] in shared)
            if liv: break
            a=a["p"]
        res[f["name"]]=liv
    return res
ref_trees=[parse(l) for l in open(sys.argv[1]) if l.strip().startswith("(")]
shared=set(x["name"] for x in leaves(ref_trees[0]) if not x["name"].startswith("FF_"))
trees=[]
for fn in sys.argv[2:]:
    ls=[l.split("\t")[-1] for l in open(fn).read().splitlines()[1:] if l.strip()]
    ls=ls[len(ls)//4:]; trees+=ls
first=parse(trees[0]); shared&=set(x["name"] for x in leaves(first) if not x["name"].startswith("FF_"))
def count(T):
    c=collections.defaultdict(collections.Counter)
    for t in T:
        for f,p in places(t,shared).items(): c[f][p]+=1/len(T)
    return c
ref=count(ref_trees); cnt=count([parse(s) for s in trees]); same=0; F=sorted(set(ref)&set(cnt))
print("fossil\tplace_n_living\tp_top\ttroyer_place_n_living\ttroyer_p_top\tp_at_troyer_place\tmatch")
for f in F:
    top,c=cnt[f].most_common(1)[0]; tr,d=ref[f].most_common(1)[0]; m=top==tr; same+=m
    print(f"{f.replace('FF_','')}\t{len(top)}\t{c:.2f}\t{len(tr)}\t{d:.2f}\t{cnt[f][tr]:.2f}\t{'yes' if m else 'no'}")
print(f"most probable place the same: {same}/{len(F)}; TD-fFBD trees {len(trees)}, Troyer trees {len(ref_trees)}, living species in both {len(shared)}",file=sys.stderr)
