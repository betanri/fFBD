#!/usr/bin/env python3
"""Test 10c: where each Tetraodontiformes fossil goes in fFBD runs, against the majority-rule tree of Troyer et al. (2022).

Place of a fossil = the living species (shared by both trees) below the first ancestor that has living species below it.
Prints, per fossil: size of the top fFBD place, its probability, the probability of Troyer's place, and whether they match.

  python3 scripts/tipdate_tetra_places.py MAJORITY.nwk RUN1.trees [RUN2.trees ...]   (25% burn-in per file)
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
maj=parse(open(sys.argv[1]).read())
shared=set(x["name"] for x in leaves(maj) if not x["name"].startswith("FF_"))
trees=[]
for fn in sys.argv[2:]:
    ls=[l.split("\t")[-1] for l in open(fn).read().splitlines()[1:] if l.strip()]
    ls=ls[len(ls)//4:]; trees+=ls
first=parse(trees[0]); shared&=set(x["name"] for x in leaves(first) if not x["name"].startswith("FF_"))
ref=places(maj,shared)
cnt=collections.defaultdict(collections.Counter)
for s in trees:
    for f,p in places(parse(s),shared).items(): cnt[f][p]+=1
n=len(trees); same=0
print("fossil\ttop_place_n\tp_top\tp_troyer_place\tmatch")
for f in sorted(ref):
    top,c=cnt[f].most_common(1)[0]; pt=cnt[f][ref[f]]/n; m=top==ref[f]; same+=m
    print(f"{f}\t{len(top)}\t{c/n:.2f}\t{pt:.2f}\t{'yes' if m else 'NO (troyer '+str(len(ref[f]))+')'}")
print(f"# top place = Troyer majority place: {same}/{len(ref)}; trees {n}; shared living {len(shared)}")
