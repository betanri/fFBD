#!/usr/bin/env python3
"""make.py: small cases that grow step by step (no data, every rate and the root fixed), as RevBayes scripts and fFBD inputs. Root 20 Ma, living tree (((A,B),C),(D,E))"""
import os
ext='ABCDE'; BB=((('A','B'),'C'),('D','E')); NA={('A','B'):9.,(('A','B'),'C'):14.,('D','E'):10.,BB:20.}
age=lambda n: 0. if isinstance(n,str) and len(n)==1 else (NA[n] if n in NA else None)
cases={ # fossils: name -> (age, living tip it starts on as a side branch), constraints (living members, fossils)
 'two':      ({'F1':(5.,'A'),'F2':(7.,'B')},[('AB',['F1','F2'])]),
 'two_old':  ({'F1':(5.,'A'),'F2':(12.,'C')},[('ABC',['F1','F2'])]),
 'nested':   ({'F1':(5.,'A'),'F2':(12.,'C')},[('AB',['F1']),('ABC',['F1','F2'])]),
 'four':     ({'F1':(5.,'A'),'F2':(7.,'B'),'F3':(12.,'C'),'F4':(3.,'C')},[('ABC',['F1','F2','F3','F4'])]),
 'six':      ({'F1':(5.,'A'),'F2':(7.,'B'),'F3':(12.,'C'),'F4':(3.,'C'),'F5':(6.,'D'),'F6':(8.,'E')},[('ABC',['F1','F2','F3','F4']),('DE',['F5','F6'])]),
 'single2':  ({'F1':(5.,'A'),'F2':(7.,'A')},[('A',['F1','F2'])]),
 'one_wide': ({'F1':(5.,'A')},[('AB',['F1'])]),
}
def build(F):
    att={}
    for f,(a,t) in F.items(): att.setdefault(t,[]).append((a,f))
    par={}
    def w(n,p):
        if not isinstance(n,str):
            for c in n: w(c,n)
        par[n]=p
    w(BB,None)
    def mk(n):     # -> nested nodes [age,name,children]
        if isinstance(n,str):
            x=[0.,n,[]]; L=sorted(att.get(n,[])); top=NA[par[n]]
            for i,(a,f) in enumerate(L): hi=L[i+1][0] if i+1<len(L) else top; x=[a+(hi-a)*.5 if hi>a else None,'',[x,[a,f,[]]]]
            return x
        return [NA[n],'',[mk(c) for c in n]]
    return mk(BB)
def nwk(n,p=None):
    s='('+','.join(nwk(c,n[0]) for c in n[2])+')' if n[2] else n[1]
    return s+(f':{p-n[0]:.10f}' if p is not None else ';')
os.makedirs('in',exist_ok=True)
open('in/back.nwk','w').write(nwk(build({}))+'\n')
for c,(F,C) in cases.items():
    T=build(F); open(f'in/{c}.nwk','w').write(nwk(T)+'\n')
    for r,e in (('pt',0.),('rng',1e-4)): open(f'in/{c}_{r}.tsv','w').write('taxon\tmax_age\tmin_age\n'+''.join(f'{t}\t0\t0\n' for t in ext)+''.join(f'{f}\t{a+e}\t{a-e}\n' for f,(a,t) in F.items()))
    open(f'in/{c}.cons.Rev','w').write('\n'.join(f'cons[{i}] = clade('+','.join(f'"{x}"' for x in list(m)+fs)+')' for i,(m,fs) in enumerate(C,1))+'\n')
    ids={t:i for i,t in enumerate(list(ext)+list(F))}; nodes=[]; k=[len(ids)]; rows={}
    def num(n,p):
        if n[2]:
            i=k[0]; k[0]+=1; ch=[num(x,i) for x in n[2]]
        else: i=ids[n[1]]; ch=[-1,-1]
        rows[i]=(p,ch,n[0]); return i
    num(T,-1); tips=lambda n: frozenset([n[1]]) if not n[2] else frozenset().union(*map(tips,n[2]))
    idx={}
    def ix(n):      # same order as num
        i=k2[0]; k2[0]+=1; idx[i]=tips(n)
        for x in n[2]:
            if x[2]: ix(x)
    k2=[len(ids)]; ix(T)
    ex=[('n_AB','AB'),('n_ABC','ABC'),('n_DE','DE'),('n_root','ABCDE')]
    def node(s): return min((i for i in idx if set(s)<=idx[i]),key=lambda i:len(idx[i]))
    o=['FFBD 1','cond root','mode control','n 5',f'm {len(F)}','rho 0.5','root_prior normal 20 1000','origin_prior none','init_lambda 0.1','init_mu 0.05','init_psi 0.05','init_cond_age 20','init_clock 0.05',f'tips {len(ids)}']
    o+=[f'{i} {t} E 0 0' for i,t in enumerate(ext)]+[f'{ids[f]} FOSSIL_{f} F {a} {a}' for f,(a,t) in F.items()]+[f'initial_tree {len(rows)}']
    o+=[f'{i} {p} {ch[0]} {ch[1]} {a:.10f} 0' for i,(p,ch,a) in sorted(rows.items())]
    o+=[f'constraints {len(C)}']+[f'c{i} {len(m)+len(fs)} '+' '.join(str(ids[x]) for x in list(m)+fs) for i,(m,fs) in enumerate(C)]
    o+=['extant_nodes 4']+[f'{node(s)} {n}' for n,s in ex]+['branches 0','terms 0']
    open(f'ff/{c}.txt','w').write('\n'.join(o)+'\n')
