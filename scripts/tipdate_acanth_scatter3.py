#!/usr/bin/env python3
"""Test 10e: fFBD against the published MrBayes ages, three panels (DNA-only tree with fossils moving; her topology with fossils
moving; her topology with her fossil places fixed). Reads validation/tipdate_acanthuriformes_vs_mrbayes.tsv and
validation/tipdate_acanthuriformes_her_topology_vs_mrbayes.tsv; writes validation/tipdate_acanthuriformes_vs_mrbayes_3ways.png."""
import pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import os; V=os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'validation') + os.sep
a=pd.read_csv(V+'tipdate_acanthuriformes_vs_mrbayes.tsv',sep='\t'); h=pd.read_csv(V+'tipdate_acanthuriformes_her_topology_vs_mrbayes.tsv',sep='\t')
P=[(a,'ffbd','DNA-only tree, fossils move'),(h,'move','her topology, fossils move'),(h,'fixed','her topology + her fossil places fixed')]
fig,ax=plt.subplots(1,3,figsize=(16,5.6),sharex=True,sharey=True)
for x,(d,f,t) in zip(ax,P):
    d=d.dropna(subset=[f+'_median','mrbayes_median'])   # clades with a species missing from the MrBayes trees are left out
    ov=(d.mrbayes_hpd_lo<=d[f+'_hpd_hi'])&(d.mrbayes_hpd_hi>=d[f+'_hpd_lo'])
    for m,c,l in [(ov,'#2a6fdb','HPDs overlap'),(~ov,'#e8743b','no overlap')]:
        s=d[m]
        x.errorbar(s.mrbayes_median,s[f+'_median'],xerr=[s.mrbayes_median-s.mrbayes_hpd_lo,s.mrbayes_hpd_hi-s.mrbayes_median],yerr=[s[f+'_median']-s[f+'_hpd_lo'],s[f+'_hpd_hi']-s[f+'_median']],fmt='o',ms=4,color=c,elinewidth=.6,alpha=.8,label='%s (%d)'%(l,m.sum()),mec='white',mew=.5)
    for k,lab,dx,dy in [('60 species','crown Acanthurinae',4,-9),('20 species: Acanthuridae_Naso','crown Naso',10,12)]:
        r=d[d.clade.str.startswith(k)].iloc[0]; x.annotate(lab,(r.mrbayes_median,r[f+'_median']),xytext=(r.mrbayes_median+dx,r[f+'_median']+dy),fontsize=8,arrowprops=dict(arrowstyle='-',color='grey',lw=.7))
    diff=(d[f+'_median']-d.mrbayes_median)
    x.plot([0,70],[0,70],'--',color='grey',lw=1); x.set_xlim(0,70); x.set_ylim(0,70); x.grid(alpha=.25)
    x.set_title('fFBD: %s (%d clades)\nmean diff %+.1f Ma, median |diff| %.1f Ma'%(t,len(d),diff.mean(),diff.abs().median()),fontsize=10,loc='left')
    x.legend(fontsize=8,loc='upper left',frameon=False); x.set_xlabel('MrBayes (Santaquiteria et al. 2026), Ma')
    for sp in ('top','right'): x.spines[sp].set_visible(False)
ax[0].set_ylabel('fFBD tip dating, Ma')
fig.suptitle('Acanthuriformes, clades of living species in both analyses: median and 95% HPD',x=.01,ha='left')
plt.tight_layout(); plt.savefig(V+'tipdate_acanthuriformes_vs_mrbayes_3ways.png',dpi=150)
