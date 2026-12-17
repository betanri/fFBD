#!/usr/bin/env python3
"""Figure of test 10e: fFBD tip dating (fossils move, DNA-only tree of living species) against the published MrBayes
tip-dating analysis of Santaquiteria et al. (2026), clade by clade.

  python3 scripts/tipdate_acanth_figure.py [validation]   -> validation/tipdate_acanthuriformes_vs_mrbayes.png
"""
import sys, os
import pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

V = sys.argv[1] if len(sys.argv) > 1 else 'validation'
BLUE, GREY, ORANGE = '#2a6fdb', '#8a8a8a', '#e8743b'
d = pd.read_csv(os.path.join(V, 'tipdate_acanthuriformes_vs_mrbayes.tsv'), sep='\t').dropna(subset=['ffbd_median', 'mrbayes_median'])   # clades with a species missing from the MrBayes trees left out
ov = (d.mrbayes_hpd_lo <= d.ffbd_hpd_hi) & (d.mrbayes_hpd_hi >= d.ffbd_hpd_lo)
fig, a = plt.subplots(figsize=(7.6, 7.2))
for m, c, lab in ((ov, BLUE, '95%% HPDs overlap (%d clades)' % ov.sum()), (~ov, ORANGE, 'no overlap (%d)' % (~ov).sum())):
    x, y = d.mrbayes_median[m], d.ffbd_median[m]
    a.errorbar(x, y, xerr=[x - d.mrbayes_hpd_lo[m], d.mrbayes_hpd_hi[m] - x], yerr=[y - d.ffbd_hpd_lo[m], d.ffbd_hpd_hi[m] - y],
               fmt='o', ms=4.5, color=c, ecolor=c, elinewidth=.6, alpha=.75, mec='white', mew=.5, label=lab)
a.plot([0, 70], [0, 70], color=GREY, ls='--', lw=1, zorder=0)
a.set_xlim(0, 70); a.set_ylim(0, 70)
notes = {'60 species': 'crown Acanthurinae\n(MrBayes: Caprovesposus inside)', '20 species': 'crown Naso\n(no fossil inside in either)'}
for k, txt in notes.items():
    r = d[d.clade.str.startswith(k)]
    if len(r):
        r = r.iloc[0]
        a.annotate(txt, (r.mrbayes_median, r.ffbd_median), xytext=(r.mrbayes_median + (6 if k.startswith('19') else -6), r.ffbd_median + (12 if k.startswith('19') else -14)),
                   fontsize=8.5, ha='center', arrowprops=dict(arrowstyle='-', color=GREY, lw=.8))
for s in ('top', 'right'): a.spines[s].set_visible(False)
a.grid(alpha=.25, lw=.6)
a.set_xlabel('MrBayes tip dating, Santaquiteria et al. 2026: median and 95% HPD (Ma)')
a.set_ylabel('fFBD tip dating: median and 95% HPD (Ma)')
diff = (d.ffbd_median - d.mrbayes_median)
r = d[d.clade.str.startswith('crown')].iloc[0]
a.set_title('Acanthuriformes: %d clades of living species\nfFBD %.1f Ma younger on average; root %.1f Ma in fFBD, %.1f in MrBayes'
            % (len(d), -diff.mean(), r.ffbd_median, r.mrbayes_median), loc='left', fontsize=10.5)
a.legend(frameon=False, loc='upper left', fontsize=9)
plt.tight_layout(); out = os.path.join(V, 'tipdate_acanthuriformes_vs_mrbayes.png'); plt.savefig(out, dpi=150); print('wrote', out)
