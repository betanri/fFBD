# Tip dating in fFBD: design note

Status: **experimental (December 2026)**: tested on the bears (against RevBayes total-evidence FBD) and on 10 simulated data
sets with known ages; Tetraodontiformes (published data) interim. Tests and figure: README [question 10](README.md#10-does-tip-dating-give-the-ages-of-full-total-evidence-fbd-fossils-with-morphological-characters-as-tips-experimental).

Before dating, check where the combined maximum-likelihood tree puts each fossil (`fossil_placement.tsv` in the work folder).
fFBD keeps placed fossils where that tree has them, and a fossil wrongly nested inside a living genus makes that genus as old as
the fossil. With few characters, release poorly supported fossils (`--release-below`) and place them by clade constraints, or
give a rooted topology with checked fossil positions (`--tree`). On a test set of about 80 living species and 32 Eocene to Miocene
fossils with about 100 characters, the combined tree nested Eocene fossils inside living genera: fFBD then dated a pair of
living species at 35 Ma, where the published total-evidence analysis has about 2 Ma, and clades with a fossil nested inside them
came out 22 Ma older on average (clades without one, 5 Ma). Morphology from few characters is not enough to place fossils
reliably by maximum likelihood; full total-evidence FBD moves them, fFBD does not. The option is new and is being validated; see
[Validation](#validation) at the end of this page for what has been tested so far.

## Contents

- [What the new mode does](#what-the-new-mode-does)
- [How to run it](#how-to-run-it)
- [How the phylogram shortcut changes](#how-the-phylogram-shortcut-changes)
    - [1. One phylogram per kind of data, each on its own taxa](#1-one-phylogram-per-kind-of-data-each-on-its-own-taxa)
    - [2. Separate clocks for morphology and DNA](#2-separate-clocks-for-morphology-and-dna)
    - [3. Sampled ancestors](#3-sampled-ancestors)
    - [4. Topology uncertainty of the fossils](#4-topology-uncertainty-of-the-fossils)
- [The morphology likelihood: Normal term and exact curves](#the-morphology-likelihood-normal-term-and-exact-curves)
- [Implementation](#implementation)
- [Validation](#validation)

## What the new mode does

In the standard mode, fFBD dates a fixed phylogram of living species, and each fossil is placed by a clade constraint only:
a fossil has an age window but no characters, so nothing but the constraint and the FBD process says where it sits.

In tip-dating mode (`tip_dating` input, built by `scripts/ffbd_tipdate.py`), the tree comes from a combined matrix of
morphology (living species and fossils) and DNA (living species), as in total-evidence ("tip-dated") FBD. Fossils with
morphological characters come in as tips with their own branch lengths. Their branch lengths, their ages and the node ages
are dated together.

## How to run it

1. Build the input from the combined matrix. `TAXA.tsv` has the columns taxon, min_age, max_age (living species 0 0);
   `--dna-parts` gives the gene x codon-position partitions. The script runs IQ-TREE for the topology, the branch lengths of
   each block and the bootstrap replicates, and writes `fossil_placement.tsv` to the work folder.

   ```
   python3 scripts/ffbd_tipdate.py --taxa taxa.tsv --dna dna.fasta --dna-parts dna_parts.nex --morph morph.nex \
           --outgroup OUT1,OUT2 --cond origin --origin-prior 37 55 --rho 1 --reps 100 --out input.txt --work work
   ```

2. Check `work/fossil_placement.tsv`. If a fossil sits where it should not, give a rooted topology with checked fossil positions
   (`--tree ROOTED.nwk`, for example a constrained search on published placements), or release weakly placed fossils
   (`--release-below 70`) and place them by clade constraints (`--constraints`).
3. Date it, two chains or more:

   ```
   ./ffbd run input.txt --prefix runs/td_r1 --clock exp --morph-clock strict --seed 1 --log-fossils
   ```

   `--clock` is the DNA clock and `--morph-clock` (strict, ln or igr) the morphology clock. The log has `morph_rate` and
   `lnL_morph`; `--log-fossils` adds each fossil's age and sampled-ancestor state.

A ready input for the bears is `examples/bears_tipdate_profile.txt`. For a reference run of full total-evidence FBD on the
same folder, use `scripts/te_fbd.sh` (RevBayes 1.3.2; `CKPT=TRUE` resumes a run stopped by a time limit), and compare the two
with `scripts/compare_tipdate.py`.

## How the phylogram shortcut changes

fFBD replaces the sequence likelihood by one Normal term per branch of an unrooted phylogram: the measured length b of a
branch, with its bootstrap standard error s, is compared with its expected length, the sum of rate x time along the branch.
Four things change when fossils are tips.

### 1. One phylogram per kind of data, each on its own taxa

A single phylogram from the combined matrix cannot be used directly. In a joint maximum-likelihood analysis each branch
length mixes DNA change and morphological change, in proportions that differ from branch to branch (a fossil branch has
only morphology), so no single clock can explain those lengths.

fFBD therefore takes the topology from the combined analysis and measures branch lengths separately for each kind of data,
on that topology pruned to the taxa that have the data:

| Block | Taxa (tips of its phylogram) | Branch lengths from | Standard errors |
|---|---|---|---|
| DNA | species with sequences: the living species, and any fossil with ancient DNA | the DNA partitions only (gene x codon position, merged), IQ-TREE on the fixed pruned topology | bootstrap of the sites, as now |
| Morphology | species scored for the characters: fossils, and the living species that were scored | the morphological characters only (Mk + ascertainment bias + gamma), IQ-TREE on the fixed pruned topology | bootstrap of the characters |

Each block's branches are paths in the full dated tree. Their expected lengths are sums of rate x time over the segments
of the path, exactly as fossils attached to a branch of living species split its time today. So **fossil branches carry
only morphological change**: a fossil's own branch is a branch of the morphology block and of no DNA block (unless the
fossil has ancient DNA, as two of the bears do).

### 2. Separate clocks for morphology and DNA

Each block has its own clock. The DNA block keeps the five clocks of the standard mode (`--clock`). The morphology block
has its own clock (`--morph-clock strict|ln|igr`, default `strict`, as in the RevBayes total-evidence tutorial), with
its own mean rate (prior Exponential(1), as the tutorial's morphological clock) and, for `ln` and `igr`, its own
variance. The two clocks share nothing but the dates.

### 3. Sampled ancestors

A fossil tip can be a sampled ancestor, a fossil on a branch with a zero-length branch of its own. In the dated tree its
own branch then has time zero, so its expected morphological length is zero; a measured length near zero (within its
standard error) favours a sampled ancestor, a long one is against it. fFBD already samples whether each fossil is a
sampled ancestor (move `collapse_expand`); in tip-dating mode this move and the fossil-age move also recompute the data
terms, since they change the time of data branches.

**Zero length needs a better approximation.** A Normal term with the bootstrap error is too lenient at zero length. In the
bears, the fossil Arctodus has ancient DNA whose own branch is 0.061 substitutions per site with a bootstrap error of 0.024.
Zero is then only 2.6 errors away, and fFBD made it a sampled ancestor in 25% of the samples. Full total-evidence FBD
(RevBayes) never did, because its sequences differ from those of its ancestor. So for each fossil's own branch,
`ffbd_tipdate.py` also computes D, the drop in exact log-likelihood when that branch is set to zero and all other branch
lengths stay at their maximum-likelihood values (IQ-TREE, one run per fossil). Below the measured length, the term then
uses the error b / sqrt(2D), when that is smaller than the bootstrap error. The Normal term then matches the exact
likelihood at zero length. Above the measured length, the bootstrap error stays. This is a split Normal, written in
sections `left_se` (DNA) and `morph_left_se` (morphology). It is used only on a branch that ends at a fossil and is one
branch of the dated tree. The edge at the root joins two branches and can never be zero; there, the sharper error biased
the age of the whole tree (bears: 50 Ma instead of 35.5 Ma). `--no-left-se` leaves these sections out.

### 4. Topology uncertainty of the fossils

The branch lengths of the morphology block are measured on one topology, so fFBD cannot move a fossil whose branch lengths
it uses: those fossils are **placed** (fixed where the combined analysis put them, but still free to be sampled ancestors).
Placement uncertainty is handled in three ways:

1. **Weakly placed fossils are released.** `ffbd_tipdate.py --release-below S` takes every fossil whose position has
   bootstrap support below S (default 70) out of the morphology block. It is then dated as in the standard mode: placed by
   a clade constraint, the smallest clade around it whose support is at least S, and moved by fFBD's fossil moves.
2. **Fossils without characters** (for example the two bears with no characters in the tutorial) are dated as in the
   standard mode, with a clade constraint or none.
3. **Several trees.** As for living species in the standard mode, date several trees (bootstrap trees of the combined
   matrix, or trees from different gene subsets) and pool or compare the ages.

What is **not** done: moving a placed fossil and recomputing its branch lengths at each step. That would need the morphological
likelihood at every step, which is full total-evidence dating.

## The morphology likelihood: Normal term and exact curves

A morphological matrix has tens to a few hundred characters, so morphological branch lengths are short, noisy, often zero,
and their bootstrap errors are large. The errors are floored at 1/L (L characters), as for DNA. The approximation is
worse than for genomic DNA.

On the bears this shows up in the morphological clock rate, not in the ages. Ten of the 33 morphology edges have a
maximum-likelihood length of 0, and their bootstrap error is the floor, 1/62. The Normal term then treats those edges as
almost surely zero, while the exact likelihood is nearly flat: for the Tremarctos edge it falls by 4 log units between 0 and
0.34, the Normal term by about 220. With the Normal term, fFBD's morphological rate is therefore about ten times lower than RevBayes' (0.003 against
0.038 changes per character per My), and the times make up for it: the ages still agree (VALIDATION.md, test 10a).

**Default since 15 December 2026: exact morphology likelihood curves.** `ffbd_tipdate.py` (`--morph-likelihood profile`, the
default) replaces each morphology term by the exact log-likelihood of that edge on a grid of about 20 lengths (IQ-TREE, the
other edges at their maximum-likelihood lengths and the gamma shape at its estimate; section `morph_profile`; piecewise linear
between grid points). `--morph-likelihood normal` gives the Normal term of the first version.

Why the default changed: on 10 simulated data sets (VALIDATION.md, test 10b) the Normal term underestimated the morphological
rate in every set (0.015 to 0.043, true 0.05) and made the deepest nodes too old: the crown of the living species was 4.1 Ma too
old on average and inside the 95% interval in only 6 of 10 sets. With the exact curves the rate is right (about 0.05), the crown
is 1.4 Ma too old on average and inside the interval in 9 of 10, and the mean error over all 278 clades falls from 1.24 to
0.97 Ma (coverage 91% with both). On the bears the two terms give nearly the same ages (0.6 and 0.7 Ma from RevBayes).
The curves are taken one edge at a time, with the other edges fixed, so they count shared information somewhat more than once
(a change can sit on either of two neighbouring edges) and the intervals are a little narrow (91% coverage where full
total-evidence FBD gives 98% on the same sets). A profile in which the neighbouring edges are re-estimated is open work.

## Implementation

- Input: new optional sections after `terms` (all written by `scripts/ffbd_tipdate.py`): `tip_dating`, `placed`,
  `dna_tips`, `morph_branches`, `morph_terms`, `left_se`, `morph_left_se`, `morph_profile`, `morph_sites`.
- Reference runs: `scripts/te_fbd.Rev` and `scripts/te_fbd.sh` run full total-evidence FBD in RevBayes 1.3.2 on the same
  folder; `scripts/compare_tipdate.py` compares the dated trees (ages of living clades, sampled ancestors, fossil positions). Without them nothing changes: default runs are byte-identical.
- The DNA block uses the existing `extant_nodes`, `branches` and `terms` sections; a branch may now end at a fossil tip.
- Morphology block: its own branch rates, clock, terms and caches; moves `morph_rate`, `morph_mean`, `morph_sigma`,
  `morph_joint`. The moves that change ages (`node_slide`, `node_slide_coupled`, `fossil_age`, `collapse_expand`,
  root and time-scale moves) add the change of the morphology terms. Regraft moves move only released fossils, which do not
  change any data branch.
- Output: log columns `morph_rate`, `morph_sigma` (relaxed clocks), `lnL_morph`; `--log-fossils` gives each fossil's age
  and sampled-ancestor state.

## Validation

Plain-language summary and figure: README [question 10](README.md#10-does-tip-dating-give-the-ages-of-full-total-evidence-fbd-fossils-with-morphological-characters-as-tips-experimental). Settings and numbers: [VALIDATION.md, test 10](VALIDATION.md#10-tip-dating-against-full-total-evidence-fbd-experimental).

- **Bears** (same matrix, same model as RevBayes total-evidence FBD): the median ages of the 7 clades of living bears are on
  average 0.7 Ma from RevBayes with the exact curves (0.6 Ma with the Normal term), and fFBD takes under a minute against
  about 2.5 h per RevBayes chain.
- **10 simulated data sets** (known ages): 91% of the true ages inside fFBD's 95% intervals, mean error 1.0 Ma; the crown
  of the living species inside the interval in 9 of 10 sets. RevBayes on the same sets (interim, 6 sets): 98%, 0.8 Ma.
- **Tetraodontiformes** (Bannikov et al. 2017 matrix, against the published ages of Troyer et al. 2022; interim): with the
  fossils at Troyer's placements, crown 102 Ma against 104 Ma; with the combined maximum-likelihood placements, 129 Ma.

Open points: fossils that full total-evidence FBD moves to other positions (fFBD keeps them fixed), and intervals that are a
little narrow.
