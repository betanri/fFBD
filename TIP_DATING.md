# Tip dating in fFBD (TD-fFBD): design note

Status (26 December 2026): **validated.** The exact morphology likelihood equals
RevBayes, the placements of moving fossils match an exact calculation, and on 10 simulated data sets the ages and fossil placements match
full total-evidence FBD in RevBayes. Against RevBayes on the same inputs and against the truth over 10 conditions of rising
difficulty, TD-fFBD matches RevBayes for both ages and fossil placements (Validation 10f; the agreement is closest where RevBayes converged). Tests and figure: README [question 10](README.md#10-does-tip-dating-give-the-ages-of-full-total-evidence-fbd-fossils-with-morphological-characters-as-tips).

fFBD has two modes. In **tip dating (TD-fFBD)**, the subject of this page, morphological characters place the fossils. In
**clade dating (CD-fFBD)**, the default, every fossil is assigned to a clade by its taxonomy, and the program samples where in
that clade it attaches. Neither is node dating (node calibration in these pages), which keeps only the oldest fossil of each
node, as a minimum age, and drops the others.

**What you give.** Unlike other tip-dating (total-evidence) programs, TD-fFBD does **not** take a total-evidence matrix. You give:

1. **the tree of the living species from genomic data**, as a phylogram with bootstrap errors (or the DNA alignment it comes
   from). It stays fixed during the run, as in clade dating (CD-fFBD);
2. **a morphological matrix**: the fossils and some living species scored for the characters.

The DNA and the morphology are separate inputs: the alignments are used only for the branch lengths of the living species and
their bootstrap errors. TD-fFBD reads the characters at every step (the exact Mk likelihood, as RevBayes) and moves each fossil
with characters on the fixed tree of the living species. Where a fossil sits comes from its characters and the FBD prior
together. Clade constraints (optional) keep fossils inside a clade; use them for unstable fossils, for example those with much
missing data. Date several genomic trees (different data sets or gene subsets) to include the uncertainty of the living
species' topology.

## Contents

- [The default: fossils move on the fixed genomic tree](#the-default-fossils-move-on-the-fixed-genomic-tree)
- [How to run it](#how-to-run-it)
    - [Choose the clocks by fit](#choose-the-clocks-by-fit)
    - [Why heated chains](#why-heated-chains)
    - [Deep root attraction: check the deep ages](#deep-root-attraction-check-the-deep-ages)
    - [Let the character rate change through time (`--morph-time`)](#let-the-character-rate-change-through-time---morph-time)
- [The exact morphology likelihood](#the-exact-morphology-likelihood)
- [Option: placed fossils, for run-time bottlenecks](#option-placed-fossils-for-run-time-bottlenecks)
    - [1. One phylogram per kind of data, each on its own taxa](#1-one-phylogram-per-kind-of-data-each-on-its-own-taxa)
    - [2. Separate clocks for morphology and DNA](#2-separate-clocks-for-morphology-and-dna)
    - [3. Sampled ancestors](#3-sampled-ancestors)
    - [4. Topology uncertainty of the fossils](#4-topology-uncertainty-of-the-fossils)
    - [The approximate morphology terms: Normal term and exact curves](#the-approximate-morphology-terms-normal-term-and-exact-curves)
- [Implementation](#implementation)
- [Validation](#validation)

## The default: fossils move on the fixed genomic tree

In clade dating (CD-fFBD), fFBD dates a fixed phylogram of living species, and each fossil is placed by a clade constraint only:
a fossil has an age window but no characters. In tip dating (TD-fFBD), fossils scored for morphological characters are tips with
their own branches, as in total-evidence FBD.

- **The living species.** Their tree is fixed and their branch lengths enter as in CD-fFBD: one term per edge
  of the genomic phylogram, with its bootstrap error, under the DNA clock (`--clock`); in tip dating the term is Poisson-shaped by
  default (see *The shape of the DNA terms* below). With the exponential clock
  (`--clock exp`), each piece of a living branch split where fossils join has its own DNA rate, as in RevBayes (one rate per
  branch of the full tree); the branch's expected length is the sum of rate x time over its pieces. See *DNA rate per piece* below.
- **The morphology.** TD-fFBD computes the likelihood of the characters on the current dated tree at every step: the Mk model
  with gamma rates among characters (four categories) and the correction for variable characters only, as RevBayes
  (`coding="variable"`). The tree used is the dated tree pruned to the taxa with characters. Each of its branches has an
  expected length (morphological rate x time) under its own clock (`--morph-clock strict|ln|igr`, mean rate ~ Exponential(1)).
- **The fossils move.** The regraft moves of CD-fFBD move each fossil with characters to new placements, inside its
  constraint clades (crown, stem and daughter-stem rules as in CD-fFBD), and the age and sampled-ancestor moves
  change its age and whether it is a sampled ancestor. A group of fossils that sit together (a clade of fossils only, for
  example several species of one fossil genus) is also moved as a whole to a new placement, because moving its fossils one by one
  would mean breaking the group up first, which their characters resist. Each move recomputes the morphology likelihood. The
  topology of the living species never changes.

So the shortcut is the same as in CD-fFBD for the living species (a phylogram replaces the alignment), and there is
no shortcut for the fossils: their characters are read as in full total-evidence FBD.

## How to run it

1. Build the input. `TAXA.tsv` has the columns taxon, min_age, max_age (living species 0 0). Give the genomic tree of the
   living species in one of three ways:

   ```
   # (a) a genomic phylogram and its bootstrap trees (no alignment needed)
   python3 scripts/ffbd_tipdate.py --taxa taxa.tsv --morph morph.nex --living-tree genomic.nwk --living-boot boot.nwk \
           --outgroup OUT1 --constraints clades.tsv --cond root --root-prior uniform 55.8 64 --rho 0.9 --out input.txt --work work
   # (b) a genomic topology, branch lengths and bootstrap errors from the alignment
   python3 scripts/ffbd_tipdate.py --taxa taxa.tsv --morph morph.nex --living-tree genomic.nwk --dna dna.fasta --dna-parts parts.nex ...
   # (c) the maximum-likelihood tree of the DNA alone (IQ-TREE, partitioned), rooted on --outgroup
   python3 scripts/ffbd_tipdate.py --taxa taxa.tsv --morph morph.nex --dna dna.fasta --dna-parts parts.nex --outgroup OUT1,OUT2 ...
   ```

   `--dna-parts` gives the partitions of coding DNA (gene x codon position). The tree of the living species is never taken from
   a combined DNA + morphology analysis. `--constraints` lists clades (name, then the taxa, comma-separated: living species and
   the fossils that belong to the clade). A fossil with characters moves anywhere inside the smallest constraint clade that
   holds it, or anywhere in the tree if it is in none. The start placements come from a morphology-only maximum-likelihood tree with
   the living species constrained to the genomic tree; fossils whose start placement breaks a constraint start on the stem of their
   clade. A constraint with fossils only (no living species) keeps those fossils together as one clade, for example several
   species of one fossil genus; it lies inside the constraint of its fossils, and nested fossil clades are allowed.
   `--rules RULES.tsv` (fossil, `stem` or `crown`, the living species whose MRCA is node X) adds the crown and stem rules of CD-fFBD
   ([README, Crown and stem rules](README.md#crown-and-stem-rules)): on the stem of X only, or inside crown X.
   With way (a), `--living-se SE.tsv` gives the standard error of each edge of the genomic phylogram directly (the taxa on one side
   of the edge, comma-separated, and the error) instead of `--living-boot`, for example when the bootstrap trees have another
   topology.
2. Date it, two runs or more with different seeds:

   ```
   ./ffbd run input.txt --prefix runs/td_r1 --clock igr --morph-clock igr --seed 1 --log-fossils
   ```

   `--clock` is the DNA clock and `--morph-clock` (strict, ln or igr) the morphology clock; the values above are an
   example, so [choose both by fit](#choose-the-clocks-by-fit) first. The log has `morph_rate`,
   `morph_alpha` (gamma shape) and `lnL_morph`; `--log-fossils` adds each fossil's age and sampled-ancestor state; the tree
   file has each fossil's placement. Each run uses **four heated copies of the chain by default** (`--heated 4 --hottest 0.5 --heat-on all`)
   on up to four processors, and logs the cold one, because a single chain can leave a fossil where it started
   ([Why heated chains](#why-heated-chains)). `--heated 1` gives a single chain.
3. Check the runs against each other. Ages can agree between chains while fossil placements do not, so check the placements too:

   ```
   python3 scripts/tipdate_chain_check.py runs/td_r1.trees runs/td_r2.trees runs/td_r3.trees runs/td_r4.trees
   ```

   For each fossil it compares the branch of the living tree it attaches to in each chain, and gives the distance between
   the chains (0 = the same placements, 1 = no placement in common). It exits with status 1 when a fossil's distance is above 0.2:
   run the chains longer, or more of them, before using the results.

A ready input for the bears is `examples/bears_tipdate_free.txt` (about 30 s). The bears are a software check only: their only DNA
is cytb, one mitochondrial gene (saturation; no nuclear DNA), so their tree of living species is not a genomic tree. For a reference run of full total-evidence FBD
on the same folder, use `scripts/te_fbd.sh` (RevBayes 1.3.2), and compare the two with `scripts/compare_tipdate.py`.

### Choose the clocks by fit

**Do not rely on the default `--morph-clock strict` without checking it.** A strict clock gives every branch the same
morphological rate, and characters rarely evolve that evenly. The clock can move both the ages and the fossil placements, so
fit it on your own data before dating, as for the DNA clock
([Choosing the clock](README.md#choosing-the-clock)). Estimate the marginal likelihood of each choice by stepping-stone
sampling and keep the highest:

```
for c in exp ln gam igr acln; do for m in strict ln igr; do for t in none shift trend; do for s in 1 2; do
  ./ffbd run input.txt --prefix fit/${c}_${m}_${t}_$s --clock $c --morph-clock $m --morph-time $t --seed $s --heated 1 \
      --burnin 20000000 --ss 64 --ss-burn 1000000 --ss-gens 10000000 --ss-every 5000
done; done; done; done
```

Each run writes `PREFIX.ml.tsv`; compare the column `stepping_stone`. Here `--ss` puts its powers on the DNA terms and the
characters together, so the DNA clock, the character clock and the change of the character rate through time
([`--morph-time`](#let-the-character-rate-change-through-time---morph-time)) are compared on the same scale. `--morph-time`
needs `--cond root`; leave it out otherwise. The runs are independent, so they can all run at the same time.

- Run two seeds of each. A difference is only meaningful when it is clearly larger than the difference between seeds.
- When two choices are within about 3 log units, date with both and report both, ages and fossil placements.
- With few characters or few living species scored, the fit may not separate the clocks. Then compare the dates under each.

### Why heated chains

Moving a fossil to another branch can need a different age, rate and neighbours at the same time, so a single chain may cross
between two good placements very rarely, or never in a run. On 160 simulated data sets (20 trees, 8 settings from 25 to 500
characters; the two chains of a set start with the fossils in different random placements), single chains of 1e8 steps disagreed on
the placement of at least one fossil (distance above 0.2) in 44 sets, and strongly (above 0.5) in 14. The cause is the sampling, not
the model. Heated copies cross between the placements and pass them to the cold chain. On two larger sets (80 living species, 32
fossils) single chains of 4e8 steps disagreed on 16 and 13 fossils; heated runs of 2e8 steps disagreed on none. With heated chains
(1e8 steps per copy) the two runs agree on every fossil in all 44.

Heated copies help, they do not prove convergence: still compare two runs with different seeds (step 3), better with the fossils
of each run starting in different places.

**Run time.** The morphology likelihood is computed at every step, so a run takes longer than in CD-fFBD: about
30 s per chain on the bears (18 taxa with characters), about 2 hours for 1e8 steps on the reduced Tetraodontiformes matrix
(30 living species, 37 fossils, 210 characters with up to 9 states). The four copies run side by side, so with four free processors a
heated run takes about as long as a single chain, and four times as long on one processor. Only the branches above a changed node are recomputed. When run time is the bottleneck (very large matrices), the
placed-fossil mode below is faster.

### Deep root attraction: check the deep ages

Tip dating can push the root and the deepest nodes much too far back in time, even when the fossil placements are right and the
younger clades have sensible ages. Arcila et al. (2015) showed this in tetraodontiform fishes, before the effect had a name: tip
dating in MrBayes and BEAST put the origin of the order at about 119-185 Ma, node calibration of the same group at about 86-96 Ma, and
the older ages implied long gaps before the first fossils. Ronquist et al. (2016) named it **deep root attraction**. They traced it
to vague or wrong priors combined with a model that fits the data poorly, in their mammal data mostly a conflict between the
morphology and the molecules under the Mk model. TD-fFBD uses the Mk model too, so **it can happen in TD-fFBD**.

**How to find it.**

1. Get both runs to converge first: the deep nodes are often the slowest to reach an effective sample size of 200.
2. Date the same living tree and fossils without the characters (CD-fFBD), with the same root prior and the
   same clade constraints. Deep nodes much older in TD-fFBD, with younger clades that agree, are the sign of deep root attraction.
3. Run both inputs with `--no-data` and compare the root ages. If they agree, the priors are the same and the characters are what
   pulls the root back.

**If you find it:**

- Let the character rate change through time (`--morph-time shift`, [next section](#let-the-character-rate-change-through-time---morph-time)). It deals directly with
  one cause: characters that changed faster early in the history of the group.
- Report the ages and the fossil placements with and without it, and the CD-fFBD ages next to them. Treat the deep ages with caution.
- Repeat the tip dating under another reasonable root prior, and report how much the deep ages change.
- Check the characters and the constraints of the oldest stem fossils, which sit on the deepest branches.
- A maximum age for the root is not a cure. It does not remove what pulls the root back, and a uniform prior with a loose maximum
  gives very old roots as much weight as young ones (VALIDATION.md, 10g).

Ronquist et al. (2016) reduced the effect with priors on the FBD rates that make long gaps without fossils unlikely and,
in part, with a model of diversified sampling of the living species. fFBD has neither: its FBD rate priors are fixed, and it assumes that living
species are sampled at random.

### Let the character rate change through time (`--morph-time`)

**Why.** The morphological clock lets each branch have its own rate, but around one mean rate for the whole history of the group. If
characters changed faster early on, the deepest branches carry many changes, and a model with one mean rate reads them as time: the
root moves back. This is one cause of deep root attraction, not the only one.

**What it does.** The mean morphological rate changes through time, and TD-fFBD estimates how much from the characters and the fossil ages:

```
./ffbd run input.txt --prefix runs/td_r1 --clock exp --morph-clock ln --morph-time shift --seed 1 --log-fossils
```

- `--morph-time shift`: one change of rate, at a time estimated between the root and the present. **Use this one first**: in the simulations it
  gave the best root ages and recovered the change of rate.
- `--morph-time trend`: the rate rises or falls steadily (exponentially) from the root to the present.
- `--morph-time none` (default): one mean rate.

It needs root conditioning (`--cond root` in `ffbd_tipdate.py`). An example to try: `examples/sim_tipdate_early_burst.txt` (simulated: rate 15 times
higher in the first 30% of the history, true root 68.15 Ma).

**The model.** The rate of each branch is multiplied by g(u), where u = age / root age (1 at the root, 0 today) and g = 1 today: g = exp(k u) for a
trend; g = exp(k) before the shift (u > x) and 1 after it for a shift. The expected length of a branch is its rate x the integral of g over the
branch. k = log(rate at the root / rate today) ~ Normal(0, 1.5) (`--morph-time-sd`), so faster and slower early rates are equally likely
beforehand; x ~ Uniform(0, 1). `morph_rate` is then the mean rate today.

**How to read it.** `morph_time_log_ratio` in the log is k: its 95% interval holds 0 when the characters show no change of rate, and lies above
0 when they changed faster early on (exp(k) times faster). `morph_time_shift` is x, the time of the shift as a share of the root age.

**Limits.**

- It corrects one cause. Unsuitable priors, or characters that mislead in other ways, can still move the root.
- It needs fossils near the root. Without them a fast early rate and an old root are hard to tell apart, and the root goes back towards its
  prior: in the two simulated trees whose oldest fossil is less than two thirds as old as the root, the root came out 16-31% too young.

Tests, ages and fossil placements: [VALIDATION.md, 10g](VALIDATION.md#10g-deep-root-attraction-a-character-rate-that-changes-through-time).

## The exact morphology likelihood

The Mk model with K states (K from the matrix, or `--morph-states`), four gamma categories (category means; shape
~ Exponential(1), move `morph_alpha`), and the correction for variable characters, computed for each pattern of missing data
as RevBayes `coding="variable"`. Unseen states of a character are pooled, and characters are grouped by the number of states
they show, so a character with two states costs as much as a binary character. Each branch keeps two buffers of partial
likelihoods; a move recomputes only the branches above the nodes it changed, and a rejected move restores them.

Checks (VALIDATION.md, test 10): at the same tree and parameters the log-likelihood equals RevBayes' (bears -458.2006 in both;
a reduced Tetraodontiformes matrix with 9 states and ambiguous cells, -3844.926 in both), and a run that recomputes everything
from scratch after every step (`--check-every-step`) agrees with the cached values in every clock combination.

## Option: placed fossils, for run-time bottlenecks

`ffbd_tipdate.py --fossils placed` keeps the fossils in place. The tree comes from a combined matrix (DNA + morphology), each fossil
with characters stays where that tree puts it, and the morphology enters as one term per branch of a morphology phylogram
(`--morph-likelihood profile` or `normal`), or as the exact likelihood on the fixed tree (`exact`). It is faster on large
matrices, but the ages are only as good as the placements: on a test set of about 80 living species and 32 Eocene to Miocene
fossils, the combined tree nested Eocene fossils inside living genera, and TD-fFBD dated a pair of living species at 35 Ma where
the published total-evidence analysis has about 2 Ma. Use it only when run time is the bottleneck, and check
`work/fossil_placement.tsv` first. The rest of this section describes it.


fFBD replaces the sequence likelihood by one term per branch of an unrooted phylogram (Normal in clade dating; for DNA in tip dating, Poisson-shaped by default, `--dna-terms`): the measured length b of a
branch, with its bootstrap standard error s, is compared with its expected length, the sum of rate x time along the branch.
Four things change when fossils are tips.

### 1. One phylogram per kind of data, each on its own taxa

A single phylogram from the combined matrix cannot be used directly. In a joint maximum-likelihood analysis each branch
length mixes DNA change and morphological change, in proportions that differ from branch to branch (a fossil branch has
only morphology), so no single clock can explain those lengths.

TD-fFBD therefore takes the topology from the combined analysis and measures branch lengths separately for each kind of data,
on that topology pruned to the taxa that have the data:

| Block | Taxa (tips of its phylogram) | Branch lengths from | Standard errors |
|---|---|---|---|
| DNA | species with sequences: the living species, and any fossil with ancient DNA | the DNA partitions only (gene x codon position, merged), IQ-TREE on the fixed pruned topology | bootstrap of the sites, as in CD-fFBD |
| Morphology | species scored for the characters: fossils, and the living species that were scored | the morphological characters only (Mk + ascertainment bias + gamma), IQ-TREE on the fixed pruned topology | bootstrap of the characters |

Each block's branches are paths in the full dated tree. Their expected lengths are sums of rate x time over the segments
of the path, exactly as fossils attached to a branch of living species split its time today. So **fossil branches carry
only morphological change**: a fossil's own branch is a branch of the morphology block and of no DNA block (unless the
fossil has ancient DNA, as two of the bears do).

### 2. Separate clocks for morphology and DNA

Each block has its own clock. The DNA block keeps the five clocks of CD-fFBD (`--clock`). The morphology block
has its own clock (`--morph-clock strict|ln|igr`, default `strict`, as in the RevBayes total-evidence tutorial; [choose it by fit](#choose-the-clocks-by-fit)), with
its own mean rate (prior Exponential(1), as the tutorial's morphological clock) and, for `ln` and `igr`, its own
variance. The two clocks share nothing but the dates.

**DNA rate per piece.** As in RevBayes, every branch of the full tree (living species and fossils) has its own DNA rate. A
branch of living species that fossils join is therefore split into pieces, each with its own rate, and only the sum over the
pieces is seen by the DNA. This is the default when the DNA clock is exponential: one rate per node of the full tree (rate of
the branch above it, ~ Exponential(mean m), m ~ Exponential(10)), the DNA terms summing rate x time over the pieces of each
branch. The input needs the section `dna_tip_of` (which living species ends
each DNA tip branch), written by `scripts/ffbd_tipdate.py`. Off with `--no-dna-pieces`; other DNA clocks, inputs without
`dna_tip_of` and fossils with ancient DNA keep one rate per branch of the living tree. Moves: `dna_piece_rate` (one rate),
`dna_piece_mean` (the mean rate) and `dna_piece_joint` (both together).

**The shape of the DNA terms.** Each branch of the living tree enters as a term around its IQ-TREE length x0 with the
bootstrap error se. In tip dating the term is Poisson-shaped: log-likelihood a ln x - b x (b = x0 / se^2, at least 1 / se;
a = x0 b), with its peak and curvature at x0, and an error that grows with the length, as in the exact likelihood. This matters
with short alignments (one gene; errors of 30-50% of the lengths), where a Normal term with a fixed error would pull the DNA
clock rate down. With it, TD-fFBD's ages match those of RevBayes, which reads the alignment (Validation 10f; Acanthuriformes,
one gene: clade ages 0.37 Ma apart with DNA only, 0.15 Ma with DNA and characters). With genome-scale
alignments the errors are a few percent and the two shapes nearly coincide; clade dating uses the Normal term. Set by
`--dna-terms auto` (default), `normal` or `poisson`.

**Fossils that share one age.** RevBayes's FBD places fossils of equal age above one another as sampled
ancestors far more often than its prior allows, even with no data. For comparisons with RevBayes, make such ages different by at
most 0.002 Ma first (Validation 10f).

### 3. Sampled ancestors

A fossil tip can be a sampled ancestor, a fossil on a branch with a zero-length branch of its own. In the dated tree its
own branch then has time zero, so its expected morphological length is zero; a measured length near zero (within its
standard error) favours a sampled ancestor, a long one is against it. TD-fFBD samples whether each fossil is a
sampled ancestor (move `collapse_expand`); in tip-dating mode this move and the fossil-age move also recompute the data
terms, since they change the time of data branches.

**Zero length with Normal terms.** A Normal term with the bootstrap error is too lenient at zero length. In the
bears, the fossil Arctodus has ancient DNA whose own branch is 0.061 substitutions per site with a bootstrap error of 0.024.
Zero is then only 2.6 errors away, and with plain Normal terms TD-fFBD makes it a sampled ancestor in 25% of the samples. Full
total-evidence FBD (RevBayes) never does, because its sequences differ from those of its ancestor. So for each fossil's own branch,
`ffbd_tipdate.py` also computes D, the drop in exact log-likelihood when that branch is set to zero and all other branch
lengths stay at their maximum-likelihood values (IQ-TREE, one run per fossil). Below the measured length, the term then
uses the error b / sqrt(2D), when that is smaller than the bootstrap error. The Normal term then matches the exact
likelihood at zero length. Above the measured length, the bootstrap error stays. This is a split Normal, written in
sections `left_se` (DNA) and `morph_left_se` (morphology). It is used only on a branch that ends at a fossil and is one
branch of the dated tree. The edge at the root joins two branches and can never be zero; there, the sharper error would bias
the age of the whole tree (bears: 50 Ma instead of 35.5 Ma). `--no-left-se` leaves these sections out. The DNA sections
`left_se` are used only with `--dna-terms normal`: the default Poisson-shaped DNA terms already go to minus infinity at zero
length. `morph_left_se` applies to the Normal morphology terms (`--morph-likelihood normal`).

### 4. Topology uncertainty of the fossils

The branch lengths of the morphology block are measured on one topology, so TD-fFBD cannot move a fossil whose branch lengths
it uses: those fossils are **placed** (fixed where the combined analysis put them, but still free to be sampled ancestors).
Placement uncertainty is handled in three ways:

1. **Weakly placed fossils are released.** `ffbd_tipdate.py --release-below S` takes every fossil whose position has
   bootstrap support below S (default 0: no fossil is released) out of the morphology block. It is then dated as in CD-fFBD: placed by
   a clade constraint, the smallest clade around it whose support is at least S, and moved by TD-fFBD's fossil moves.
2. **Fossils without characters** (for example the two bears with no characters in the tutorial) are dated as in
   CD-fFBD, with a clade constraint or none.
3. **Several trees.** As for living species in CD-fFBD, date several trees (bootstrap trees of the combined
   matrix, or trees from different gene subsets) and pool or compare the ages.

What is **not** done: moving a placed fossil and recomputing its branch lengths at each step. That would need the morphological
likelihood at every step, which is full total-evidence dating.

### The approximate morphology terms: Normal term and exact curves

A morphological matrix has tens to a few hundred characters, so morphological branch lengths are short, noisy, often zero,
and their bootstrap errors are large. The errors are floored at 1/L (L characters), as for DNA. The approximation is
worse than for genomic DNA.

On the bears this shows up in the morphological clock rate, not in the ages. Ten of the 33 morphology edges have a
maximum-likelihood length of 0, and their bootstrap error is the floor, 1/62. The Normal term then treats those edges as
almost surely zero, while the exact likelihood is nearly flat: for the Tremarctos edge it falls by 4 log units between 0 and
0.34, the Normal term by about 220. With the Normal term, TD-fFBD's morphological rate is therefore about ten times lower than RevBayes' (0.003 against
0.038 changes per character per My), and the times make up for it: the ages still agree (VALIDATION.md, test 10a).

**Exact morphology likelihood curves (`--morph-likelihood profile`).** `ffbd_tipdate.py` (`--morph-likelihood profile`) replaces each morphology term by the exact log-likelihood of that edge on a grid of about 20 lengths (IQ-TREE, the
other edges at their maximum-likelihood lengths and the gamma shape at its estimate; section `morph_profile`; piecewise linear
between grid points). `--morph-likelihood normal` gives the Normal term.

Curves or Normal term (placed fossils): on 10 simulated data sets (VALIDATION.md, test 10b) the Normal term underestimated the morphological
rate in every set (0.015 to 0.043, true 0.05) and made the deepest nodes too old: the crown of the living species was 4.1 Ma too
old on average and inside the 95% interval in only 6 of 10 sets. With the exact curves the rate is right (about 0.05), the crown
is 1.4 Ma too old on average and inside the interval in 9 of 10, and the mean error over all 278 clades falls from 1.24 to
0.97 Ma (coverage 92% and 91%). On the bears the two terms give nearly the same ages (0.6 and 0.7 Ma from RevBayes).
The curves are taken one edge at a time, with the other edges fixed, so they count shared information somewhat more than once
(a change can sit on either of two neighbouring edges) and the intervals are a little narrow (91% coverage where full
total-evidence FBD gives 97.1% on the same sets). A profile in which the neighbouring edges are re-estimated is open work.

## Implementation

- Default (moving fossils): input sections `morph_free 1` and `morph_mk` (the characters of each taxon, and the number of
  states), written by `scripts/ffbd_tipdate.py`. The tree pruned to the taxa with characters is rebuilt after each move that
  regrafts a fossil; the partial likelihoods are cached per branch. Moves: the standard regraft, fossil-age and
  collapse-expand moves (with the morphology term), `regraft_fossil_clade` (a clade of moving fossils only, drawn
  uniformly, pruned and attached on another branch of its constraint region; Hastings ratio includes the change in the number
  of such clades), `morph_rate`, `morph_mean`, `morph_sigma`, `morph_joint`, `morph_alpha`; with a relaxed morphological clock
  also `morph_sigma_rates` (the variance and the branch rates together) and `morph_aux_rates` (Gibbs draw of the rates of the nodes
  that are not branches of the morphology tree).
- Placed fossils: sections `tip_dating`, `placed`, `dna_tips`, `morph_branches`, `morph_terms`, `left_se`, `morph_left_se`,
  `morph_profile`, `morph_sites` (`morph_mk` with `--morph-likelihood exact`).
- Reference runs: `scripts/te_fbd.Rev` and `scripts/te_fbd.sh` run full total-evidence FBD in RevBayes 1.3.2 on the same
  folder; `scripts/compare_tipdate.py` compares the dated trees (ages of living clades, sampled ancestors, fossil placements).
  Without the tip-dating sections nothing changes: default runs are byte-identical.
- Output: log columns `morph_rate`, `morph_sigma` (relaxed clocks), `morph_alpha`, `lnL_morph`; `--log-fossils` gives each
  fossil's age and sampled-ancestor state.

## Validation

Plain-language summary and figure: README [question 10](README.md#10-does-tip-dating-give-the-ages-of-full-total-evidence-fbd-fossils-with-morphological-characters-as-tips). Settings and numbers: [VALIDATION.md, test 10](VALIDATION.md#10-tip-dating-against-full-total-evidence-fbd).

- **Exact check of moving fossils:** on a tree of 4 living species and one fossil, the posterior probability of each placement of
  the fossil, from TD-fFBD's MCMC, matches the exact value from numerical integration (all within 1.4 standard errors).
- **Groups of fossils:** on a tree of 4 living species and 2 fossils, runs with and without the move of whole clades of fossils
  give the same posterior (the probability that the two fossils form a clade: 0.096 and 0.096).
- **10 simulated data sets** (known ages; the tree of the living species given, as a genomic tree would be): 96.8% of the true
  ages inside TD-fFBD's 95% intervals (RevBayes total-evidence FBD on the same sets: 97.1%), mean error 0.92 Ma (RevBayes 0.92),
  crown of the living species inside the interval in 10 of 10. The TD-fFBD and RevBayes medians are 0.06 Ma apart on average; the
  probability that a fossil sits in its true placement is 0.68 in TD-fFBD and 0.67 in RevBayes, and the most probable placement is the same
  for 144 of 147 fossils. RevBayes reaches an effective sample size of 200 for every clade age in 7 of the 10 sets (TD-fFBD: all
  10); on those 7 the medians are also 0.06 Ma apart, with the same most probable placement for 95 of 98 fossils.
- **Bears** (software check only: their only DNA is cytb, so their tree is not a genomic tree): the 7 clades of living bears are 0.20 Ma from RevBayes with the same fixed tree of
  living species, at most 0.66 Ma; the probability that each fossil sits where the combined tree puts it differs by 0.01 on average
  (at most 0.05, 12 fossils with characters), and the probability that it is a sampled ancestor by 0.01 (at most 0.05, all 14)
  (`validation/tipdate_bears_free_fossils.tsv`).
- **Relaxed morphological clock with moving fossils.** With `--morph-clock igr` or `ln`, a node of the full tree that is not a
  branch of the morphology tree keeps a rate (so that a fossil move can make it a branch), drawn from the clock prior (Gibbs move
  `morph_aux_rates`, and redrawn in the moves of the clock mean and variance); `morph_sigma_rates` changes the variance and the
  branch rates together. Check: with no data on Acanthuriformes (82 living species, 32 fossils), the clock variance follows its
  prior, Exponential(10), mean 0.1: 0.094 and 0.118 (two chains); the lognormal clock, mean 0.33: 0.29 and 0.31; a tree of 4
  living species and 2 fossils: 0.100 and 0.101. Simulations with a lognormal morphological clock and characters for only a
  quarter of the living species: sigma 0.11 to 0.76 (true 0.5), coverage 98.1%, mean error 1.25 Ma, probability of the true
  fossil placement 0.44; RevBayes with the same clock 98.5%, 1.27 Ma, 0.47; same most probable placement for 124 of 143 fossils
  (`validation/tipdate_sim_relaxed_morph_clock.tsv`). RevBayes reaches an effective sample size of 200 for every clade age in 2 of
  these 10 sets.
- **Acanthuriformes** (published data, Santaquiteria et al. 2026; clocks and rate model chosen by fit): 28 of 32 fossils have the same most probable placement as in the published MrBayes trees (the other 4 have a probability below 0.5 there), the 95% intervals overlap for all 79 clades, and TD-fFBD is 1.0 Ma younger on average (crown Acanthurinae 47.6 against 47.3 Ma) (test 10e).

- **Fossil placements, 160 simulated data sets** (20 trees, 314 fossils, 8 settings; lognormal morphological clock; 2 runs per set
  from different random fossil placements; heated chains on the 44 sets where single chains disagreed). The two runs agree on every
  fossil. The placement is the branch of the living tree a fossil attaches to; the "95% set" is the smallest set of placements with 95% of
  the posterior (`validation/tipdate_sim_fossil_places.tsv`).

  | Characters | Living species scored | Cells missing in the fossils | Top placement is the true one | Within 1 node | 95% set holds the true placement |
  |---|---|---|---|---|---|
  | 25 | all | 0% | 53% | 80% | 94% |
  | 80 | all | 0% | 74% | 95% | 98% |
  | 200 | all | 0% | 80% | 97% | 97% |
  | 500 | all | 0% | 87% | 99% | 99% |
  | 200 | all | 50% | 74% | 96% | 97% |
  | 200 | all | 75% | 67% | 88% | 97% |
  | 200 | a quarter | 0% | 58% | 83% | 95% |
  | 200 | a quarter | 75% | 41% | 68% | 97% |

  With few characters, or few living species scored, the best placement is often wrong: report the set of placements and their
  probabilities, not only the best one.

- **Tetraodontiformes, reduced matrix, against RevBayes** (30 living species, 37 fossils; test 10d): the same best placement for 34 of 37
  fossils and within one node for all 37; the ages of the 29 clades of living species differ by 1.20 Ma on average (at most 4.3).

Living species treated as fossils in two real data sets. Counting only the living species with characters,
the 95% sets hold the true placement for all 19 test species in Tetraodontiformes, but for 13 of 18 in Acanthuriformes, where the
characters say little about the placement (the characters alone prefer the true placement in 3 of the 18). Counting every branch of the
living tree, where some species have no characters, they hold it for 14 of 19 and 11 of 18. When the Acanthuriformes test species
could not be direct ancestors (a run in which they could not be sampled ancestors), the counts were 14 and 13 of 18. **With weak characters
TD-fFBD can be too sure of a fossil's placement.** RevBayes does the same: on the same 18 species in a reduced data set (30 living species), the
probability of the true placement is 0.62 in RevBayes and 0.63 in TD-fFBD, and their 95% sets hold it for 15 and 16 of the 18
(Validation 10f). RevBayes from wrong starting placements did not pass the stop rule within its run limit on 4 simulated sets. Tetraodontiformes against Troyer et al. (2022; test 10c), with their
fossil constraints: 19 of 37 fossils have the same most probable placement, the 95% intervals overlap for 70 of 88 clades, and TD-fFBD is 7.0 Ma younger on average (crown 95 against 104 Ma). All 18 clades without overlap are inside Tetraodontidae, Monacanthidae and Diodontidae, where the two analyses put the early fossils in different places.
