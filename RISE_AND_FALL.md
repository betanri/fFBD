# Rise and fall of clades: rate diffusion as a downstream test

fFBD is a **dating** program (see the [README](README.md)): it dates a fixed tree of living species with fossils, and on the way samples where each fossil attaches within the clade the user assigns it to. There, rate diffusion is one more rate model for the tree prior, chosen by fit and tested for what it does to the dates and to where the fossils attach ([README, question 9](README.md#9-does-the-rate-diffusion-model-change-the-dates-or-the-fossil-placements)).

This page is about a different use: after, or alongside, the dating, asking **how speciation, extinction and diversity changed through time**, and whether a clade is rising or declining. That is the question of Quintero et al. (2025). It is hypothesis testing about diversification, downstream of the tree, like a comparative method.

## Contents

- [What can be tested, and what cannot](#what-can-be-tested-and-what-cannot)
- [Two routes: diffusion through time in fFBD, or along each lineage in Tapestree](#two-routes-diffusion-through-time-in-ffbd-or-along-each-lineage-in-tapestree)
- [How to run](#how-to-run)
- [Is it circular to test hypotheses on trees dated with the same model?](#is-it-circular-to-test-hypotheses-on-trees-dated-with-the-same-model)
- [Tests](#tests)
    - [R1. Simulated trends: does fFBD find them?](#r1-simulated-trends-does-ffbd-find-them)
    - [R2. The trees of Quintero et al. (2025): speciation and extinction through time](#r2-the-trees-of-quintero-et-al-2025-speciation-and-extinction-through-time)
    - [R3. The trees of Quintero et al. (2025): rise or decline of diversity](#r3-the-trees-of-quintero-et-al-2025-rise-or-decline-of-diversity)
- [Limits](#limits)
- [How to rerun each test](#how-to-rerun-each-test)
- [References](#references)

## What can be tested, and what cannot

**What Quintero et al. (2025) asked.** Why clades rise and then fall. On 27 clades with many fossils they found that most are in decline or extinct, that rises are driven by speciation and declines by extinction, and that rates do not depend on how many species the clade has. Their explanation is a loss of "fitness" within lineages: each lineage's speciation tends to fall and its extinction to rise as it ages, and the few lineages that resist this keep the clade going.

**With fFBD (rates of the whole clade through time):**

- Did speciation or extinction rise or fall through time? Speciation trends are found reliably; extinction trends are not (test R1).
- Is the clade's diversity rising or declining at present? Expected diversity follows from speciation minus extinction in each interval ([How to run](#how-to-run)). On the trees of Quintero et al. it agreed with their classes in 17 of 21 groups (test R3).
- Did rates change gradually, suddenly, or not at all? Compare constant rates, independent intervals and diffusion by marginal likelihood ([README, Choosing the rate model](README.md#choosing-the-rate-model)).

**Not with fFBD:** the paper's main claim, the loss of fitness within lineages. It needs a rate for every lineage, so that the decline within lineages can be told apart from the spread of the fitter lineages. In fFBD all lineages alive at one time share the same rates. For this, use Tapestree on fFBD's dated trees (next section).

## Two routes: diffusion through time in fFBD, or along each lineage in Tapestree

**What it is not: rates that differ between lineages.** In Quintero et al. (2025) every lineage has its own speciation and extinction rate, inherited at speciation and diffusing along each branch. That model has no formula for its likelihood: the authors' program, Tapestree, simulates the unseen extinct lineages and the rate of every branch, on trees that are already dated. In fFBD all lineages alive at one time share the same rates, which is what keeps the formula and the speed. The two can be combined: date with fFBD, then run Tapestree on the dated trees.

**The two routes, side by side.** Both were run on the same simulated data (test R1, below).

| | Diffusion through time, inside fFBD | Diffusion along each lineage: Tapestree on fFBD's dated trees |
|---|---|---|
| How to run | `--rate-diffusion lambda,mu` | `julia scripts/fbdd_tapestree.jl run1.trees RHO out` (needs Julia and Tapestree) |
| What diffuses | The rates of the whole clade, from one time interval to the next | The rates of every lineage, along every branch |
| Dates | Estimated in the same run as the rates | Taken as given: it runs after the dating, one dated tree at a time |
| Likelihood | The skyline FBD formula | No formula: the unseen lineages and their rates are simulated |
| What it can tell | Whether speciation or extinction rose or fell through time, and how unevenly | The same, and which lineages have the faster rates |
| Run time, 122 living species and 89 fossils | About 40 seconds for 40 million proposals | 6 to 18 minutes per dated tree for 100,000 iterations; the paper used 5.5 million per tree |
| Tested here | Tests R1 to R3 on this page, and README question 9 for the dates | It reads fFBD's trees unchanged; short runs on 6 data sets, not a validation |

## How to run

1. **Run fFBD with rate diffusion** on a fixed grid of shift times, as in the [README](README.md#rate-diffusion-through-time-a-diffusion-parameter-for-speciation-and-extinction):

```
./ffbd run input.txt --prefix run1 --clock gam --rate-shifts grid:9 --shift-window 0,90 --shift-rates lambda,mu --rate-diffusion lambda,mu
```

2. **Trends in speciation and extinction.** The log has the rates of every interval (`speciation_rate[1]` is the youngest), and the drift and diffusion of each rate. A trend is clear when its 95% interval excludes zero.

3. **Rise or decline of diversity.** `scripts/diversity_through_time.py run1.log --shifts 10,20,30,40,50,60,70,80,90` gives the expected diversity through time, scaled to its highest value, and P(decline): the share of posterior samples where diversity at present is below its highest value. The shift times are the ones fFBD prints at the start of the run.

4. **Rates that differ between lineages.** `julia scripts/fbdd_tapestree.jl run1.trees RHO out` runs Tapestree on fFBD's dated trees (needs Julia and Tapestree). Use many posterior trees, not one, and long runs: the paper used 5.5 million iterations per tree.

## Is it circular to test hypotheses on trees dated with the same model?

**Within one fFBD run, no.** The dates, the fossil placements and the rates are estimated together, so the rates through time and the rise or decline of diversity already carry the uncertainty of the dates. This is one model fitted once, not data used twice. The result still depends on the model, so check it against the priors (test R2 used two priors on the drift; the results barely changed) and against the other rate models by marginal likelihood.

**Downstream on dated trees, it can be, a little.** If trees are dated with a rate model and then used as fixed data to test hypotheses about rates (for example with Tapestree, or any diversification method), the tree prior has left some imprint on the dates, and the test can lean towards the model used for dating. How large is that imprint? In the 60 simulated trees of README question 9, the rate model changed node ages by a median of 0.3 to 1.1% of the root age, and at most 2 to 6% (95th percentile); age error was the same for the three rate models (0.042 to 0.052 of the root age). So the imprint is small next to the age error itself when fossils and branch lengths inform the dates, but it is not zero, and it can be larger where the data are weak (young nodes, few fossils, few genes).

**What to do:**

- Test within fFBD where possible: trends, rise or decline, and model choice from the same run.
- For a downstream test, date under each candidate rate model (constant rates, independent intervals, diffusion), and check that the conclusion holds on all of them. If it holds only on trees dated with diffusion, it is not supported.
- Use many posterior trees, never one summary tree.
- Do not take rates from a dating run and test them again on the same trees as if they were new data.

Test R2 and R3 used the paper's own dated trees, held fixed in fFBD, so the circularity question does not arise there.

## Tests

### R1. Simulated trends: does fFBD find them?

**In short.** Trends in speciation, yes; trends in extinction, no. On simulated trees, diffusion found a true fall in speciation in 9 and 13 of 15 trees (independent intervals: 1 and 7), with no false trend on constant-rate trees. A true rise in extinction was found in 0 of 15.

**Recovery study.** `scripts/diffusion_study.py` simulated 60 trees forward, 15 per scenario, with rates that change in 10 intervals of 10 Myr (root 100 Ma, fossil sampling 0.01, half of the living species sampled): 11 to 836 living species (median 122) and 9 to 752 fossils (median 93). No tree-size filter was used. Each tree was fitted three ways on the same 9 shift times, 40 million proposals each: constant rates, independent intervals, and diffusion.

The trend of a rate is the slope of its log on time over the 10 intervals, per Myr, computed for every posterior sample; a trend is detected when its 95% interval excludes zero.

| Scenario | Rate | True trend | Independent intervals: detected | Diffusion: detected | Diffusion: mean estimate | Width of the 95% interval (independent, diffusion) |
|---|---|---|---|---|---|---|
| Constant rates | speciation | 0 | 0 of 15 | 0 of 15 | +0.0022 | 0.033, 0.024 |
| | extinction | 0 | 0 of 15 | 0 of 15 | -0.0037 | 0.053, 0.058 |
| Speciation falls (0.16 to 0.06) | speciation | -0.0107 | 1 of 15 | 9 of 15 | -0.0095 | 0.028, 0.017 |
| | extinction | 0 | 0 of 15 | 0 of 15 | -0.0018 | 0.051, 0.048 |
| Extinction rises (0.02 to 0.09) | speciation | 0 | 0 of 15 | 1 of 15 (a false fall) | -0.0027 | 0.030, 0.019 |
| | extinction | +0.0159 | 0 of 15 | 0 of 15 | +0.0019 | 0.050, 0.048 |
| One sharp shift (0.15 to 0.07 at 50 Ma) | speciation | -0.0115 | 7 of 15 | 13 of 15 | -0.0123 | 0.026, 0.015 |
| | extinction | 0 | 0 of 15 | 0 of 15 | -0.0004 | 0.050, 0.043 |

- **Speciation trends.** Diffusion finds a real trend in speciation far more often than independent intervals (9 against 1, and 13 against 7, of 15 trees), with the same error (0.0026 against 0.0028 per Myr) and a 95% interval about 40% narrower. The 95% interval of the trend held the truth in 117 of 120 cases with diffusion and in 119 of 120 with independent intervals.
- **Extinction trends are not recovered.** A true rise in extinction was detected in 0 of 15 trees by either fit, and estimated at +0.002 to +0.003 per Myr against a true +0.016.
- **Rate levels.** Every fit underestimates the rates in this study, extinction most. On constant-rate trees the constant-rate fit gives speciation 0.065 and extinction 0.023 on average, against a true 0.10 and 0.06 (as in test 4b); the diffusion fit gives 0.057 and 0.014. The 95% interval of an interval's rate holds the truth in 0.61 to 0.79 of cases for speciation and 0.50 to 0.82 for extinction with diffusion; with independent intervals it does in 0.91 to 1.00, but those intervals are close to the prior (95% widths of 2.7 to 4.7 log units, against 1.1 to 1.4 for speciation with diffusion). Simulation-based calibration, where the true values come from the prior, is the test of calibration; this study uses one fixed set of true values.
- **Sigma.** The median estimate of sigma was 0.043 to 0.072 for speciation and 0.058 to 0.066 for extinction, in every scenario, including constant rates: on trees of this size sigma stays near what the prior allows, and it is highest with the sharp shift.

![Rate diffusion through time, recovery](validation/rate_diffusion_recovery.png)

Mean over the trees of the posterior median rate in each 10-Myr interval. Black: the true rate. Orange: independent intervals. Blue: diffusion through time. Grey dashes: constant rates. Green: Tapestree on fFBD's dated trees, on three data sets of each of two scenarios (below).

- **Use the trend, the drift and sigma, not the rate of one interval.** With diffusion the 95% interval of a single interval's rate is too narrow: it held the true value in 61 to 79% of cases for speciation.

**Per-lineage diffusion on the same data (Tapestree).** The model of Quintero et al. (2025), `insane_gbmfbd` in Tapestree 0.4.2 (Julia 1.9), was run with `scripts/fbdd_tapestree.jl` on dated trees from fFBD's constant-rate fit: 6 data sets (3 where speciation falls, 3 where extinction rises; 33 to 122 living species), 3 posterior trees each, 100,000 iterations per tree with 20,000 burn-in, sampling fraction 0.5. Tapestree read fFBD's tree files unchanged (a sampled ancestor is a fossil tip on a zero-length branch). The paper ran 5.5 million iterations per tree, so these runs are a first look, not a validation.

| Data set | Rate | True trend | fFBD diffusion: trend (95% interval) | Tapestree: drift alpha (95% interval) |
|---|---|---|---|---|
| Speciation falls, tree 1 | speciation | -0.0107 | -0.0093 (-0.0181 to +0.0001) | -0.0109 (-0.0204 to -0.0023) |
| | extinction | 0 | -0.0069 (-0.0346 to +0.0158) | +0.0395 (+0.0128 to +0.0901) |
| Speciation falls, tree 2 | speciation | -0.0107 | -0.0017 (-0.0140 to +0.0133) | -0.0182 (-0.0460 to -0.0009) |
| | extinction | 0 | -0.0019 (-0.0306 to +0.0202) | +0.0350 (-0.0036 to +0.1069) |
| Speciation falls, tree 7 | speciation | -0.0107 | -0.0108 (-0.0202 to -0.0007) | -0.0132 (-0.0218 to -0.0023) |
| | extinction | 0 | -0.0080 (-0.0492 to +0.0189) | +0.0412 (+0.0149 to +0.1016) |
| Extinction rises, tree 2 | speciation | 0 | +0.0008 (-0.0086 to +0.0105) | -0.0014 (-0.0159 to +0.0093) |
| | extinction | +0.0159 | +0.0077 (-0.0198 to +0.0295) | +0.0664 (+0.0238 to +0.1117) |
| Extinction rises, tree 9 | speciation | 0 | +0.0032 (-0.0073 to +0.0137) | -0.0016 (-0.0157 to +0.0135) |
| | extinction | +0.0159 | -0.0008 (-0.0354 to +0.0223) | +0.0350 (+0.0120 to +0.0926) |
| Extinction rises, tree 15 | speciation | 0 | -0.0040 (-0.0141 to +0.0068) | -0.0080 (-0.0207 to +0.0048) |
| | extinction | +0.0159 | -0.0015 (-0.0387 to +0.0232) | +0.0685 (+0.0297 to +0.1287) |

- **Speciation.** Tapestree's drift excluded zero in 3 of 3 data sets where speciation falls (fFBD: 1 of 3, and a second by 0.0001), and in 0 of 3 where it is constant (fFBD: 0 of 3). On these data Tapestree found the fall more often.
- **Extinction.** Tapestree's extinction drift was positive in all 6 data sets and excluded zero in 5: the 3 where extinction truly rises, at 2 to 4 times the true slope, and 2 of the 3 where extinction is constant. fFBD detected no extinction trend in any of the 6: it missed the true rises and made no false one. Neither route recovers extinction trends on trees of this size.
- **Sigma.** Tapestree: 0.08 to 0.11 for speciation and 0.14 to 0.21 for extinction. fFBD: 0.04 to 0.11 and 0.06 to 0.07. The two are not the same quantity: one is the spread of rates among lineages, the other the spread of the clade's rate through time.
- **Cost.** 6 to 18 minutes per dated tree for 100,000 iterations on a busy machine, against under a minute for the whole fFBD fit of 40 million proposals.

**Limits of test R1.** The shift times are fixed; diffusion with estimated shift times is not implemented. All lineages share the rates at any one time. The recovery study has 15 trees per scenario and one fixed set of true values per scenario. Tapestree was run far shorter than in its paper and was not validated here.

### R2. The trees of Quintero et al. (2025): speciation and extinction through time

**In short.** For speciation, fFBD's trends on the paper's trees mostly agree with the paper's: the same direction in 13 of 21 groups, never the opposite. For extinction they do not agree.

"Change" compares the rate at the youngest time with the rate at the oldest: a rise, a fall, or flat.

| | Speciation | Extinction |
|---|---|---|
| Same direction as the paper | 13 of 21 groups | 12 of 21 groups |
| Opposite direction | 0 | 2 |
| Agreement in the size of the change across groups (rank correlation: 1 is perfect, 0 is none) | 0.63 | 0.10 |
| Groups where fFBD's change is clear (95% interval away from zero) | 6 | 7 |
| ... of those, same sign as the paper | 5 | 7 |
| Present-day rate: agreement across groups (rank correlation) | 0.86 | 0.86 |
| Present-day rate: fFBD against the paper (median) | 1.4 times higher | 1.9 times higher |

- **Speciation trends mostly agree.** The one clear disagreement is horses (Equinae): fFBD finds a clear rise, the paper a flat to falling rate.
- **Extinction trends do not agree.** Where fFBD finds a clear change (7 groups, all rises), the paper's change is also upward. In the other 14 groups fFBD's interval is too wide to say anything, and its best guess does not follow the paper's. The paper has extinction rising towards the present in 18 of the 21 groups.
- **fFBD's rates are higher,** most in groups with many fossils and few living species (tuataras, elephants, crocodiles, horses). The paper also uses extra fossil occurrences in each geological epoch, and fFBD only the fossils in the tree; that may explain part of the difference.
- **The prior matters little.** With a wide prior on the drift, as in the paper, the numbers are nearly the same (13 of 21 for both rates; correlations 0.61 and 0.15).
- **The paper's drift itself is not compared.** Its drift is that of each lineage's own rate, and fFBD has no such parameter. In the paper itself the two differ: the per-lineage drift of speciation is negative in most groups, while the average over lineages rises in many.

![Rate diffusion on the trees of Quintero et al. (2025): change in fFBD against change in the paper](validation/rate_diffusion_vs_paper.png)

Each point is one of the 21 groups. Horizontal: how much the rate changed from the oldest to the youngest time in the paper. Vertical: the same in fFBD, with its 95% interval. Points on the dashed line agree exactly; points above 0 on both axes rose in both. Filled points are groups where fFBD's change is clear. Speciation (left) follows the line; extinction (right) does not.

**Details.**

*Data: no DNA. The dated trees of the paper, held fixed.* Does fFBD's rate diffusion, on the same trees, give the rates through time that the paper reports? Script: `scripts/fbdd_paper_study.py`. Results: `validation/rate_diffusion_vs_paper.tsv` (default prior) and `rate_diffusion_vs_paper_wide.tsv`.

**The paper.** Quintero et al. (2025) fitted a model where every lineage has its own speciation and extinction rate (Tapestree, `insane_gbmfbd`) to 27 groups, each as a set of dated trees with fossils. Their archive (doi 10.5281/zenodo.15535408) holds the trees and the run scripts, not the results.

**Groups.** 21 of the 27. Five groups have no living species (brontotheres, non-avian dinosaurs, eurypterids, pterosaurs, therocephalians): fFBD needs at least one. Lungfishes were not run.

**Trees.** The first 10 trees of each group; crocodiles have 6 and sloths 1, which is all the archive holds. `fbdd_paper_study.py convert` writes each tree as an fFBD input:

- The tree and its ages are the starting tree. A fossil that the paper's tree has as a sampled ancestor is a fossil tip on a zero-length branch.
- Tips the authors' scripts treat as fossils are fossils; the sampling fraction of living species is the one in their scripts.
- Fossil ages are fixed (a window of 2e-6 Myr). A fossil the authors place at the present gets an age of 0.0001 Myr.
- Every clade of the tree that holds a fossil is a constraint. Where a fossil hangs directly from the root, the model is conditioned on the origin, placed just above the root; otherwise on the root.

**Runs.** No molecular data (`--mode control`) and every tree move off (`--no-moves node_slide,fossil_age,regraft_local,regraft_global,collapse_expand,root_slide,origin_slide,regraft_clade`), so the tree stays as given and only the rates are sampled. 10 intervals: 9 shift times equally spaced from the present to 0.9 of the root age (`--rate-shifts grid:9 --shift-window 0,0.9H --shift-rates lambda,mu,psi --rate-diffusion lambda,mu`). 4 million proposals, the first 10% discarded. Two seeds, and two priors: fFBD's default, and a wide one with drift ~ Normal(0, sd 1) as in the paper (`--diffusion-prior sqrt(0.9H),1`). 197 trees, 788 runs; all finished, none with invalid values. The samples of all trees and both seeds of a group are pooled.

**What is compared.** The paper's supplementary figures 5 to 29 show, for each group, the average speciation and extinction rate over all lineages alive at each time. These curves were read by eye at three times, oldest, middle and present (`validation/rate_diffusion_paper_read_by_eye.tsv`). The change of a rate is ln(rate in the youngest interval / rate in the oldest interval), computed for every posterior sample in fFBD and from the two end values in the paper. A change above +0.3 is a rise, below -0.3 a fall, and flat in between.

The paper's drift (alpha) is not compared. It is the drift of each lineage's own rate; fFBD's drift is that of the clade's rate. In the paper the two differ: the per-lineage drift of speciation is negative in most groups, while the average over lineages rises in many.

| Default prior | Speciation | Extinction |
|---|---|---|
| Same direction as the paper | 13 of 21 | 12 of 21 |
| Opposite direction | 0 | 2 |
| Rank correlation of the change across groups | 0.63 | 0.10 |
| Groups where fFBD's 95% interval of the change excludes zero | 6 | 7 |
| ... of those, same sign as the paper | 5 | 7 |
| Paper's change inside fFBD's 95% interval | 15 of 21 | 10 of 21 |
| Present-day rate: rank correlation across groups | 0.86 | 0.86 |
| Present-day rate: fFBD / paper, median | 1.40 | 1.93 |

| Wide prior | Speciation | Extinction |
|---|---|---|
| Same direction as the paper | 13 of 21 | 13 of 21 |
| Opposite direction | 0 | 5 |
| Rank correlation of the change across groups | 0.61 | 0.15 |
| Groups where fFBD's 95% interval of the change excludes zero | 7 | 7 |
| ... of those, same sign as the paper | 6 | 7 |
| Paper's change inside fFBD's 95% interval | 17 of 21 | 11 of 21 |
| Present-day rate: rank correlation across groups | 0.85 | 0.89 |
| Present-day rate: fFBD / paper, median | 1.41 | 1.92 |

Per group, default prior. Living species and fossils are those of the first tree. "Same" is yes when both are a rise, both a fall or both flat; "opposite" when one rises and the other falls.

| Group | Trees | Living | Fossils | Speciation change, fFBD (95% interval) | Paper | Same | Extinction change, fFBD (95% interval) | Paper | Same |
|---|---|---|---|---|---|---|---|---|---|
| acanthuridae | 10 | 72 | 25 | -0.22 (-1.02 to +1.03) | +0.00 | yes | -0.35 (-3.16 to +1.99) | +1.04 | opposite |
| caninae | 10 | 36 | 42 | +1.05 (+0.14 to +2.33) | +1.58 | yes | +1.52 (+0.51 to +3.00) | +0.51 | yes |
| centrarchidae | 10 | 40 | 19 | +0.04 (-0.92 to +1.12) | -0.20 | yes | -0.40 (-3.22 to +1.73) | -2.08 | yes |
| cetacea | 10 | 89 | 405 | -0.50 (-1.07 to +0.22) | -0.19 | no | +0.23 (-0.43 to +1.35) | +1.65 | no |
| crocodylomorpha | 6 | 14 | 128 | -0.16 (-0.88 to +0.56) | -0.30 | no | +0.22 (-0.55 to +1.01) | +0.39 | no |
| equinae | 10 | 8 | 130 | +1.39 (+0.71 to +2.09) | -0.26 | no | +2.01 (+1.31 to +2.98) | +0.20 | no |
| folivora | 1 | 2 | 62 | +0.44 (-0.37 to +1.35) | -0.10 | no | +1.48 (+0.37 to +2.92) | +3.61 | yes |
| hominini | 10 | 1 | 22 | +1.96 (+0.60 to +3.46) | +0.88 | yes | +3.45 (+2.07 to +5.38) | +3.00 | yes |
| juglandaceae | 10 | 47 | 130 | -0.40 (-1.35 to +0.80) | +0.15 | no | +0.80 (-0.44 to +2.67) | +2.14 | yes |
| mauritiinae | 10 | 9 | 9 | -0.61 (-2.02 to +0.66) | +0.00 | no | -0.53 (-3.80 to +1.44) | +3.00 | opposite |
| pinnipedia | 10 | 36 | 89 | -0.43 (-1.18 to +0.34) | -0.92 | yes | +1.01 (+0.14 to +2.21) | +1.32 | yes |
| platyrrhines | 10 | 87 | 34 | +0.86 (+0.02 to +2.03) | +1.81 | yes | +0.65 (-1.08 to +2.57) | +0.47 | yes |
| proboscidea | 10 | 3 | 182 | +1.99 (+1.29 to +2.79) | +0.45 | yes | +2.26 (+1.54 to +3.12) | +1.16 | yes |
| ruminantia | 10 | 213 | 1064 | +0.54 (+0.12 to +0.97) | +0.28 | no | +1.99 (+1.16 to +3.19) | +4.21 | yes |
| siganidae | 10 | 24 | 10 | +0.83 (-0.13 to +1.90) | +1.98 | yes | +0.57 (-1.62 to +2.46) | +2.64 | yes |
| spheniscidae | 10 | 19 | 36 | +0.73 (-0.20 to +1.85) | +2.33 | yes | +0.65 (-0.62 to +2.08) | +1.18 | yes |
| sphenodontidae | 10 | 1 | 34 | -1.37 (-3.57 to +0.02) | -3.69 | yes | -0.22 (-1.63 to +1.06) | +1.61 | no |
| sthenurinae | 10 | 28 | 6 | -0.62 (-2.21 to +0.84) | -0.77 | yes | +0.08 (-1.82 to +2.08) | -0.69 | no |
| testudinata | 10 | 327 | 448 | +0.34 (-0.26 to +0.96) | +1.90 | yes | +0.47 (-0.19 to +1.16) | +2.56 | yes |
| tetraodontiformes | 10 | 187 | 52 | +0.22 (-0.52 to +1.12) | +1.04 | no | -0.06 (-2.33 to +2.21) | +4.50 | no |
| zoarcoidei | 10 | 222 | 9 | +0.20 (-0.46 to +0.98) | -0.04 | yes | -0.06 (-2.64 to +1.95) | +1.39 | no |

- **Speciation.** No group goes the opposite way. The 8 groups that differ are flat in one analysis and rising or falling in the other. One of them is a clear disagreement: horses (equinae), where fFBD's rise excludes zero and the paper's rate is flat to falling. In whales (cetacea) fFBD has a fall and the paper a hump.
- **Extinction.** fFBD's change excludes zero in 7 groups, all rises, and the paper's change is positive in all 7. In the other 14 groups fFBD's 95% interval is 1.3 to 5.2 log units wide and its median does not follow the paper. The paper has extinction rising in 18 of the 21 groups. This matches test R1, where true rises in extinction were not detected.
- **Rate levels.** fFBD's present-day rates rank the groups as the paper's do (0.86) but are higher, most in groups with many fossils and few living species (tuataras, elephants, crocodiles, horses). The paper's model also takes extra fossil occurrences per geological epoch, which fFBD did not get, and it has one fossil sampling rate per epoch where fFBD has one per interval.
- **First tree only.** With the first tree of each group alone the result is the same: 14 and 12 of 21, correlations 0.64 and 0.14.

![Speciation through time, fFBD and the paper](validation/rate_diffusion_vs_paper_speciation.png)

![Extinction through time, fFBD and the paper](validation/rate_diffusion_vs_paper_extinction.png)

Rates through time in each group. Line and band: fFBD's median and 95% interval in each of the 10 intervals, all trees pooled; the time axis uses the mean root age of the trees, and the interval edges are at 0.1, 0.2, ..., 0.9 of it. Circles: the paper's average over lineages, read by eye at three times.

**Limits of this test.**

- **Read by eye.** The paper's values come from its figures, at three times, and are approximate. Its own program was not rerun at full length here (5.5 million iterations per tree in the paper).
- **Not the truth.** The paper's rates are estimates. This test shows agreement between two methods on the same trees, not which is right.
- **Different models.** Per-lineage rates, fossil sampling per geological epoch and extra fossil occurrences in the paper; clade-wide rates per interval and fossil sampling per interval in fFBD.
- **Fixed trees.** fFBD did not date these trees; the test is of the rate model only.

### R3. The trees of Quintero et al. (2025): rise or decline of diversity

**In short.** fFBD says whether a group's diversity is rising or declining in the same way as the paper in 17 of 21 groups. All 9 groups whose diversity fell by 20% or more in the paper decline in fFBD, each with probability 0.98 or more.

**How it was tested.** The same 788 runs as test R2. For every posterior sample, the expected diversity through time was computed from speciation minus extinction in each interval (`scripts/diversity_through_time.py`), from the root or origin to the present, and scaled to its highest value. A group is in decline when diversity at present is below its highest value in more than half of the samples. The paper's classes and the ratio of present to highest diversity of its median curve were **read by eye** from its Extended Data Fig. 5 (`validation/rate_diffusion_paper_diversity_read_by_eye.tsv`). The paper calls a group "on the rise" when its diversity is highest at present and "in decline" when it was higher in the past.

| | Default prior | Wide prior |
|---|---|---|
| Same class as the paper | 17 of 21 | 17 of 21 |
| Paper "in decline", fFBD decline | 11 of 14 | 12 of 14 |
| Paper "on the rise", fFBD rise | 6 of 7 | 5 of 7 |
| Present / highest diversity, rank correlation | 0.85 | 0.87 |

Per group, default prior (`validation/rate_diffusion_diversity_vs_paper.tsv`):

| Group | Paper | Paper: present / highest | fFBD | fFBD: present / highest (median) | fFBD: P(decline) |
|---|---|---|---|---|---|
| sphenodontidae | decline | 0.05 | decline | 0.01 | 0.99 |
| proboscidea | decline | 0.20 | decline | 0.14 | 1.00 |
| crocodylomorpha | decline | 0.40 | decline | 0.08 | 1.00 |
| pinnipedia | decline | 0.45 | decline | 0.35 | 1.00 |
| folivora | decline | 0.55 | decline | 0.42 | 0.98 |
| hominini | decline | 0.60 | decline | 0.09 | 1.00 |
| ruminantia | decline | 0.60 | decline | 0.14 | 1.00 |
| equinae | decline | 0.65 | decline | 0.11 | 1.00 |
| cetacea | decline | 0.80 | decline | 0.38 | 1.00 |
| juglandaceae | decline | 0.90 | decline | 0.66 | 0.97 |
| mauritiinae | decline | 0.90 | rise | 1.00 | 0.49 |
| caninae | decline | 0.98 | decline | 0.69 | 0.86 |
| centrarchidae | decline | 0.98 | rise | 1.00 | 0.00 |
| sthenurinae | decline | 0.98 | rise | 1.00 | 0.39 |
| acanthuridae | rise | 1.00 | rise | 1.00 | 0.49 |
| platyrrhines | rise | 1.00 | rise | 1.00 | 0.02 |
| siganidae | rise | 1.00 | rise | 1.00 | 0.18 |
| spheniscidae | rise | 1.00 | rise | 1.00 | 0.36 |
| testudinata | rise | 1.00 | decline | 0.51 | 0.99 |
| tetraodontiformes | rise | 1.00 | rise | 1.00 | 0.11 |
| zoarcoidei | rise | 1.00 | rise | 1.00 | 0.00 |

- **Strong declines agree.** Tuataras, elephants, crocodiles, seals, sloths, hominins, ruminants, horses and whales all lost 20% or more of their diversity in the paper, and all decline in fFBD with probability 0.98 or more.
- **fFBD's declines are deeper.** Hominins, horses, ruminants and crocodiles end at about 0.1 of their highest diversity in fFBD, against 0.4 to 0.65 in the paper. fFBD's present-day extinction is higher than the paper's (test R2).
- **Disagreements.** Turtles: fFBD finds a decline to half the peak (probability 0.99), the paper a rise. Sunfishes (centrarchidae) and short-faced kangaroos (sthenurinae): the paper calls them in decline only because its peak falls just before the present; fFBD finds a rise. Mauritia palms (mauritiinae): a coin flip in fFBD. Surgeonfishes (acanthuridae): a coin flip with the wide prior.
- **Why it works although extinction trends do not.** A decline needs extinction above speciation near the present. fFBD estimates that difference better than the trend of extinction across the whole history.

**Limits of test R3.** The paper's classes and ratios were read by eye. fFBD's diversity is the expected diversity from rates of the whole clade; the paper's comes from simulated complete trees with rates for every lineage.

## Limits

- **Extinction.** Trends in extinction were not recovered in simulations (test R1). A clear extinction trend can be reported; a missing one says nothing.
- **Clade-wide rates.** fFBD cannot test the loss of fitness within lineages, or species selection. Use Tapestree on fFBD's dated trees.
- **Fixed shift times.** Diffusion works on a fixed grid of shift times.
- **The comparison with Quintero et al. (2025)** used values read by eye from their figures, and their trees held fixed; fFBD did not date them.

## How to rerun each test

Scripts are in `scripts/` and result files in `validation/`.

| Test | Script | Result file |
|---|---|---|
| R1 | `diffusion_study.py`, `fbdd_tapestree.jl` (needs Julia and Tapestree) | `rate_diffusion_checks.txt`, `rate_diffusion_recovery.png` |
| R2 | `fbdd_paper_study.py` (needs the archive of Quintero et al. 2025, doi 10.5281/zenodo.15535408) | `rate_diffusion_vs_paper.tsv`, `rate_diffusion_vs_paper_wide.tsv`, `rate_diffusion_paper_read_by_eye.tsv`, `rate_diffusion_vs_paper.png`, `rate_diffusion_vs_paper_speciation.png`, `rate_diffusion_vs_paper_extinction.png` |
| R3 | `fbdd_paper_study.py summary`, `diversity_through_time.py` | `rate_diffusion_diversity_vs_paper.tsv`, `rate_diffusion_diversity_vs_paper_wide.tsv`, `rate_diffusion_paper_diversity_read_by_eye.tsv` |

## References

- Quintero I, Andréoletti J, Silvestro D, Morlon H (2025). Loss of macroevolutionary species fitness explains the rise and fall of clades. *Nature Ecology & Evolution* 9: 2346-2357. Data and scripts: doi 10.5281/zenodo.15535408.
- Tapestree: https://github.com/ignacioq/Tapestree.jl
