# How we know fFBD works

fFBD is new code, and it replaces the DNA with a phylogram. Both need to earn trust. This page explains the validation in plain language, as seven questions. For each one: why it matters, how it was tested, and the answer.

- The settings, numbers and result files of every test are in [validation/README.md](validation/README.md), with the same test numbers as here.
- The validation follows the standard recipe for Bayesian software (Cook et al. 2006; Talts et al. 2018; Mendes et al. 2025) and for FBD simulation studies (Heath et al. 2014; Barido-Sottani et al. 2019).

## Contents

- [Short answers](#short-answers)
- [Where the likelihood comes from](#where-the-likelihood-comes-from)
- [Three kinds of data](#three-kinds-of-data)
- [1. Does fFBD compute the FBD probability correctly?](#1-does-ffbd-compute-the-fbd-probability-correctly)
- [2. When the true answer is known, does it find it?](#2-when-the-true-answer-is-known-does-it-find-it)
- [3. Does an independent program give the same answer?](#3-does-an-independent-program-give-the-same-answer)
- [4. Does the phylogram shortcut give the same dates as the DNA?](#4-does-the-phylogram-shortcut-give-the-same-dates-as-the-dna)
- [5. What changes the dates more than the shortcut does?](#5-what-changes-the-dates-more-than-the-shortcut-does)
- [6. Does it work on large trees?](#6-does-it-work-on-large-trees)
- [7. Does using every fossil give better dates than node dating?](#7-does-using-every-fossil-give-better-dates-than-node-dating)
- [What the validation shows, and what it does not](#what-the-validation-shows-and-what-it-does-not)
- [Why fFBD may do better than full-DNA FBD on real data](#why-ffbd-may-do-better-than-full-dna-fbd-on-real-data)
- [Reproducing the tests](#reproducing-the-tests)
- [References](#references)

## Short answers

| # | Question | Answer |
|---|---|---|
| 1 | Does fFBD compute the FBD probability correctly? | **Yes.** Every term matches RevBayes to within 4e-9 (rounding error). |
| 2 | When the true answer is known, does it find it? | **Yes.** Simulations with known truth pass on trees of 2 to 8,056 living species. |
| 3 | Does an independent program give the same answer? | **Yes.** MrBayes agrees within 0.5%. RevBayes 1.3.2 differs because of one move; with that move off, it agrees too. |
| 4 | Does the phylogram shortcut give the same dates as the DNA? | **Yes, under the same model.** The differences are as small as those between DNA chains of the same analysis. |
| 5 | What changes the dates more than the shortcut does? | **The genes behind the branch lengths, and the clock model.** The sampling fraction matters less. |
| 6 | Does it work on large trees? | **Yes.** Chains converge at 2,424 species, and speed does not drop with tree size. |
| 7 | Does using every fossil give better dates than node dating? | **Yes, on simulated trees.** fFBD had the lowest error in every test. Its lead over the best of seven node-dating methods grew from 1.5 to 1.8 times (few fossils) to 2.6 to 3.5 times (many fossils). |

## Where the likelihood comes from

fFBD does not call RevBayes, BEAST2 or MrBayes. Its likelihood is a new C++ implementation (`ffbd.cpp`), written with the help of an AI coding assistant (Claude, Anthropic), of published equations:

- **FBD density.** The FBD process with sampled ancestors and a sampling fraction of living species: Stadler (2010, Theorem 1), Gavryushkina et al. (2014) and Heath et al. (2014). The functions E(t) (probability that a lineage leaves no sampled descendant) and D(t) (probability density of the observed subtree along a lineage) use the same closed forms as RevBayes `dnBDSTP` (Höhna et al. 2016). This is the `FBD` structure in `ffbd.cpp`.
- **Skyline FBD.** Piecewise-constant rates between shift times, with E and D continuous at each shift: Stadler et al. (2013) and Gavryushkina et al. (2014). This is the `SkyFBD` structure.
- **The rest of the model.** Fossil ages are uniform in their windows. Branch lengths are Normal(rate x time, standard error). The clock priors are standard densities.

**How it was checked.** The math was checked directly, not only by whether final dates agree:

1. **Against an independent implementation, term by term.** On fixed trees and parameter values, each term was compared with RevBayes 1.3.2: tree density, root prior, rate priors, branch-length terms and fossil windows.
    - Constant rates: 89 states, largest difference 4e-9 (test 1).
    - Rate shifts: 1,012 states of 4 to 2,772 tips, largest difference 2e-9 (test 1b).
    - Clock priors: densities match scipy to rounding error (test 5c).
2. **Against exact answers that do not depend on any program.**
    - An analytic 3-species prior (test 2c).
    - Exact numerical integration over estimated shift times (test 1c).
    - A 50-digit evaluation of the cases where fFBD and RevBayes disagree, when a shift time equals a node age; it agrees with fFBD (test 1b).
3. **Sampling, by simulation-based calibration.** The data were simulated by a separate program, `ffbd_sim`, on trees of 2 to 8,056 living species, with and without shifts (tests 2a, 2b, 2d, 2e).
4. **Against MrBayes,** an independent program, on the same prior (test 3a).

**Not yet done:** a line-by-line review of the code against each equation, by someone who did not write it. Exact agreement with RevBayes over more than 1,100 states makes an error in the math unlikely. It cannot rule out an error that fFBD shares with RevBayes's formulation; the exact checks in point 2 rule that out only for the cases they cover.

## Three kinds of data

fFBD's data are a **phylogram** estimated from the DNA: the branch lengths of the fixed tree of living species, in substitutions per site, each with a standard error ([how they are made](MANUAL.md#branch-lengths-and-their-standard-errors)). The dating works from these numbers, not from the alignment's sites. Each test is labeled by what it uses:

- **No data**: fossils and priors only. This isolates the tree and fossil part of the model, where programs differ most.
- **Phylogram**: branch lengths and standard errors, estimated from DNA or simulated.
- **DNA**: the full alignment, analyzed by RevBayes or MrBayes as the reference. fFBD then gets a phylogram estimated from that same DNA.

The real test clades are Gobiaria (24 living species, 10 fossils) and Protacanthopterygii (22 living species, 14 fossils), each with 23 genes (16,107 sites), plus catfishes (713 living species, 94 fossils) and the RevBayes bear tutorial.

## 1. Does fFBD compute the FBD probability correctly?

**Why it matters.** Every result rests on the probability of a dated tree given the fossils and branch lengths. A small error there biases everything.

**How it was tested.** *No data and phylogram.* Fixed trees and parameter values were scored by fFBD and by RevBayes, the established FBD program, term by term: tree density, root prior, rate priors, branch-length terms and fossil windows. 89 states on 4 data sets.

**Answer.** The totals match to within 4e-9, which is rounding error (test 1). With rate shifts the density matches RevBayes too (test 1b). With estimated shift times, the posterior of the times and the marginal likelihood match exact numerical integration (test 1c).

## 2. When the true answer is known, does it find it?

**Why it matters.** Correct probabilities are not enough; the sampler also has to explore them correctly. Bugs in proposals or bookkeeping show up only here.

**How it was tested.** *No data, and simulated phylograms.* Hundreds of data sets were simulated from the model with known true values, using separate simulation code. If the sampler is correct, the true value falls at a random position among the posterior samples, so its rank is uniform. This is simulation-based calibration (SBC).

- **2a.** Small trees, 500 replicates in each of 3 settings, 13 quantities.
- **2b.** Realistic trees, 500 replicates of 2 to 8,056 living species and up to 15,838 fossils, 9 quantities.
- **2c.** A 3-species case with an exact answer.
- **2d.** Rate shifts: simulation-based calibration with estimated shift times (6 settings, 1,000 replicates each), and recovery of the number of shifts by marginal likelihood on 90 simulated trees. Repeated with the new shift-time moves.
- **2e.** Heated chains: simulation-based calibration (4 settings, 1,000 replicates each, then 2,000 more in each of the 2 settings with the most failures), and heated against plain chains on one data set (20 runs each).

**Answer.** All passed. In 4 of the first 9 heated-chain runs one quantity fell below the threshold; a larger repeat with new seeds and the direct comparison with plain chains found no difference ([validation/README.md](validation/README.md), test 2e). Testing found and fixed two bugs along the way (a cached rate sum and a checkpoint restart), and all tests were rerun after the fixes.

## 3. Does an independent program give the same answer?

**Why it matters.** Two programs written from the same equations can still share a mistake in the way they move through tree space. Agreement between independent code is strong evidence.

**How it was tested.** *No data.* fFBD, MrBayes 3.2.7 and RevBayes 1.3.2 got the same fixed tree of living species, the same fossils with age windows, and the same fixed speciation, extinction, fossil sampling and root age (test 3a). With no data, all three should give the same node ages and the same number of sampled ancestors, meaning fossils that sit directly on a branch rather than on a side branch. Test 3b reran RevBayes with one move switched off.

**Answer.** fFBD and MrBayes agree (node ages within 0.4 to 0.6%, the same number of sampled ancestors). RevBayes finds about one extra sampled ancestor and makes young nodes up to a third older. The likely cause is the RevBayes move `mvCollapseExpandFossilBranch`, which is not reversible when fossils have age ranges (details in [validation/README.md](validation/README.md), test 3a). With it off, RevBayes agrees with fFBD within 0.4% (test 3b). The RevBayes developers have not yet confirmed this. BEAST2 was not used, because it cannot hold the tree of living species fixed while fossils move.

![fFBD, MrBayes and RevBayes on the same prior](validation/three_programs_no_data.png)

*Test 3a.* Each dot is a node. Top: how far each program is from MrBayes, in %. Blue (fFBD) sits on zero; orange (RevBayes) sits above it, mostly on young nodes. Bottom: the number of sampled ancestors per tree. fFBD and MrBayes match; RevBayes is shifted by about one.

## 4. Does the phylogram shortcut give the same dates as the DNA?

**Why it matters.** This is the question that matters most in practice. The shortcut is what makes fFBD fast, so it must not change the answer.

**How it was tested.**

- **4a. Same DNA, same model.** *DNA vs phylogram.* RevBayes ran full-DNA FBD on the 23 genes of each test clade (6 chains of 22 to 25 hours each, with the move from test 3 removed). fFBD got the phylogram estimated from the same 23 genes, with the same fossils, priors and clock.
- **4b. Simulated DNA, known true ages.** *Phylogram from simulated DNA.* 100 simulated trees of 30 to 120 species, with DNA simulated on them, analyzed exactly as for real clades.
- **4c. Catfishes.** *DNA vs phylogram.* An earlier full-DNA analysis of 713 species. It is not like for like, because it used another clock and the RevBayes move from test 3.

**Answer.**

- **4a.** The ages agree to 1.3 and 1.8% at the median, which is no more than the DNA chains differ from each other (1.5 and 3.2%). Roots agree to 0.1 Myr.
- **4b.** The true ages fall inside the 95% interval 91% of the time with the shortcut, against 93% with exact branch lengths. Nodes under 5 Ma come out about 1 Myr too old with or without the shortcut, so that bias comes from the model and priors.
- **4c.** The ages are close (r = 0.994), but not identical.

![Node ages, full-DNA FBD against fFBD](validation/node_ages_full_vs_fast.png)

*Tests 4a and 4c.* Each dot is a node. Horizontal: its age from full-DNA FBD. Vertical: its age from fFBD. On the diagonal means the same age.

## 5. What changes the dates more than the shortcut does?

**Why it matters.** If the shortcut is not the weak link, users should know what is.

**How it was tested.**

- **5a. Which genes.** *DNA vs several phylograms.* Everything stayed the same except the phylogram given to fFBD: one from the same 23 genes, one from all genes (about 1,100 genes, 580,000 sites), and one from a genome-scale phylogram of a larger tree, pruned to the clade.
- **5b. Which clock, by a second DNA program.** *DNA vs phylogram.* MrBayes ran full-DNA FBD on the same 23 genes. MrBayes cannot run the clock that fFBD and RevBayes use (one exponential rate per branch), so it used independent gamma rates (IGR).
- **5c. Which clock fits best.** Clocks are compared by marginal likelihood, which measures how well each model predicts the data while penalizing extra flexibility (stepping-stone sampling; Xie et al. 2011). There are two complementary fits:
    - *DNA.* RevBayes on the 23 genes of the two test clades, with six clocks: strict, exponential (the clock used in tests 1 to 5b), lognormal, gamma, IGR and autocorrelated lognormal. Node ages are either fixed at the DNA estimates or estimated with fossil minimum ages.
    - *Phylogram.* fFBD itself (`--ss`) on the 1,184-species phylogram used for dating, with all five fFBD clocks.

    With full-DNA FBD, this kind of clock fitting is practical only on small clades (see "Why fFBD may do better" below); fFBD can do it on the full tree being dated. Three of the clocks (gamma, IGR, autocorrelated lognormal) and the stepping-stone code are new, so they first passed the same kinds of checks as questions 1 and 2:
    - their prior densities match an independent implementation (scipy) to rounding error;
    - with no data they recover their priors exactly;
    - on a small example, the stepping-stone estimate matches a brute-force average of the likelihood over 500,000 prior draws within Monte Carlo error;
    - with the exponential clock, the program gives byte-identical output to the previous version.
- **5d. Sampling fraction.** *Phylogram.* fFBD fixes rho, the fraction of living species in the tree. A 1,184-species phylogram (pruned from a genome-scale phylogram of a larger tree) with 1,588 fossils was dated at rho = 3.25, 10, 15, 25 and 50%.
- **5e. More genes, known truth.** *Phylograms from simulated DNA.* Gene sets were simulated on the 100 trees of test 4b. The genes differ the way real genes do: each has its own rate, base composition and rate variation, and a few are fast, mitochondrial-like genes. There are two sets: 23 genes (about 18,000 sites), and 1,000 genes (about 500,000 sites) that include the 23. Each set was analyzed like the real clades: concatenated, with ML branch lengths on the true tree.
- **5f. Partitioned branch lengths, known truth.** *Phylograms from simulated DNA.* The same trees, with genes that also differ by codon position. Branch lengths were fitted with one model for all sites, by gene, by codon position, by gene x codon position, and with a ModelFinder-merged scheme.

**Answer.**

- **5a. The genes matter.** The 23-gene phylogram reproduces the 23-gene DNA analysis (1.0 and 1.5% at the median). Phylograms from all genes make nodes 2.5 to 3.8 Myr younger on average, still inside the DNA 95% intervals. How the standard errors were computed makes no difference.
- **5b. The clock can matter.** On Gobiaria, MrBayes agrees with both RevBayes and fFBD (about 3%). On Protacanthopterygii, the two DNA programs disagree: MrBayes puts the inner nodes about 10 Myr younger, with intervals twice as wide, while fFBD stays with RevBayes, whose clock it shares.
- **5c. Gamma or lognormal, not exponential.** The table gives each clock's log marginal likelihood minus that of the best clock in its column (0 = best; more negative = worse fit; a gap above about 5 log units is strong evidence). DNA columns use ages fixed at the DNA estimates, mean of 2 replicates.

    | Clock | DNA, Gobiaria | DNA, Protacanthopterygii | Phylogram, 1,184 species |
    |---|---|---|---|
    | Gamma | -1.4 | -1.6 | **0** (two seeds: 5,746 and 5,761) |
    | Lognormal | **0** | **0** | -5.3 |
    | Autocorrelated lognormal | -14.9 | -2.7 | -42 |
    | Exponential | -8.7 | -12.2 | -147 |
    | IGR | -27.3 | -35.5 | -464 |
    | Strict | -740 | -523 | not in fFBD |

    - **The top two.** Gamma and lognormal lead in every column, within about 5 log units of each other, which is about the gap between the two gamma seeds. The data cannot tell them apart.
    - **The rest.** Exponential, the clock used in tests 1 to 5b, is clearly worse everywhere, decisively on the large phylogram. IGR, the MrBayes clock of test 5b, fits worst of the relaxed clocks. A strict clock is far behind.
    - **Choice.** The final dates use gamma, with lognormal as a check.
    - **Run time.** Each phylogram fit took 2.5 to 3.8 hours on one core. A DNA fit of a single clock on 22 to 24 species took 1.5 to 10 hours on 8 cores in RevBayes.
    - **Cross-check.** With node ages fixed at the MrBayes estimates, or estimated under fossil minimum ages, the relaxed clocks again beat exponential and strict. There the autocorrelated clock leads for Protacanthopterygii, with lognormal 2.5 to 5 log units behind.
- **5d. Rho matters less.** Raising rho from 3.25 to 50% makes crown ages younger: under 1% at the root (held by its prior) and up to 8% on younger crowns. At rho = 10%, no crown moves more than 2%.
- **5e. More genes are more accurate, modestly.** With 1,000 genes, node ages are closer to the truth on 63% of nodes. The median error drops from 3.55 to 3.39 Myr (3.13 with perfect branch lengths), and 95% coverage rises from 89.5 to 90.7% (93.1% with perfect branch lengths). The gain is largest on nodes under 5 Ma. A 23-gene phylogram gives the same answer as 23-gene DNA (tests 4a and 5a), so this compares full-DNA FBD on the genes it can afford with fFBD on genome-scale data.
- **5f. Partition the branch lengths.** One model for all sites makes short branches too long, so young nodes come out too old: under 5 Ma, coverage 0.79 and +106% bias. Partitioning by gene x codon position, or the ModelFinder scheme, gives 0.90 and +67%, close to perfect branch lengths (0.93 and +60%). By codon alone or by gene alone helps much less. Older nodes hardly change.

![Phylograms against 23-gene DNA](validation/phylogram_vs_dna_controlled.png)

*Test 5a. Does fFBD give the same dates as a full DNA analysis, and what changes them?* Each dot is one node of two fish clades. The x-axis is its age in the 23-gene DNA analysis (RevBayes); the y-axis is how far another run's age is from it, in % (0 = same age, below 0 = younger). Every run has the same tree, fossils and priors; only the input changes. **Grey:** a second set of DNA chains, i.e. the noise you get just by rerunning the DNA analysis. **Blue:** fFBD given a phylogram from the same 23 genes. It sits with grey (median 1.0 and 1.5%), so replacing the DNA with a phylogram costs nothing. **Orange and green:** fFBD given phylograms from far more data (all ~1,100 genes, or a larger genome-scale tree pruned to the clade). Their nodes are younger, by 5 to 9% at the median and most on the youngest nodes, because more genes give different branch lengths, not because fFBD differs from DNA. Test 5e checks against simulated true ages which answer is closer to the truth.

## 6. Does it work on large trees?

**Why it matters.** Large trees are the reason fFBD exists.

**How it was tested.** *Phylogram.*

- **6a. Convergence.** Two independent chains each were run at 1,185 and 2,424 species, with 20 billion proposals each (about 2 hours on one core).
- **6b. Crown and stem rules.** The optional rules that keep a fossil inside a crown, on its stem, or on the stem of one of its two daughter groups were compared with unconstrained runs filtered to the same rules.
- **6c. Speed.** Speed was measured at both tree sizes.
- **6d. Automatic starting tree.** Starting trees were built automatically for two small clades and for two 1,184-species sets (1,587 and 1,588 fossils, 430 constraints, crown and stem rules, node calibrations). The same analysis was then run from the automatic start and from a supplied one.
- **6e. Clades of fossils.** A clade of fossils only was tested by simulation-based calibration (3 settings, 500 to 1,000 replicates), by runs from different starts, and on the Gobiaria set, where the new move `regraft_clade` lets the clade visit every allowed branch.

**Answer.** The chains converge (effective sample sizes 500 to 800 for the main parameters; the two chains agree on node ages to 0.9% at the median). The rules behave exactly as intended (all quantities within 1.4 standard errors for the crown and stem rules and 1.7 for the daughter-stem rule). Every automatic starting tree passes all checks. From the automatic and the supplied start, node ages agree to 0.17 and 0.29% at the median (largest 0.7 and 1.1%), within chain noise. Speed is the same at both sizes, about 2.6 million proposals per second.

## 7. Does using every fossil give better dates than node dating?

**Why it matters.** Questions 1 to 6 show that fFBD computes and samples the FBD model correctly. They do not show that FBD dating is worth the trouble. Most dated trees still come from node dating, where each node keeps only its oldest fossil as a minimum age and the other fossils are dropped. The reason to use fFBD is that every fossil should help. This question tests that, on simulated trees where the true ages are known.

**How it was tested.** *Simulated phylograms, known true ages.*

- **Trees.** 20 simulated trees of 93 to 120 living species, with the root at 100 Myr. Ten have bursts of fast speciation in the younger part of the tree ("main") and ten near the root ("early burst").
- **Rates.** Each tree got 4 phylograms, one for each way the substitution rate can vary: autocorrelated, uncorrelated, three discrete rates, and a burst of change at each speciation. That gives 80 data sets per test.
- **Methods.** fFBD and 7 node-dating methods: RelTime, treePL, MD-Cat and four models of chronos (clock, discrete, correlated, relaxed). Every method got the same phylogram on the true topology and the same fossil information.
- **Rate model.** No method was told the true rate model. fFBD chose its clock for each data set by marginal likelihood, as a user would ([Choosing the clock](MANUAL.md#choosing-the-clock)). The four chronos models were scored as four separate methods.
- **Score.** The mean distance between estimated and true node ages, divided by the root age. A score of 0.05 means the ages are off by 5% of the root age on average.

There were three tests:

- **7a. Ten calibrations per tree.** The classic node-dating setting: a root interval, 2 other intervals and 7 minimum ages. fFBD got the same information, each calibration as one fossil.
- **7b. Simulated fossil records.** Fossils were sampled along every branch of the full tree, extinct lineages included, at a low rate (sparse: about 30 to 50 fossils per tree) or a rate 5 times higher (dense: about 160 to 260). fFBD got every fossil with its age window. The node-dating methods got each fossil as a minimum age on its node; a node keeps only its oldest minimum. Each fossil set was also run with 50% and 25% of the living species, so that the same fossils sit on fewer nodes.
- **7c. The same nodes.** The six sets of 7b were scored again on the nodes that all of them share, so that sets with different numbers of species can be compared.

**Answer.**

- **fFBD had the lowest mean error in every set.** With 10 calibrations its lead was small (0.031 and 0.042, against 0.040 and 0.060 for MD-Cat, the best other method). With fossil records it was large.
- **More fossils help only fFBD.** With 5 times more fossils, fFBD's error on the shared nodes fell from 0.048 to 0.024 (main) and to 0.031 (early burst). The best node-dating method (MD-Cat or RelTime) did not improve: its error stayed at 0.074 to 0.097 throughout. The extra fossils are lost to them: node dating used 77% of the fossils in the sparsest set and 9% in the densest.
- **fFBD's lead grows with the fossil record:** 1.5 to 1.8 times less error than the best node-dating method with sparse fossils, 2.6 to 3.5 times less with dense fossils.
- **Fewer species, with the same fossils, change little on the same nodes.** What limits node dating in these simulations is the number of fossils it can use, not the number of nodes.
- **The clock choice worked.** When the simulated rates were autocorrelated, fFBD chose its autocorrelated clock in 111 of 120 data sets. When they were uncorrelated or discrete, it chose an uncorrelated clock in 239 of 240. fFBD has no clock for a burst of change at each speciation; there it chose an uncorrelated clock in 91 of 120.
- **fFBD's intervals are a little too narrow here.** The 95% interval held the true age at 87 to 91% of nodes. The root interval held the true root in 39 or 40 of 40 "main" data sets and in 31 to 37 of 40 "early burst" ones.

![fFBD against seven node-dating methods on simulated trees](validation/ffbd_vs_node_dating_same_nodes.png)

*Test 7c.* Each point is the mean error of one method over 40 data sets (lower is better). The horizontal axis is the number of fossils per node of the tree (the figure calls a node an MRCA, the most recent common ancestor of a group). Along each line the species go from 100% to 50% to 25% while the fossils stay the same, and every point is scored on the same nodes. In each panel, the lines on the left have sparse fossils and those on the right dense fossils. fFBD (blue) drops from sparse to dense; the node-dating methods do not.

**Limits of this test.**

- **The simulations suit fFBD.** The fossils were simulated with the same kind of process that fFBD assumes, and its rule for branch-length standard errors matches how the phylograms were made. Real fossil records are patchier.
- **Node dating got minimum ages only,** plus the root interval, as is common practice. Maximum ages from expert judgment, which can help node dating, were not tested.
- **All methods used the true topology.**
- **Some node-dating runs failed and were repaired** so that every method could be scored on every data set (treePL on 130 of 480 data sets of test 7b). The repairs allow the same ages; they are listed in the details.

## What the validation shows, and what it does not

**It shows that:**

- fFBD computes and samples the FBD model correctly (questions 1 and 2).
- An independent program, MrBayes, gives the same answer (question 3).
- Given the same DNA and model, the phylogram shortcut gives the same dates as analyzing the DNA (question 4).
- On simulated trees, using every fossil gives more accurate dates than node dating, and the gain grows with the number of fossils (question 7).

**It does not show that:**

- **The dates are true.** The true ages of real clades are unknown. More genes and better clocks reduce error, but model error remains.
- **The clock is right.** The clock and the genes behind the branch lengths can move dates more than the shortcut does (question 5), so they deserve the same care as fossil choice.
- **Very young nodes are accurate.** Nodes under about 5 Ma tend to come out about 1 Myr too old. Part of this comes from the model and priors, and full-DNA FBD shares it; the rest comes from unpartitioned branch lengths and mostly goes away with partitioning (test 5f).
- **The topology is right.** Each run dates one tree of living species. Topological uncertainty is covered by dating several trees ([Tree uncertainty](MANUAL.md#tree-uncertainty)).
- **fFBD beats node dating on real data.** Question 7 uses simulated fossil records that follow fFBD's own model. Real fossil records are patchier, and node dating with well-chosen maximum ages was not tested.

## Why fFBD may do better than full-DNA FBD on real data

Full-DNA FBD is slow, and that forces three compromises in practice. fFBD removes all three.

**1. All the genes, not a few dozen.**

- **Full-DNA FBD in practice** is run on a few dozen genes or fewer. Here, RevBayes on 23 genes and about two dozen species took 22 to 25 hours per chain and still mixed poorly, so six chains had to be pooled. Running the same analysis on 36 times more sites, or on thousands of species, is out of reach.
- **fFBD** reads the DNA only once, as branch lengths, so those can come from every gene of a genome-scale data set.
- **What test 5a shows.** Given the same genes, fFBD matches full-DNA FBD, so the shortcut does not change the answer. The data do change it: all-gene branch lengths give ages a few million years younger, and they are 5 to 6 times more precise (standard error relative to branch length).
- **What test 5e shows.** With known true ages, 1,000 genes give more accurate dates than 23: closer to the truth on 63% of nodes, with the largest gain on young nodes. The simulated genes follow the analysis model, so the gain on real data may be smaller or larger.

**2. The clock chosen by fit, not by habit.**

- **Full-DNA FBD in practice.** RevBayes and MrBayes offer several clocks and stepping-stone sampling, but on DNA fitting them is practical only for small clades. Here, one RevBayes stepping-stone run for one clock on 22 to 24 species and 23 genes took 1.5 to 10 hours on 8 cores. Repeating that for every clock on 1,184 species and 1,588 fossils is out of reach, so studies pick one clock and rarely test it.
- **fFBD** runs the whole pipeline on the phylogram of the tree actually being dated, one core per clock (2.5 to 3.8 hours each on 1,184 species and 1,588 fossils): it fits five clocks by marginal likelihood, keeps the best, and dates with it.
- **What test 5b shows.** The clock matters. On the same DNA, a different clock moved some dates by about 10 million years.
- **What test 5c shows.** Exponential, which most FBD analyses would simply have used here, fits clearly worse than gamma or lognormal on every data set: by 9 to 22 log units on the DNA of the two small clades, and by about 147 on the 1,184-species phylogram. Each phylogram fit took 2.5 to 3.8 hours on one core.

**3. Rate shifts chosen by fit, not by habit.**

- **Full-DNA FBD in practice.** BEAST2, RevBayes and MrBayes can fit skyline FBD, but comparing no shifts against one, two or three shifts, or against shifts at extinction events, needs a stepping-stone run per model on the DNA: the same cost that limits clock fitting to small clades. Studies therefore keep rates constant or place the shift times by hand. RevBayes 1.3.2 also cannot estimate the shift times themselves (test 1c).
- **fFBD** fits each rate model on the phylogram of the tree being dated (no shifts, K shifts at times estimated from the data, or shifts at preset extinction events) and keeps the one the data support (`--ss-power fbd`).
- **What test 2d shows.** On simulated trees of 30 to 120 living species, the marginal likelihood picked no shift on 29 of 30 trees simulated without a shift (30 of 30 with the new moves), and one shift on 27 of 30 simulated with one, with the true shift time inside the 95% interval on 26 of 30. It is conservative: it rarely adds a shift that is not there, and on trees this small it seldom detects a second one.

## Reproducing the tests

The script and result file of every test are listed at the end of [validation/README.md](validation/README.md#reproducing-the-tests).

## References

- Barido-Sottani J, Aguirre-Fernández G, Hopkins MJ, Stadler T, Warnock R (2019). Ignoring stratigraphic age uncertainty leads to erroneous estimates of species divergence times under the fossilized birth-death process. *Proceedings of the Royal Society B* 286: 20190685.
- Cook SR, Gelman A, Rubin DB (2006). Validation of software for Bayesian models using posterior quantiles. *Journal of Computational and Graphical Statistics* 15: 675-692.
- Felsenstein J (1985). Confidence limits on phylogenies: an approach using the bootstrap. *Evolution* 39: 783-791.
- Gavryushkina A, Welch D, Stadler T, Drummond AJ (2014). Bayesian inference of sampled ancestor trees for epidemiology and fossil calibration. *PLoS Computational Biology* 10: e1003919.
- Heath TA, Huelsenbeck JP, Stadler T (2014). The fossilized birth-death process for coherent calibration of divergence-time estimates. *PNAS* 111: E2957-E2966.
- Höhna S, Landis MJ, Heath TA, et al. (2016). RevBayes: Bayesian phylogenetic inference using graphical models and an interactive model-specification language. *Systematic Biology* 65: 726-736.
- Kumar S, Stecher G, Li M, Knyaz C, Tamura K (2018). MEGA X: Molecular Evolutionary Genetics Analysis across computing platforms. *Molecular Biology and Evolution* 35: 1547-1549.
- Mai U, Charvel E, Mirarab S (2024). Expectation-maximization enables phylogenetic dating under a categorical rate model. *Systematic Biology* 73: 823-838.
- Mendes FK, Bouckaert R, Carvalho LM, Drummond AJ (2025). How to validate a Bayesian evolutionary model. *Systematic Biology*, doi:10.1093/sysbio/syae064.
- Paradis E (2013). Molecular dating of phylogenies by likelihood methods: a comparison of models and a new information criterion. *Molecular Phylogenetics and Evolution* 67: 436-444.
- Rincon-Sandoval M, Duarte-Ribeiro E, Davis AM, et al. (2020). Evolutionary determinism and convergence associated with water-column transitions in marine fishes. *PNAS* 117: 33396-33403.
- Rincon-Sandoval M, et al. (2024). Ecological diversification of sea catfishes is accompanied by genome-wide signatures of positive selection. *Nature Communications* 15: 10040.
- Ronquist F, Teslenko M, van der Mark P, et al. (2012). MrBayes 3.2: efficient Bayesian phylogenetic inference and model choice across a large model space. *Systematic Biology* 61: 539-542.
- Santaquiteria A, Miller EC, Rosas-Puchuri U, Pedraza-Marrón CR, Troyer EM, Westneat MW, Carnevale G, Arcila D, Betancur-R R (2025). Colonization dynamics explain the decoupling of species richness and morphological disparity in syngnatharian fishes across oceans. *The American Naturalist* 205(3), doi:10.1086/733931.
- Santaquiteria A, Siqueira AC, Duarte-Ribeiro E, et al. (2021). Phylogenomics and historical biogeography of seahorses, dragonets, goatfishes, and allies (Teleostei: Syngnatharia): assessing factors driving uncertainty in biogeographic inferences. *Systematic Biology* 70: 1145-1162.
- Smith SA, O'Meara BC (2012). treePL: divergence time estimation using penalized likelihood for large phylogenies. *Bioinformatics* 28: 2689-2690.
- Stadler T (2010). Sampling-through-time in birth-death trees. *Journal of Theoretical Biology* 267: 396-404.
- Stadler T, Kühnert D, Bonhoeffer S, Drummond AJ (2013). Birth-death skyline plot reveals temporal changes of epidemic spread in HIV and hepatitis C virus (HCV). *PNAS* 110: 228-233.
- Talts S, Betancourt M, Simpson D, Vehtari A, Gelman A (2018). Validating Bayesian inference algorithms with simulation-based calibration. arXiv:1804.06788.
- Tamura K, Battistuzzi FU, Billing-Ross P, Murillo O, Filipski A, Kumar S (2012). Estimating divergence times in large molecular phylogenies. *PNAS* 109: 19333-19338.
- Xie W, Lewis PO, Fan Y, Kuo L, Chen MH (2011). Improving marginal likelihood estimation for Bayesian phylogenetic model selection. *Systematic Biology* 60: 150-160.
- Zhang C, Stadler T, Klopfstein S, Heath TA, Ronquist F (2016). Total-evidence dating under the fossilized birth-death process. *Systematic Biology* 65: 228-249.
