# Fast FBD (fFBD)

A fast Bayesian program that dates phylogenies with fossils, using the **fossilized birth-death (FBD)** process. It is built for trees of hundreds to thousands of species, where standard FBD programs are too slow.

> **Status: research software, not yet published.** The math and the sampling have passed strict tests. fFBD (given a phylogram) matches full-DNA FBD (given the DNA) on two test clades. On simulated trees it dated nodes more accurately than seven node-dating methods. See [How we know it works](#how-we-know-it-works) before using results.

## Contents

**This page**

- [The idea](#the-idea)
- [What goes in and what comes out](#what-goes-in-and-what-comes-out)
    - [What is fixed and what is estimated](#what-is-fixed-and-what-is-estimated)
- [How we know it works](#how-we-know-it-works)
- [Install](#install)
- [Quick start](#quick-start)
- [Known limits](#known-limits)
- [Citation and license](#citation-and-license)

**[Manual](MANUAL.md): how to run it**

- [What you need](MANUAL.md#what-you-need)
    - [Branch lengths and their standard errors](MANUAL.md#branch-lengths-and-their-standard-errors)
    - [The input file](MANUAL.md#the-input-file)
    - [Crown and stem rules](MANUAL.md#crown-and-stem-rules)
    - [Clades of fossils](MANUAL.md#clades-of-fossils)
    - [Node calibrations](MANUAL.md#node-calibrations)
- [Tree uncertainty](MANUAL.md#tree-uncertainty)
- [Main options](MANUAL.md#main-options)
    - [Heated chains](MANUAL.md#heated-chains)
- [The model](MANUAL.md#the-model)
    - [The clock model (rate changes across branches)](MANUAL.md#the-clock-model-rate-changes-across-branches)
    - [The skyline model (rate changes through time)](MANUAL.md#the-skyline-model-rate-changes-through-time)
- [Choosing the model](MANUAL.md#choosing-the-model)
    - [Choosing the clock](MANUAL.md#choosing-the-clock)
    - [Choosing the rate model](MANUAL.md#choosing-the-rate-model)

**[Validation](VALIDATION.md): how we know it works**

- [Short answers](VALIDATION.md#short-answers)
- [Where the likelihood comes from](VALIDATION.md#where-the-likelihood-comes-from)
- [Three kinds of data](VALIDATION.md#three-kinds-of-data)
- [1. Does fFBD compute the FBD probability correctly?](VALIDATION.md#1-does-ffbd-compute-the-fbd-probability-correctly)
- [2. When the true answer is known, does it find it?](VALIDATION.md#2-when-the-true-answer-is-known-does-it-find-it)
- [3. Does an independent program give the same answer?](VALIDATION.md#3-does-an-independent-program-give-the-same-answer)
- [4. Does the phylogram shortcut give the same dates as the DNA?](VALIDATION.md#4-does-the-phylogram-shortcut-give-the-same-dates-as-the-dna)
- [5. What changes the dates more than the shortcut does?](VALIDATION.md#5-what-changes-the-dates-more-than-the-shortcut-does)
- [6. Does it work on large trees?](VALIDATION.md#6-does-it-work-on-large-trees)
- [7. Does using every fossil give better dates than node dating?](VALIDATION.md#7-does-using-every-fossil-give-better-dates-than-node-dating)
- [What the validation shows, and what it does not](VALIDATION.md#what-the-validation-shows-and-what-it-does-not)
- [Why fFBD may do better than full-DNA FBD on real data](VALIDATION.md#why-ffbd-may-do-better-than-full-dna-fbd-on-real-data)
- [Reproducing the tests](VALIDATION.md#reproducing-the-tests)
- [References](VALIDATION.md#references)
- [Settings, numbers and result files of every test](validation/README.md)

## The idea

To date a tree, fossils have to be tied to it. There are two ways to do that.

| | Node dating | FBD dating |
|---|---|---|
| What a fossil becomes | An age limit on a node of the tree | A tip of the tree, with its own age window |
| Fossils used | The oldest fossil of each node; the rest are dropped | All of them |
| Where the dates come from | The DNA, between the age limits the user sets | The DNA, plus one model of speciation, extinction and fossil sampling that explains the living species and every fossil together |

FBD dating uses more of the fossil record, but standard FBD programs recalculate the DNA likelihood at every step and become extremely slow on large trees. fFBD (program `ffbd`) makes FBD dating practical on large trees with three ideas:

1. **The phylogram shortcut.** The DNA is summarized once, as a tree of branch lengths (a phylogram) with a standard error for each branch. The program then asks how well each proposed set of dates and rates explains those branch lengths, instead of recalculating the DNA likelihood. Because the DNA is read only once, the branch lengths can come from all the genes of a genome-scale data set. Full-DNA FBD is in practice limited to a few dozen genes. ([How the branch lengths and standard errors are made](MANUAL.md#branch-lengths-and-their-standard-errors).)
2. **Local updates.** When one age changes, only the affected terms are recalculated. Cost per step does not grow with tree size.
3. **Clock fitting.** Five clock models are built in. Their fit can be measured on the same phylogram (`--ss`), so the clock is chosen by fit on the tree being dated, not by habit. With full-DNA FBD, this kind of fitting is practical only for small clades.

On one CPU core it runs about **2.6 million MCMC proposals per second**, with no slowdown between 1,185 and 2,424 tips.

## What goes in and what comes out

**You give it** a rooted tree of living species with branch lengths and their standard errors, a list of fossils with age windows, the clade each fossil belongs to, the share of living species in the tree, and a prior on the root age. [MANUAL.md](MANUAL.md#what-you-need) describes each input.

**You get** a posterior sample of dated trees with the fossils as tips, and a log of node ages and rates that opens in Tracer.

### What is fixed and what is estimated

| Fixed | Estimated |
|---|---|
| The relationships among living species | Ages of all nodes |
| Sampling fraction of living species (rho) | Speciation, extinction and fossil sampling rates |
| Fossil clade constraints and age windows | Where each fossil attaches, within its constraint |
| Clock model (chosen by fit beforehand; see [Choosing the clock](MANUAL.md#choosing-the-clock)) | Clock parameters (mean rate, and the rate variation of the chosen clock) |
| | Each fossil's age, within its window |
| | Whether a fossil is a sampled ancestor |
| | Rates of molecular evolution, per branch |

**Use it when** you have many fossils and a tree of living species estimated from genomic data, and full-DNA FBD is too slow.

**Tree uncertainty.** fFBD does not estimate the topology of living species: it dates a given tree. To carry topological uncertainty into the dates, date several trees and report the spread of ages across them ([Tree uncertainty](MANUAL.md#tree-uncertainty)).

**Be careful with** very short or poorly supported branches, where a Normal approximation of branch length is doubtful.

## How we know it works

fFBD is new code, and it replaces the DNA with a phylogram. Both need to earn trust. Its likelihood is a new C++ implementation of published equations, written with the help of an AI coding assistant (Claude, Anthropic); it does not call RevBayes, BEAST2 or MrBayes ([where the likelihood comes from](VALIDATION.md#where-the-likelihood-comes-from)). The validation is organized as seven questions.

| # | Question | Answer |
|---|---|---|
| | **Is the program correct?** | |
| 1 | Does fFBD compute the FBD probability correctly? | **Yes.** Every term matches RevBayes to within 4e-9 (rounding error). |
| 2 | When the true answer is known, does it find it? | **Yes.** Simulations with known truth pass on trees of 2 to 8,056 living species. |
| 3 | Does an independent program give the same answer? | **Yes.** MrBayes agrees within 0.5%. RevBayes 1.3.2 differs because of one move; with that move off, it agrees too. |
| | **Does the phylogram shortcut cost anything?** | |
| 4 | Does the shortcut give the same dates as the DNA? | **Yes, under the same model.** The differences are as small as those between DNA chains of the same analysis. |
| 5 | What changes the dates more than the shortcut does? | **The genes behind the branch lengths, and the clock model.** The sampling fraction matters less. |
| | **Is it practical, and is it worth it?** | |
| 6 | Does it work on large trees? | **Yes.** Chains converge at 2,424 species, and speed does not drop with tree size. |
| 7 | Does using every fossil give better dates than node dating? | **Yes, on simulated trees.** fFBD's age error was 1.5 to 1.8 times smaller than the best of seven node-dating methods with few fossils, and 2.6 to 3.5 times smaller with many. |

[VALIDATION.md](VALIDATION.md) takes the questions one at a time. It also lists what the validation does **not** show: that the dates of real clades are true, that the clock is right, or that the topology is right.

![fFBD against seven node-dating methods on simulated trees](validation/ffbd_vs_node_dating_same_nodes.png)

*Question 7, in one figure.* Each point is the mean age error of one method over 40 simulated data sets where the true ages are known (lower is better; 0.05 means 5% of the root age). All methods got the same phylogram and the same fossils. Along each line, species are removed (100%, 50%, 25% kept) while the fossils stay the same, and the error is always measured on the same nodes. "Dense fossils" has 5 times more fossils than "sparse fossils".

- **fFBD (blue) has the lowest error everywhere.**
- **More fossils help only fFBD.** Its error falls by a third to a half from sparse to dense. The node-dating methods do not improve, because each node keeps only its oldest fossil: they use 77% of the fossils in the sparsest set and 9% in the densest.
- **Fair-play note.** The simulated fossil record follows the same kind of process that fFBD assumes, which favours fFBD. Node dating got minimum ages only (plus the root interval); expert maximum ages were not tested.

## Install

You need a C++17 compiler and nothing else.

```bash
git clone https://github.com/betanri/fFBD.git
cd fFBD
make
```

To check the build, run `make test` (about a minute). It runs every clock on both examples with a full recomputation of the posterior after every proposal, a short stepping-stone run, and the bears example, and reports `all tests passed`.

## Quick start

The quick start uses real data: the 8 living and 14 fossil bears of the RevBayes FBD tutorial (fossils after Heath et al. 2014; branch lengths and standard errors from the tutorial's cytochrome b alignment), in `examples/bears_input.txt`. Every step takes seconds. A tiny simulated set (4 living species, 3 fossils) used by the tests is in `examples/example_input.txt`.

**Step 1. Choose the clock (highly recommended).** Fit the five clock models and list them from best to worst fit ([Choosing the clock](MANUAL.md#choosing-the-clock) explains how to read the result):

```bash
mkdir -p runs
for c in exp ln gam igr acln; do
  ./ffbd run examples/bears_input.txt --prefix runs/clock_$c --clock $c --seed 1 --burnin 100000 \
      --ss 32 --ss-burn 100000 --ss-gens 1000000 --ss-every 200
done
grep -hv '^clock' runs/clock_*.ml.tsv | sort -t$'\t' -k7,7gr | cut -f1,7,8   # clock, stepping-stone, path sampling; best first
```

On the bears, `igr`, `acln` and `ln` tie (within 0.5 log units over three seeds) and beat `gam` by about 2.5 and `exp` by about 3.5 log units. Those gaps are below 5, so the cytochrome b data only weakly prefer the top clocks: date with the top one and check the runner-up.

**Step 2. Date with the best clock.** Run two chains:

```bash
for s in 1 2; do
  ./ffbd run examples/bears_input.txt --prefix runs/bears_r$s --clock igr --seed $s --gens 100000000 --print 50000 --tree-print 500000 --burnin 1000000
done
```

Each chain takes about 15 seconds and writes:

| File | Contents |
|---|---|
| `runs/bears_r1.log` | One row per sample: posterior, rates, and the age of each node (`age_ursinae`, ...), readable in Tracer |
| `runs/bears_r1.trees` | Sampled trees with fossils as tips |

Always run at least two chains with different `--seed` values and check that they agree. Here the two bear chains agree on node ages to about 1% (the crown of living bears at about 21 Ma).

The next step is your own data: [MANUAL.md](MANUAL.md) explains each input, the options and how to choose the clock and the rate model.

## Known limits

- The topology of living species is fixed within a run; date several trees to cover topological uncertainty.
- Fossils must fall inside a clade constraint below the root in root-conditioned runs.
- With rate shifts, the number of shifts is chosen by marginal likelihood across runs, not estimated within one run (no reversible jump). On large trees, estimated shift times can have several peaks; check them with two seeds, and use heated chains if the seeds disagree. There are no mass extinctions or extra sampling at the shifts. On small trees (30 to 120 living species), two shifts are rarely detected (test 2d in [validation/README.md](validation/README.md)).
- The result depends on the quality of the branch lengths and their standard errors.

## Citation and license

Not yet published. No license has been chosen yet, so please contact the author before reusing the code.
