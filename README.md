# Fast FBD (fFBD)

A fast Bayesian program that dates phylogenies with fossils, using the **fossilized birth-death (FBD)** process. It is built for trees of hundreds to thousands of species, where standard FBD programs are too slow. Like ASTRAL for species trees and like fast node-calibration methods, it works in two steps: the DNA is summarized once as a phylogram, and the dates come from that summary, here under a Bayesian FBD model ([The idea](#the-idea)).

> **Status: research software, not yet published.** The math and the sampling have passed strict tests. On simulated DNA, dates from a phylogram held the true ages nearly as often as dates from exact branch lengths, and on the published bears and vipers fFBD gave the ages of full-DNA FBD (median node within 2.1%). On simulated trees fFBD dated nodes more accurately than seven other phylogram-based dating methods (RelTime, treePL, MD-Cat and four chronos models), even with few fossils, and more accurately than MCMCtree and MrBayes run on the DNA. In a few conditions another method did as well or slightly better ([details](#when-other-methods-did-as-well-or-better)). A tip-dating mode, TD-fFBD, dates fossils that have morphological characters as tips: you give the genomic tree of the living species and a morphological matrix (not a total-evidence matrix), and TD-fFBD reads the characters and moves the fossils on the fixed tree ([Tip dating](#tip-dating-td-ffbd-fossils-with-morphological-characters)). See [Does it work? Short answers](#does-it-work-short-answers) and [Validation](#validation-how-ffbd-was-tested) before using results.

## Contents

- [The idea](#the-idea)
- [What goes in and what comes out](#what-goes-in-and-what-comes-out)
    - [What is fixed and what is estimated](#what-is-fixed-and-what-is-estimated)
    - [Tree uncertainty](#tree-uncertainty)
- [Does it work? Short answers](#does-it-work-short-answers)
- [Install](#install)
- [Quick start](#quick-start)
- [What you need](#what-you-need)
    - [Branch lengths and their standard errors](#branch-lengths-and-their-standard-errors)
    - [Related work: where other programs get the errors](#related-work-where-other-programs-get-the-errors)
    - [The closest program: UFBD](#the-closest-program-ufbd)
    - [Why the bootstrap](#why-the-bootstrap)
    - [The input file](#the-input-file)
    - [Crown and stem rules](#crown-and-stem-rules)
    - [Clades of fossils](#clades-of-fossils)
    - [Node calibrations](#node-calibrations)
- [Main options](#main-options)
    - [Heated chains](#heated-chains)
    - [Time-scale moves (few, wide calibrations)](#time-scale-moves-few-wide-calibrations)
    - [Node-pair move (nodes joined by a very short branch)](#node-pair-move-nodes-joined-by-a-very-short-branch)
- [Tip dating (TD-fFBD): fossils with morphological characters](#tip-dating-td-ffbd-fossils-with-morphological-characters)
- [The model](#the-model)
    - [The clock model (rate changes across branches)](#the-clock-model-rate-changes-across-branches)
    - [The skyline model (rate changes through time)](#the-skyline-model-rate-changes-through-time)
    - [Rate diffusion through time (a diffusion parameter for speciation and extinction)](#rate-diffusion-through-time-a-diffusion-parameter-for-speciation-and-extinction)
- [Choosing the model](#choosing-the-model)
    - [Choosing the clock](#choosing-the-clock)
    - [Choosing the rate model](#choosing-the-rate-model)
- [Validation: how fFBD was tested](#validation-how-ffbd-was-tested)
    - [Where the math comes from: published FBD equations, re-coded in C++](#where-the-math-comes-from-published-fbd-equations-re-coded-in-c)
    - [The three kinds of input used in the tests: no data, a phylogram, or the full DNA](#the-three-kinds-of-input-used-in-the-tests-no-data-a-phylogram-or-the-full-dna)
    - [1. Is the math right? fFBD and RevBayes score the same trees, term by term](#1-is-the-math-right-ffbd-and-revbayes-score-the-same-trees-term-by-term)
    - [2. Does fFBD recover values we already know? Simulated data where the truth is known](#2-does-ffbd-recover-values-we-already-know-simulated-data-where-the-truth-is-known)
    - [3. Do MrBayes and RevBayes give the same ages as fFBD? Same tree, same fossils, no DNA](#3-do-mrbayes-and-revbayes-give-the-same-ages-as-ffbd-same-tree-same-fossils-no-dna)
    - [4. Does replacing the DNA with a phylogram change the dates? fFBD against full-DNA FBD on the same genes](#4-does-replacing-the-dna-with-a-phylogram-change-the-dates-ffbd-against-full-dna-fbd-on-the-same-genes)
    - [5. Is fFBD more accurate than other phylogram-based dating methods? fFBD against RelTime, treePL, chronos and MD-Cat on the same phylogram](#5-is-ffbd-more-accurate-than-other-phylogram-based-dating-methods-ffbd-against-reltime-treepl-chronos-and-md-cat-on-the-same-phylogram)
    - [6. Is fFBD as accurate as Bayesian node calibration from the DNA? fFBD from the phylogram against MCMCtree and MrBayes from the alignment](#6-is-ffbd-as-accurate-as-bayesian-node-calibration-from-the-dna-ffbd-from-the-phylogram-against-mcmctree-and-mrbayes-from-the-alignment)
    - [7. Which choices change the dates most? The genes, the clock model, the sampling fraction](#7-which-choices-change-the-dates-most-the-genes-the-clock-model-the-sampling-fraction)
    - [8. Does it converge and stay fast on trees of thousands of species?](#8-does-it-converge-and-stay-fast-on-trees-of-thousands-of-species)
    - [9. Does the rate diffusion model change the dates or the fossil placements?](#9-does-the-rate-diffusion-model-change-the-dates-or-the-fossil-placements)
    - [10. Does tip dating give the ages of full total-evidence FBD? Fossils with morphological characters as tips](#10-does-tip-dating-give-the-ages-of-full-total-evidence-fbd-fossils-with-morphological-characters-as-tips)
- [What the tests prove, and what they do not](#what-the-tests-prove-and-what-they-do-not)
- [Why fFBD may give better dates than full-DNA FBD on real data](#why-ffbd-may-give-better-dates-than-full-dna-fbd-on-real-data)
- [When other methods did as well or better](#when-other-methods-did-as-well-or-better)
- [Known limits](#known-limits)
- [How to rerun each test: scripts and result files](#how-to-rerun-each-test-scripts-and-result-files)
- [Citation and license](#citation-and-license)
- [References](#references)

## The idea

To date a tree, fossils have to be tied to it. There are two ways to do that.

| | Node calibration (many papers call it node dating) | FBD dating |
|---|---|---|
| What a fossil becomes | An age limit on a node of the tree | A tip of the tree, with its own age window |
| Fossils used | The oldest fossil of each node; the rest are dropped | All of them |
| How much older than its oldest fossil a clade may be | The user chooses, with a maximum age or a calibration density. These densities are often arbitrary yet strongly affect the dates (Heath et al. 2014), and they interact, so the prior in effect can differ from the one the user set (Budd and Mann 2024) | Estimated from the fossils, through the rate of fossil recovery. No calibration densities are needed, only an age interval for the root. The more fossils, the less depends on assumptions |
| Where the dates come from | The DNA, between the age limits the user sets | The DNA, plus one model of speciation, extinction and fossil sampling that explains the living species and every fossil together |

**Two ways to place the fossils: clade dating and tip dating.** fFBD has two modes, and both use every fossil under the same FBD model. **Clade dating** assigns every fossil to a clade, and the program samples where in that clade it attaches and whether it is an ancestor. It is not **node dating**, which keeps only the oldest fossil of each node, as a minimum age, and drops the others. **Tip dating** places the fossils by their morphological characters.

| Mode | What places a fossil in the tree | Use it when |
|---|---|---|
| **Clade dating (CD-fFBD)**, the default | Its taxonomy: you say which clade the fossil belongs to | The fossils are identified but not scored for characters |
| **Tip dating (TD-fFBD)** | A matrix of morphological characters | The fossils and some living species are scored for characters ([Tip dating](#tip-dating-td-ffbd-fossils-with-morphological-characters)) |

In these pages node dating is called **node calibration** (first column of the first table), and fFBD does not date that way in either mode. "Clade dating" is our name for FBD dating with fossils placed by taxonomic constraints. Some papers also call that tip dating, because the fossils are tips of the tree; here "tip dating" always means with a matrix of characters. Unless a test says otherwise, "fFBD" in the tests means CD-fFBD.

FBD dating uses more of the fossil record, but most FBD programs recalculate the DNA likelihood at every step, usually while exploring tree space, and become extremely slow on large trees. fFBD (program `ffbd`) makes FBD dating practical on large trees with three ideas:

1. **The phylogram shortcut.** The DNA alignment is summarized once, as a tree of branch lengths with a standard error for each branch. The standard error says how precisely the DNA measures that branch: the alignment's sites are resampled at random many times (bootstrap replicates), the branch lengths are re-estimated on each copy, and a branch's error is how much its length varies across copies ([details](#branch-lengths-and-their-standard-errors)). To our knowledge, fFBD is the first FBD program to take these errors from the bootstrap ([related work](#related-work-where-other-programs-get-the-errors)). The program then asks how well each proposed set of dates and rates explains those branch lengths, instead of recalculating the full DNA likelihood. Because the DNA is read only once, the branch lengths can come from all the genes of a genome-scale data set. Full-DNA FBD is in practice limited to a few dozen genes.
2. **Local updates.** Each step of the chain changes one thing, for example one node age. That change touches only the few branches next to that node, so fFBD recomputes just those, not the whole tree. A step therefore takes about the same time on a big tree as on a small one: doubling the tree from 1,153 to 2,478 species made each step only 4% slower (test 8c).
3. **Model fitting.** Five clock models are built in, and speciation, extinction and fossil sampling can change through time (skyline FBD or rate diffusion). Both the clock and the rate model are chosen by their fit on the tree being dated (`--ss`), not by habit ([Choosing the model](#choosing-the-model)). With full-DNA FBD, this kind of fitting is practical only for small clades.

On one laptop core it runs about **7 million MCMC proposals per second** on simulated trees of 1,153 and 2,478 living species (test 8c).

**A two-step method, like ASTRAL for species trees.** Species-tree estimation hit the same wall as FBD dating: joint Bayesian methods such as \*BEAST (Heled and Drummond 2010) cannot handle hundreds of genes. Two-step methods such as ASTRAL (Mirarab et al. 2014), which first estimate gene trees and then the species tree from them, solved this and are now standard. Dating has two-step methods too: treePL, chronos, RelTime and MD-Cat date a phylogram estimated once from the DNA, and MCMCtree does the same for Bayesian node calibration with its approximate likelihood (Thorne et al. 1998; dos Reis and Yang 2011). Yet the fast phylogram methods are often treated as rough stand-ins for full Bayesian dating. fFBD brings the two-step approach to Bayesian FBD dating, as UFBD (Lim et al. 2026) also does: step 1 summarizes the alignment once as a phylogram with an error on each branch, and step 2 dates that phylogram with every fossil under the FBD process. The tests show that the shortcut costs little: on simulated DNA, the 95% intervals held the true age at 91% of nodes from the phylogram, against 93% from exact branch lengths ([question 4](#4-does-replacing-the-dna-with-a-phylogram-change-the-dates-ffbd-against-full-dna-fbd-on-the-same-genes)). As with ASTRAL, the uncertainty of step 1 must be carried forward:

- **Branch lengths.** The DNA is not thrown away: it sets the error of every branch through the bootstrap, and that error enters the dates.
- **Topology.** fFBD does not sample trees, so instead of a Bayesian posterior of topologies, date several trees, for example trees from different sets of genes, each by concatenation and by coalescent methods, and report how the ages change across them ([Tree uncertainty](#tree-uncertainty)).

## What goes in and what comes out

fFBD does not build a tree. It takes a tree of living species that you already have, adds the fossils, and returns that tree with dates.

**You give it** a rooted tree of living species with branch lengths and their standard errors, a list of fossils with age windows, what places each fossil (its clade in clade dating, a matrix of morphological characters in tip dating), the share of living species in the tree, and a prior on the root age. [What you need](#what-you-need) describes each input.

**You get** a posterior sample of dated trees with the fossils as tips, and a log of node ages and rates that opens in Tracer. `scripts/ffbd_summary.py` turns the sample into a dated tree with a 95% interval on every node, as a plot and as a FigTree file ([Quick start, step 3](#quick-start)).

### What is fixed and what is estimated

fFBD keeps the relationships among living species and a few settings fixed. It estimates the dates and everything that follows from them.

| Fixed | Estimated |
|---|---|
| The relationships among living species | Ages of all nodes |
| Sampling fraction of living species (rho) | Speciation, extinction and fossil sampling rates |
| Fossil clade constraints (optional in tip dating) and age windows | Where each fossil attaches, within its constraint |
| Clock model (chosen by fit beforehand; see [Choosing the clock](#choosing-the-clock)) | Clock parameters (mean rate, and the rate variation of the chosen clock) |
| | Each fossil's age, within its window |
| | Whether a fossil is a sampled ancestor |
| | Rates of molecular evolution, per branch |

**Use it when** you have many fossils and a tree of living species estimated from genomic data, and full-DNA FBD is too slow.

**Be careful with** very short or poorly supported branches, where a Normal approximation of branch length is doubtful.

### Tree uncertainty

fFBD does not estimate the topology of living species: it dates a given tree. To carry topological uncertainty into the dates, date several trees and report the spread of ages across them. Good choices are trees estimated from different subsets of the genomic data (for example, different sets of loci), each by both concatenation and coalescent (species-tree) methods (as in Rincon-Sandoval et al. 2020, 2024; Santaquiteria et al. 2021, 2025). In one way this is a stronger test than dating trees from one Bayesian posterior: posterior trees all come from the same alignment and model, while trees from different subsets rest on different data. Coalescent trees give branch lengths in coalescent units, so first estimate substitution branch lengths on each topology from the alignment, for example ML branch lengths on the fixed tree; fFBD needs substitutions per site. Each tree takes hours with fFBD, so dating tens of trees is practical.

## Does it work? Short answers

fFBD is new code, and it replaces the DNA with a phylogram. Both need to earn trust. Its likelihood is a new C++ implementation of published equations, written with the help of an AI coding assistant (Claude, Anthropic); it does not call RevBayes, BEAST2 or MrBayes ([where the math comes from](#where-the-math-comes-from-published-fbd-equations-re-coded-in-c)). The validation is organized as ten questions.

| # | Question | Answer |
|---|---|---|
| | **Is the program correct?** | |
| 1 | Is the math right? | **Yes.** Every term matches RevBayes to within 2e-9 (rounding error). |
| 2 | Does fFBD recover values we already know? | **Yes.** Simulations with known truth pass on trees of 2 to 8,056 living species. |
| 3 | Do MrBayes and RevBayes give the same ages as fFBD? | **Yes, once one move of each is switched off.** fFBD matches MrBayes 3.2.7 with `ExtSprClock` off (bears), and RevBayes 1.3.2 without `mvNNI` and with one age per fossil (vipers, cetaceans). In seven small cases with an exact answer, fFBD gives that answer; RevBayes gives it too, but only without `mvNNI`. |
| | **How do its dates compare with those of other methods?** | |
| 4 | Does replacing the DNA with a phylogram change the dates? | **Hardly, on simulated DNA:** the 95% intervals held the true age at 91% of nodes with a phylogram and 93% with exact branch lengths. On the published bears and vipers, fFBD gave the ages of full-DNA FBD: median node within 2.1%, every fFBD median inside the DNA 95% interval. |
| 5 | Is fFBD more accurate than other phylogram-based dating methods (RelTime, treePL, chronos, MD-Cat)? | **Yes on average, on simulated trees, but not under every rate model.** fFBD had the lowest mean error of the eight methods in every test. Its age error was 1.5 to 1.8 times smaller than the best of the other seven with few fossils, and 2.6 to 3.5 times smaller with many. With only 10 calibrations, MD-Cat did as well or better when rates fell into a few discrete classes or jumped at each speciation. With poor fossils fFBD needs a well-constrained root interval. |
| 6 | Is fFBD, from a phylogram, as accurate as Bayesian node calibration from the DNA (MCMCtree, MrBayes)? | **Yes, on simulated DNA.** fFBD had a lower age error than MCMCtree in all four settings tried and than MrBayes with both priors (0.032 and 0.022 with sparse and dense fossils, against 0.036 and 0.030 for the best other setting). Its 95% intervals held the true age at 86 to 89% of nodes, more often than any MCMCtree or MrBayes setting. On nodes younger than about 5 Ma, MCMCtree with a tight prior was as accurate or slightly better. With sparse fossils the lead is small. UFBD, another fast FBD program, had a higher error than fFBD on all 80 data sets (4.36 and 5.43 Myr with its lognormal clock, its better one on average, against 2.23 and 3.47; 3.69 and 4.25 when fFBD uses UFBD's looser fossil rule). |
| | **What else changes the dates, and is it practical?** | |
| 7 | Which choices change the dates most? | **How the branch lengths are estimated.** On simulated DNA, partitioning them improved the dates more than adding genes did. In a direct test on 26 trees, full-DNA FBD on 23 genes was 0.21 Myr more accurate than fFBD on 1,000 genes, and the two tied where the full-DNA chains agreed; under the exponential clock the clock, not the data, set most of the error. On published data the clock can move the root by up to 30 Myr, and the sampling fraction hardly matters. |
| 8 | Does it converge and stay fast on trees of thousands of species? | **Yes, on simulated trees.** Two chains from different starting trees agree at 1,153 and 2,478 living species, in about half an hour each on a laptop core. Doubling the tree made each proposal only 4% slower. |
| | **Does the rate diffusion model work for dating?** | |
| 9 | Does the rate diffusion model change the dates or the fossil placements? | **No.** On 60 simulated trees, dates and fossil placements were as accurate as with constant rates or independent intervals, and marginal likelihood picked diffusion where speciation truly changed. Using it to test the rise and fall of clades is on [its own page](RISE_AND_FALL.md). |
| | **Tip dating (TD-fFBD): can fossils with characters be dated as tips?** | |
| 10 | Does tip dating give the ages of full total-evidence FBD? | **Yes on simulations and on the bears.** TD-fFBD reads the characters and moves the fossils on the fixed tree of the living species. 10 simulated data sets: the true ages fall inside the 95% intervals 96.8% of the time, mean error 0.92 Ma, as RevBayes total-evidence FBD on the same sets (97.1%, 0.92 Ma); the two programs' ages are 0.06 Ma apart on average, and they put the fossils in the same placements (same most probable placement for 144 of 147 fossils). Bears (software check): ages 0.20 Ma from RevBayes; the probability that each fossil sits where the combined tree puts it, and that it is a sampled ancestor, differ from RevBayes by 0.01 on average (at most 0.05). Published data, with the clocks and the rate model that fit best: on Acanthuriformes, 28 of 32 fossils have the same most probable placement as in the published MrBayes trees (the other 4 have a probability below 0.5 there), the 95% intervals overlap for all 79 clades, and TD-fFBD is 1.0 Ma younger on average (crown Acanthurinae 47.6 against 47.3 Ma); on Tetraodontiformes (published ages from a larger matrix), 19 of 37 fossils have the same most probable placement, the 95% intervals overlap for 70 of 88 clades, and TD-fFBD is 7.0 Ma younger on average (crown 95 against 104 Ma), as it puts 8 fossils on deeper stems and 5 on the stem of another family. |

[Validation](#validation-how-ffbd-was-tested), below, takes the questions one at a time, with the plots. It also lists what the validation does **not** show: that the dates of real clades are true, that the clock is right, or that the topology is right.

The result of question 5 in one line: fFBD was on average more accurate than every other phylogram-based method, even with few fossils, and with 5 times more fossils its age error fell by a third to a half while the others, which are all node-calibration methods, did not improve ([figure](#5-is-ffbd-more-accurate-than-other-phylogram-based-dating-methods-ffbd-against-reltime-treepl-chronos-and-md-cat-on-the-same-phylogram)). In a few conditions another method did as well or slightly better ([details](#when-other-methods-did-as-well-or-better)).

## Install

You need a C++17 compiler and nothing else.

```bash
git clone https://github.com/betanri/fFBD.git
cd fFBD
make
```

To check the build, run `make test` (about a minute). It checks every clock on three examples with a full recomputation of the posterior after every proposal, and also runs stepping-stone, the bears example, estimated shift times, heated chains, clades of fossils, rate diffusion, time-scale moves, the node-pair move, tip dating and the summary script, and reports `all tests passed`.

## Quick start

A complete analysis has two steps: choose the clock, then date the tree. Both are shown here on a small real data set.

The quick start uses real data: the 8 living and 14 fossil bears of the RevBayes FBD tutorial (fossils after Heath et al. 2014; branch lengths and standard errors from the tutorial's cytochrome b alignment), in `examples/bears_input.txt`. Every step takes seconds. A tiny simulated set (4 living species, 3 fossils) used by the tests is in `examples/example_input.txt`.

**Step 1. Choose the clock (highly recommended).** Fit the five clock models and list them from best to worst fit ([Choosing the clock](#choosing-the-clock) explains how to read the result):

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

**Step 3. Plot the dated tree with 95% intervals.** Summarize both chains (the first 10% of each is dropped):

```bash
python3 scripts/ffbd_summary.py runs/bears_r1.trees runs/bears_r2.trees --out runs/bears_dated
```

| File | Contents |
|---|---|
| `runs/bears_dated.pdf`, `.png` | The dated tree of living species; each bar is the 95% interval of a node age |
| `runs/bears_dated.tre` | The same tree in NEXUS, node heights at the posterior medians, with `height_median`, `height_mean` and `height_95%_HPD`. It opens in FigTree (Node Bars: `height_95%_HPD`) and in R with `treeio::read.beast`, for `ggtree` and `geom_range` |
| `runs/bears_dated_ages.tsv` | One row per node: its living species, median, mean, 95% interval and width |

![Bears dated by fFBD](examples/bears_dated.png)

*The bears dated by fFBD (two chains, IGR clock). Each bar is the 95% highest posterior density interval of a node age.*

The tree of living species is fixed, so every node has one age per sample and the summary needs no consensus step. Fossils are left out of the summary tree, because their attachments change between samples. Intervals are highest posterior density intervals; `--equal-tail` gives the 2.5 and 97.5% quantiles instead. Matplotlib is needed only for the plot (`--no-plot` skips it).

The next step is your own data. The sections below explain each input ([What you need](#what-you-need)), the options ([Main options](#main-options)) and how to choose the clock and the rate model ([Choosing the model](#choosing-the-model)).

## What you need

This section covers clade dating, the default. Tip dating also needs a matrix of morphological characters ([Tip dating](#tip-dating-td-ffbd-fossils-with-morphological-characters)). An analysis needs three things: a tree of living species with branch lengths and their standard errors, the fossils with their ages and clades, and a few settings (sampling fraction, root age prior, clock). The table lists every input, and the subsections explain the ones that need more.

| Input | Notes |
|---|---|
| Rooted tree of living species | Fixed topology |
| Branch lengths and their standard errors | ML branch lengths on the fixed tree from a **partitioned** model, and how uncertain each one is ([Branch lengths and their standard errors](#branch-lengths-and-their-standard-errors), below) |
| Fossil list | Name, minimum and maximum age |
| Clade constraints | Which fossils belong in which clades; a clade may hold fossils only ([Clades of fossils](#clades-of-fossils)) |
| Crown and stem rules (optional) | Where a fossil may sit relative to a crown group: four rules ([Crown and stem rules](#crown-and-stem-rules)) |
| Node calibrations (optional) | Hard minimum and maximum ages for chosen nodes, the root included ([Node calibrations](#node-calibrations)) |
| Sampling fraction (rho) | Share of living species included |
| Root age prior | `uniform MIN MAX`, `soft MIN MAX SD P` (soft bounds) or `normal MEAN SD` |
| Clock model | Chosen by fitting the five clocks on your phylogram (highly recommended; [Choosing the clock](#choosing-the-clock)), then set with `--clock` |
| Starting tree (optional) | **Built automatically** by `scripts/ffbd_convert.py`. Give your own `initial.nwk` only if you want a particular start |

### Branch lengths and their standard errors

fFBD uses the DNA in a step before the dating: the alignment gives each branch of the fixed tree two numbers, and the dating then works from these numbers instead of the alignment's sites:

- **The branch length**: how much the DNA changed along that branch, in substitutions per site, estimated once by maximum likelihood on the fixed tree (IQ-TREE or RAxML).
- **Its standard error (SE)**: how uncertain that length is.

**What the standard error does.** A branch's expected length is its rate times its duration. fFBD treats the measured length as that expected length plus noise of size SE (a normal distribution). A well-measured branch (small SE) holds its dates tightly: dates and rates must reproduce its length almost exactly. A poorly measured branch, typically a short one backed by few substitutions, has a large SE relative to its length, so its dates can stray from it. With the wrong SEs, the program either trusts noisy branches too much or ignores good ones.

There are two ways to get the SEs.

**1. With the alignment: bootstrap replicates.** This is the same resampling that gives bootstrap support values for clades (Felsenstein 1985), used here for a different purpose: to measure how much each branch length would change if the genes had been sampled again.

1. Make a new alignment of the same size by drawing its columns (sites) at random from the original, with replacement. Some columns appear twice or more, others not at all. Repeat to get 100 or more such alignments, called replicates (the tests used 100 to 500).
2. On each replicate, re-estimate only the branch lengths, on the same fixed tree (IQ-TREE `-te TREE`). The tree itself never changes.
3. The SE of a branch is the standard deviation of its length across the replicates. A branch whose length barely moves between replicates is well measured; one that moves a lot is not.

`scripts/fish_fast.py` does steps 1 and 3; you run IQ-TREE in between:

```
python3 scripts/fish_fast.py prep  aln.fasta tree.nwk out/ boot/ 100 1         # writes the 100 replicates, boot/b0001.fa ...
iqtree2 -s aln.fasta -te out/unrooted.nwk -m GTR+G4 --prefix ML                # ML branch lengths on the fixed tree (use your partition scheme, -p)
# for each replicate: iqtree2 -s boot/b0001.fa -te out/unrooted.nwk -m GTR+G4 --prefix boot/b0001   (use your partition scheme)
python3 scripts/fish_fast.py table aln.fasta tree.nwk ML.treefile boot/ out/   # branch lengths and SEs, in the converter's files
```

No SE is set below 1/L, one substitution over the L sites of the alignment, so that a branch with no changes in any replicate still has some uncertainty.

**Check the total length of the replicates.** The `table` step prints how much the total tree length varies among replicates. The total length sets only the mean clock rate, not the dates, but if it varies a lot it makes every branch look badly measured. This can happen with one rate per gene, when a gene that hardly changes gets a wildly high rate (in one simulated data set of test 7a, the total length varied by 40% and the errors came out about 7 times too large). If it varies by more than about 10%, add `--same-length`: each replicate is then scaled to the total length of the ML tree before the errors are computed.

**2. Without the alignment: the SE rule.** When you have only a phylogram, for example branch lengths from a genome-scale tree pruned to your clade, the SE of a branch of length b is set to sqrt(b / 20,000), and at least 1 / 20,000. This is the spread expected if the branch's substitutions had been counted on 20,000 sites (a Poisson count): longer branches get larger SEs in absolute terms but smaller ones relative to their length.

```
python3 scripts/fish_fast.py rule tree.nwk out/          # rooted phylogram, lengths in substitutions per site
python3 scripts/fish_fast.py rule tree.nwk out/ 50000    # optional: another number of sites
```

On simulated alignments of 23 genes, the SE rule and 100 bootstrap replicates gave equally accurate dates (test 7e). The bootstrap is still the better choice when you have the alignment, because it measures the uncertainty of your own data instead of assuming it.

**Partition the branch lengths.** Fit them by gene and codon position, or with a scheme merged by ModelFinder (IQ-TREE `-p partitions.nex -m MFP+MERGE`). A single model for all sites gets short branches wrong: young nodes come out too old relative to old ones, and their intervals miss the true age more often (test 7f).

### Related work: where other programs get the errors

Replacing the alignment with branch lengths and their errors is an old idea in node calibration, and UFBD (Lim et al. 2026) joined it to the FBD process. What differs among programs is where the errors come from.

| Source of the errors | Used by | Tree prior |
|---|---|---|
| Curvature of the likelihood (Hessian matrix) | multidivtime (Thorne et al. 1998); MCMCtree (dos Reis and Yang 2011), also with IQ-TREE 3 under mixture models (Demotte et al. 2025) | Node calibration |
| Curvature of the likelihood | UFBD, the unresolved FBD process (Lim et al. 2026) | FBD |
| Posterior mean and variance of each branch length | RevBayes with relative time constraints (Szöllősi et al. 2022) | Birth process |
| Bootstrap of the alignment | Wang and Luo (2025), for MCMCtree | Node calibration |
| **Bootstrap of the alignment** | **fFBD** | **FBD** |

### The closest program: UFBD

UFBD (Lim et al. 2026) has the same aim as fFBD: date a fixed tree of living species under the FBD process with many fossils, without recomputing the DNA likelihood at every step. The two were developed independently.

| | UFBD | fFBD |
|---|---|---|
| Fossil placements | Integrated out (the "unresolved" FBD of Heath et al. 2014, with a corrected count of the possible trees) | Sampled, so the output also shows where each fossil attaches |
| Sequence data | Branch lengths and the full curvature matrix (PAML, IQ-TREE), or the alignment itself | Branch lengths and one error per branch, from the bootstrap or a simple rule |
| Clocks | Uncorrelated lognormal and autocorrelated, also one per partition | Exponential, lognormal, gamma, IGR and autocorrelated, compared by marginal likelihood |
| Rates through time | Piecewise, with optional smoothing | Piecewise, at fixed or estimated times, or diffusion, compared by marginal likelihood |
| Species missing from the tree | Assigned to their clades, or a sampling fraction | A sampling fraction |
| No living species, or no tree | Yes | No |
| Largest data sets in the papers | Cetaceans with 535 fossil species (58 hours on 16 cores, one clock for each of 6 partitions) | Simulated tree of 2,478 living species and 1,170 fossils (about 30 minutes per chain on 1 core, one clock) |

UFBD keeps the covariance between branches, which fFBD ignores, and it can place missing species in their clades. UFBD was checked by simulation-based calibration and on three real data sets; the preprint does not test its dates against known ages or other programs. Test 6b does this on our simulated data. Over all 80 data sets, fFBD's ages were closer to the truth on average, also when it used UFBD's looser fossil rule; most of that gap closes if UFBD's better clock is picked after seeing the true ages. **Speed.** The U in UFBD stands for *unresolved* FBD, not for speed. On the same simulated data sets, the median UFBD run took 46 minutes (lognormal clock) or 2.5 hours (autocorrelated clock) on 4 cores; fFBD took 20 minutes on 1 core, and that includes comparing its 5 clocks. That is 2 to 8 times faster with a quarter of the cores (test 8c). On the partitioned vipers and the cetaceans UFBD had not converged after 47.5 hours, and on the large tree (1,153 species) after 142.5 hours, about 6 days; fFBD needs minutes to half an hour per chain. On the same cluster nodes, with 4 chains on 4 cores each, fFBD runs of 500 million proposals were 12 to 48 times faster than UFBD (medians). At that length, though, they met UFBD's strict stopping rule (R-hat at most 1.01, ESS at least 400) in only 40 of 160 runs, mostly with the lognormal clock. Scaled to the length needed for ESS 400, fFBD was still a median 3 to 19 times faster, and faster in 153 of 160 runs. Its autocorrelated clock mixes slowly and needs longer chains (test 8c).

### Why the bootstrap

To our knowledge, fFBD is the first program to use bootstrap errors under the FBD process. The bootstrap needs no derivatives, so it works with any program, substitution model or partition scheme that returns branch lengths. Its price is a hundred or more extra maximum-likelihood fits, run once before the dating. fFBD treats branches as independent; MCMCtree also uses the covariances between them, which the bootstrap replicates contain but fFBD does not use yet.

### The input file

All inputs go in one text file. `examples/example_input.txt` shows every section: the settings, then `tips`, `initial_tree`, `constraints`, `extant_nodes`, `branches` and `terms`. If your inputs are already in RevBayes-style files, `scripts/ffbd_convert.py` builds this file for you.

**You do not need a starting tree.** MCMC needs one valid tree to start from: fossils attached, every constraint, crown or stem rule and calibration satisfied. If the input folder has no `initial.nwk`, the converter builds one:

- each fossil goes on the stem of its clade, at its minimum age;
- crown-rule and daughter-stem fossils go inside the crown, on the stem of its first daughter group;
- a clade of fossils only is built as one small clade and goes, as a unit, on the stem of the smallest constraint with living species that holds it;
- node ages are pushed up wherever a fossil or calibration needs it.

It prints `starting tree built automatically`. `--write-start FILE` saves the tree, and `--auto-start` uses it even when `initial.nwk` exists. The start does not affect the result: from an automatic and from a supplied start, the node ages agree within chain noise (test 8d).

### Crown and stem rules

By default a fossil may attach anywhere in its clade. If you know more, for example that a fossil lies outside the living group (stem) or inside it (crown), these optional rules say so, and the fossil then dates the right node.

Every fossil follows one of four rules. The clade constraint alone gives the first; three optional sections narrow it, each for a node X of the living tree:

| Rule | Where the fossil may attach | Input section | Converter file |
|---|---|---|---|
| **Total group** (default) | Anywhere in its clade: on the stem or inside the crown | none (the clade constraint) | none |
| **Stem** | On the stem of X only, never inside crown X | `stem` | `stem.tsv` |
| **Crown** | Anywhere inside crown X | `crown` | `crown.tsv` |
| **Daughter stem** | Inside crown X but in neither daughter crown: on the stem of one of X's two daughter groups | `daughter_stem` | `daughter_stem.tsv` |

- **Stem.** The clade constraint keeps the fossil in the total group, so it sits on the stem.
- **Crown.** Crown X must then be at least as old as the fossil.
- **Daughter stem.** Use it when a fossil has the features of crown X but none of either daughter group, so it sits near the first split inside X without saying on which side. The daughter groups are the first nodes of the living tree below X on each side (a single living species counts). A fossil may also sit on a side branch of another fossil that hangs from those stems. The rule holds the fossil close to node X, so it acts much like a node calibration: use it only where the evidence rules out both daughter crowns.

Each section is the section name and K, followed by K lines `fossil node`. `fossil` is the tip index and `node` the extant node index (X) used in the input file. The converter reads the files above (fossil name, extant node name) from the input folder. A fossil can have only one rule. The rules only restrict where a fossil can attach; they add no age prior. `examples/example_crown_stem.txt` shows the crown and stem rules, and `examples/bears_daughter_stem.txt` the daughter-stem rule.

### Clades of fossils

Some fossils are known to be closest relatives of each other. A clade of fossils keeps them together wherever they attach on the tree.

A clade constraint may hold fossils only, for example two species of one fossil genus, or a group of fossils that a study places together, as in the figure of a phylogenetic analysis. List the fossils as one constraint, inside the constraint they share with living species. Fossil clades can be nested (a fossil pair inside a larger fossil group). The fossils then always form that clade; where the clade attaches inside its parent constraint, and its ages, are estimated.

- The move `regraft_clade` moves a whole fossil clade to another branch of its parent constraint, as `regraft_global` moves one fossil. Single fossils still move inside their clade.
- Crown, stem and daughter-stem rules of fossils in a fossil clade are checked where the clade attaches. The converter cannot build a starting tree for such fossils; give `initial.nwk` for them.
- Constraints must nest: two constraints either share no tip or one contains the other.
- `examples/example_fossil_clade.txt` holds two fossils that form a clade inside a clade with two living species.
- Validation: test 8e in [VALIDATION.md](VALIDATION.md).

### Node calibrations

Node calibrations are optional hard age limits on a node, as in the node-calibration methods. Most analyses do not need them.

A node of the living tree, the root included, can be held between a minimum and a maximum age. Add a section `calibrations K` followed by K lines `node min max` (extant node index, ages in Ma). The bounds are hard: the node never leaves them, and inside them its age follows the FBD density and the data, with a uniform calibration density. The converter reads them from `calibrations.Rev` in the input folder, one line per node in the RevBayes form `cal_X ~ dnUniform(age_X - MAX, age_X - MIN)` (X = extant node name).

Fossils already date the tree, so most analyses need no calibrations. One case where they help is the root: if the root has few fossils close to it, its age can swing widely between chains or runs. A hard maximum on the root (with the root prior kept) stops that.

## Main options

Options go on the command line after `ffbd run INPUT`. A normal dating run needs only `--prefix`, `--clock`, `--seed` and `--gens`. The rest are for choosing the model, long runs and checks.

| Option | Meaning |
|---|---|
| `--prefix P` | Start of the output file names |
| `--seed S` | Random seed |
| `--gens G` | Number of proposals |
| `--burnin N` | Proposals used to tune moves, not logged |
| `--print N`, `--tree-print N` | How often to log parameters and trees. On large trees print trees rarely (for example every 5 million proposals): writing them is slow (test 8c) |
| `--checkpoint N`, `--resume` | Save progress and continue a run exactly where it stopped |
| `--mode control` | Run without molecular data, to see what the fossils and priors alone imply |
| `--log-rates` | Also log branch rates |
| `--clock exp\|ln\|gam\|igr\|acln` | Clock model. Always set it, after fitting the clocks ([Choosing the clock](#choosing-the-clock)). If omitted, `exp` is used and a warning is printed |
| `--ss K --ss-gens G` | Instead of a normal run, estimate the marginal likelihood of the phylogram by stepping-stone sampling with K+1 powers, to compare clock models |
| `--ss-power fbd` | With `--ss`: put the powers on the FBD density instead, to compare rate models (no shifts, fixed or estimated shifts) |
| `--rate-shifts SPEC` | Rate shifts: fixed times, `grid:K`, `free:K`, windows `lo:hi`, or `mass-extinctions` (The skyline model, below) |
| `--rate-diffusion lambda,mu` | Speciation and/or extinction change smoothly from one interval to the next, with a diffusion parameter estimated from the data (Rate diffusion through time, below) |
| `--heated K` | Run K heated copies of the chain and log the cold one, for posteriors with several peaks (Heated chains, below). Tip dating with moving fossils uses 4 by default; `--heated 1` turns them off |
| `--timescale-move` | Off by default. Adds two moves that stretch or shrink the time scale of the whole tree, or of one clade, with the rates changed the other way. Use it on trees with few, wide calibrations, where chains otherwise stay near their starting ages (Time-scale moves, below) |
| `--pair-move` | Off by default. Adds a move that scales a node and its parent together, with rate x time kept on their branches. Use it when a few node ages mix slowly because a branch between two nodes is nearly zero (Node-pair move, below) |
| `--morph-clock strict\|ln\|igr` | **Tip dating.** The clock of the morphological characters (default `strict`). Do not rely on the default without checking it: fit the three clocks first ([how](TIP_DATING.md#choose-the-clocks-by-fit)). The input comes from `scripts/ffbd_tipdate.py` ([Tip dating](TIP_DATING.md)) |
| `--morph-time none\|trend\|shift` | **Tip dating.** The mean morphological rate changes through time: a steady trend, or one shift at an estimated time (default `none`). Addresses deep root attraction caused by fast early change; needs `cond root` ([when to use it](TIP_DATING.md#let-the-character-rate-change-through-time---morph-time)) |
| `--morph-time-sd S` | Prior of the change: log(rate at the root / rate today) ~ Normal(0, S) (default 1.5) |
| `--dna-terms S` | Shape of each DNA term: `auto` (the default: `poisson` in tip dating, `normal` in clade dating), `normal` (Normal with the bootstrap error) or `poisson` (log-likelihood a ln x - b x, peaked at the observed length; its error grows with the length, as in the exact likelihood). With short alignments the Normal terms pull the DNA clock rate down ([Tip dating](TIP_DATING.md); [Validation 10f](VALIDATION.md)) |
| `--no-dna-pieces` | **Tip dating.** With `--clock exp`, each piece of a living branch split by fossils has its own DNA rate, as in RevBayes (the default; needs the section `dna_tip_of` from `scripts/ffbd_tipdate.py`). This option keeps one DNA rate per branch of the living tree ([Tip dating](TIP_DATING.md)) |
| `--check` | Check internal consistency while running (slow) |
| `--rb-sa-move` | **Testing only; never use for dating.** Imitates the RevBayes sampled-ancestor move `mvCollapseExpandFossilBranch` (validation test 3b). That move is not reversible when fossils have age ranges: it can accept a collapse whose reverse expansion is impossible, so it samples the wrong posterior. The default move is exact |

### Heated chains

Heated chains help a run that gets stuck on one of several possible answers. Most clade-dating analyses do not need them. Tip dating with moving fossils does, and uses them by default (4 copies, `--hottest 0.5 --heat-on all`; [why](TIP_DATING.md#why-heated-chains)).

On a large tree the posterior of estimated shift times can have several separate peaks, and a single chain can stay on one of them. Two chains with different seeds that disagree on the shift times show this. `--heated K` runs K copies of the chain side by side (Metropolis-coupled MCMC). Copy r targets the posterior with the FBD density raised to the power H^(r/(K-1)), H = `--hottest` (default 0.3), so the hotter copies cross between peaks more easily. Every `--swap-every` proposals two neighbouring copies may swap states. Only the cold copy (power 1) is logged, so the output is a sample of the posterior.

| Option | Meaning |
|---|---|
| `--heated K` | Number of copies (1: a single chain, the default except in tip dating with moving fossils) |
| `--hottest H` | Power of the hottest copy, between 0 and 1 (default 0.3; tip dating with moving fossils 0.5) |
| `--heat-on fbd\|all` | Heat the FBD density only (default), or the FBD density and the data terms (default in tip dating with moving fossils) |
| `--swap-every N` | Proposals of each copy between swap attempts (default 1000) |
| `--threads T` | Threads (default one per copy); the output does not depend on it |

- The end of the run prints the swap acceptance between neighbouring copies. If one pair rarely swaps (below about 0.05), the heats are too far apart: add copies or raise `--hottest`. On a tree of thousands of tips the FBD density is very sharp, so neighbouring copies need powers that differ by about 0.01.
- Copies wait for each other at every swap, and a few moves take much longer than the rest on large trees. Use `--swap-every 10000` or more on trees of thousands of tips.
- Heated chains also work with `--ss` (the stepping-stone power multiplies the heats) and with `--checkpoint` and `--resume`.
- A run with K copies does K times the work. Use it when two plain chains disagree, and still run two heated chains with different seeds and check that they agree.
- Validation: test 2e in [VALIDATION.md](VALIDATION.md).

### Time-scale moves (few, wide calibrations)

**The problem.** The phylogram gives the length of each branch, which is rate x time. It cannot tell an old branch with a slow rate from a young branch with a fast one: 10 Ma at a rate of 2 and 20 Ma at a rate of 1 both give 20. The same holds for the whole tree: with every age doubled and every rate halved, the phylogram fits exactly as well. Only the fossils, the calibrations and the priors set the ages.

When these leave a wide range of ages open, a run must visit that whole range. Most of the default moves change one age or one rate at a time. Making one node much older without slowing its rates gives branches of the wrong length, so the step is rejected. Only small steps pass, and a chain can stay near its starting ages for billions of proposals.

**What the option does.** `--timescale-move` changes ages and rates together, for example all ages x 1.2 and all rates / 1.2. No branch length changes, so the phylogram gives no reason to reject the step, and the chain can move from a young tree to an old one in large steps:

- `timescale_tree` does this for the whole tree;
- `timescale_clade` does it inside one clade picked at random.

The fossils, the calibrations and the priors still decide which ages are accepted.

**What it does not do.** It does not change the model, prefer older or younger ages, or add information. It lets the chain reach the ages that the fossils, calibrations and priors support. If the calibrations are wide, the estimate stays uncertain and depends mostly on the priors, and it can be far from the true age. The remedy for that is more fossils or narrower calibrations.

**When to use it.** With few calibrations, all of them wide (for example a root interval and a few node minimums whose maximums are 3 to 4 times the minimum), and precise branch lengths. With many fossils or narrow calibrations the default moves mix well and the option is not needed.

**How to tell that a run needs it.** Start two chains from trees with different root ages, for example near each end of the root prior. If they give different ages, use the option, then check that they agree and that the root-age effective sample size (ESS) is at least 200. Two chains from the same start are not enough: both can stay near that start and agree with each other. A root-age ESS far below that of the likelihood is another sign.

| Option | Meaning |
|---|---|
| `--timescale-move` | Both moves (the same as `--timescale-move both`) |
| `--timescale-move tree` or `clade` | Only one of the two |

- **Example.** On a simulated 150-species tree with 8 wide calibrations, chains without the option, started at a root of 27 or 85, stayed near there (30 and 85) for 2 billion proposals, with root ESS 7 to 40. With it, chains from both starts agreed (root about 75, 95% interval about 61 to 88) and the root ESS was 623 to 642. The true root age was 30: the chains agree on what the model and these wide calibrations give, which here is far from the truth (test 8f in [VALIDATION.md](VALIDATION.md)).
- **Cost.** About 20% more run time per proposal on a 150-species tree. Without the option the moves are never proposed, and runs are byte-identical to runs of a build without them (test 2f).
- **Details.** `timescale_tree` multiplies every free node age by a factor c and divides every branch rate, the mean rate and the FBD rates (constant-rate model) by c. `timescale_clade` also keeps rate x time on the branch above the clade. In tip dating with one DNA rate per piece, the piece rates are not rescaled. A proposal is rejected if it would cross a fossil age, a node bound or the root prior.
- **Validation:** tests 2f (simulation-based calibration, exact check, default unchanged), 3c (MrBayes and RevBayes) and 8f in [VALIDATION.md](VALIDATION.md).

### Node-pair move (nodes joined by a very short branch)

**When to use it.** Use `--pair-move` when the ESS of one or two node ages stays low while the rest of the tree has converged, and the input tree joins those nodes by a branch of nearly zero length (for example 1e-6 substitutions per site). This happens most often among young nodes of large trees, in a near-polytomy that the tree-building program resolved with an almost zero branch.

**Why it is needed.** The phylogram holds the number of substitutions on that branch near zero, so the two nodes must stay nearly the same age: one cannot move far from the other without a very low or very high rate on the short branch. Moves that change one node at a time therefore barely move the pair, and its age mixes slowly.

**What it does.** `node_pair_coupled` picks a node v of the living-species tree and its parent p in that tree (not the root) and multiplies both ages by a factor c. The rate of every living-species branch at v or p is changed so that its rate x time stays the same, as in `node_slide_coupled`, so the phylogram terms do not change. Fossil attachment points between v and p keep their ages. The proposal is rejected if a node would fall below one of its children, leave a node bound, or reach the root. The move changes how the chain moves, not the model: without the flag, output is byte-identical to a build without the move.

- **Cost.** One more move, about as cheap as `node_slide_coupled`.
- **Validation:** test 2g in [VALIDATION.md](VALIDATION.md) (default unchanged, cache check after every proposal, same posterior with and without the move).

## Tip dating (TD-fFBD): fossils with morphological characters

*TD-fFBD below: tip dating in fFBD.*

In clade dating (CD-fFBD) a fossil has an age but no characters, and a clade constraint says where it sits. In tip dating (TD-fFBD) fossils scored for morphological characters come in as tips with their own branches, as in total-evidence ("tip-dated") FBD. Design, model and limits: [TIP_DATING.md](TIP_DATING.md).

**What you give.** Unlike other tip-dating programs, TD-fFBD does not take a total-evidence matrix. You give two separate inputs:

- **the tree of the living species from genomic data**: a phylogram with bootstrap trees, or a topology plus the alignment, or the alignment alone (TD-fFBD's script then estimates the tree from the DNA only). It stays fixed during the run;
- **a morphological matrix**: the fossils and some living species.

TD-fFBD reads the characters at every step (the exact Mk likelihood, as RevBayes) and moves each fossil on the fixed tree: where a fossil sits comes from its characters and the FBD prior together. Clade constraints (optional) keep unstable fossils, for example those with much missing data, inside a clade. Date several genomic trees to include the uncertainty of the living species' topology.

**Run it.** `scripts/ffbd_tipdate.py` builds the input; `ffbd run` dates it:

```
python3 scripts/ffbd_tipdate.py --taxa taxa.tsv --morph morph.nex --living-tree genomic.nwk --living-boot boot.nwk \
        --outgroup OUT1 --constraints clades.tsv --cond root --root-prior uniform 55.8 64 --rho 0.9 --out input.txt --work work
./ffbd run input.txt --prefix runs/td_r1 --clock igr --morph-clock igr --seed 1 --log-fossils
```

A ready input for the bears is `examples/bears_tipdate_free.txt` (about 30 s). The bears are a software check only: their only DNA is cytb, one mitochondrial gene (saturation; no nuclear DNA), so their tree of living species is not a genomic tree.

| Option | What it does |
|---|---|
| `ffbd_tipdate.py --living-tree T.nwk --living-boot B.nwk` | The genomic phylogram of the living species and its bootstrap trees (the error of each edge is the SD of its length) |
| `ffbd_tipdate.py --living-tree T.nwk --dna D --dna-parts P.nex` | A genomic topology; branch lengths and bootstrap errors from the alignment (gene x codon-position partitions) |
| `ffbd_tipdate.py --dna D --dna-parts P.nex --outgroup O` | The maximum-likelihood tree of the DNA alone (IQ-TREE), never a combined DNA + morphology tree |
| `ffbd_tipdate.py --constraints C.tsv` | Clades (name, comma-separated taxa) that keep fossils inside them |
| `ffbd_tipdate.py --fossils placed` | Placed-fossil option: fossils fixed where a combined DNA + morphology tree puts them; with `--morph-likelihood profile\|normal` the characters are not read during the run. Faster; use only when run time is the bottleneck, and check the placements first |
| `ffbd run --morph-clock strict\|ln\|igr` | The clock of the morphological characters. [Choose it by fit](TIP_DATING.md#choose-the-clocks-by-fit); do not rely on the default `strict` without checking it |
| `ffbd run --morph-time shift` | Lets the character rate change through time, against [deep root attraction](TIP_DATING.md#deep-root-attraction-check-the-deep-ages) |
| `ffbd run --log-fossils` | Logs each fossil's age and whether it is a sampled ancestor |

**Warning: deep root attraction.** Tip dating, TD-fFBD included, can make the root and the deepest nodes much too old (Arcila et al. 2015; named by Ronquist et al. 2016), even when the fossil placements are right. Compare the deep ages with CD-fFBD on the same fossils. If they are much older, let the character rate change through time ([`--morph-time shift`](TIP_DATING.md#let-the-character-rate-change-through-time---morph-time)): it deals with one cause, characters that changed faster early on. In simulations with such an early burst it cut the mean root error from 15-21% to 6-7%, and the fossils kept their placements. Report the ages and fossil placements with and without it. A maximum age for the root is not a cure. Steps: [Deep root attraction](TIP_DATING.md#deep-root-attraction-check-the-deep-ages).

**Tested so far:** see [question 10](#10-does-tip-dating-give-the-ages-of-full-total-evidence-fbd-fossils-with-morphological-characters-as-tips) of the validation.

## The model

The model has three parts. The FBD process describes how lineages split, die out and leave fossils. The clock describes how fast the DNA changes on each branch. The phylogram is the data that ties the two together. In detail:

- Fossilized birth-death process with sampled ancestors, conditioned on the root age (or the origin). Rates are constant by default, or piecewise-constant between shift times, fixed or estimated (skyline FBD, below). The density matches RevBayes 1.3.2 `dnBDSTP` (with `timeline` when there are shifts) inside `dnConstrainedTopology`.
- Fossil ages are uniform within their windows.
- Conditioning is on the root (or origin) time only, as RevBayes `condition="time"`: the density is not divided by the probability that the lineages survive and are sampled.
- Root priors: normal, uniform, soft-bound uniform (`root_prior soft MIN MAX SD P`), offset exponential (`root_prior offsetexp MIN MEAN`), or offset lognormal (`root_prior offsetlognormal MIN MU SIGMA`: MIN + LogNormal(MU, SIGMA), MU and SIGMA on the log scale, as in BEAST2 with an offset), or scaled beta (`root_prior beta MIN MAX A B`: MIN + (MAX - MIN) x Beta(A, B), hard bounds with a peak inside them). The origin prior (origin conditioning) is uniform only. A soft bound has probability P inside [MIN, MAX], spread uniformly, and 1 - P outside, split equally between two half-normal tails with standard deviation SD. This differs from RevBayes 1.3.2, whose soft bound weights the tails by 1 - P/2: that density does not integrate to 1, and puts 36% of the prior outside the bounds for P = 0.95 instead of 5%.
- Data: for each branch, observed length ~ Normal(rate x time, standard error) (in tip dating the term is Poisson-shaped by default; `--dna-terms`). The two branches at the root share one observation.
- Rate x time is what the data fix. Ages and rates can trade off against each other: older ages with slower rates fit the phylogram equally well. Only the fossils, the calibrations and the priors fix the time scale. When they hold it loosely, run with `--timescale-move` ([Time-scale moves](#time-scale-moves-few-wide-calibrations)). The option changes the moves of the sampler, not the model.

### The clock model (rate changes across branches)

The molecular substitution rate can differ from branch to branch, so lineages and clades can evolve at different speeds. There is no built-in trend through time.

- One rate per branch of the living-species tree, with mean rate m ~ Exp(10). Five clock priors (`--clock`):
    - `exp`: each rate ~ Exponential(mean m).
    - `ln`: uncorrelated lognormal, mean m.
    - `gam`: each rate ~ Gamma(shape k, mean m).
    - `igr`: independent gamma rates as in MrBayes; the rate variance shrinks on longer branches.
    - `acln`: autocorrelated lognormal; each branch's rate is centered on its parent branch's rate, with variance growing with branch duration.
- The clock with the best fit can be chosen by marginal likelihood (`--ss`; test 7c).

### The skyline model (rate changes through time)

Speciation, extinction and fossil sampling can change through time at shift times, fixed or estimated from the data. At any time they are the same for all lineages alive, so they do not differ across clades. This is skyline FBD, as in BEAST2, RevBayes `dnBDSTP(timeline=...)` and MrBayes 3.2. Add one line to the input (or use `--rate-shifts` on the command line, which overrides it):

```
rate_shifts 66 201.3
```

- K times in Ma, strictly increasing, give K+1 intervals; interval 1 is the youngest. Each interval has its own lambda, mu and psi.
- `shift_rates lambda,mu` lets only those rates change; a rate left out (here psi) is shared by all intervals.
- Each free rate ~ Exponential(rate 10), as in the constant model, with no smoothing between intervals: an interval with few nodes or fossils stays close to the prior. To link the intervals, see [Rate diffusion through time](#rate-diffusion-through-time-a-diffusion-parameter-for-speciation-and-extinction).
- rho applies at the present only; there are no mass extinctions or extra sampling at the shifts.
- The log gets one column per interval: `speciation_rate[1]`, `extinction_rate[1]`, `psi[1]`, ... (youngest first).
- Without shifts the output is byte-identical to the constant-rate model. With 2 shifts a run takes about 60% longer per proposal.
- Validation: test 1b in [VALIDATION.md](VALIDATION.md) (density equals RevBayes on 740 states, cache check, prior recovery, simulation-based calibration).

**Estimated shift times.** The shift times can be parameters of the model:

| `--rate-shifts` | Shift times |
|---|---|
| `66,201.3` | Fixed (as above) |
| `free:K` | K times estimated anywhere in a window, ordered; prior uniform (density K!/W^K). Window: `--shift-window lo,hi`, default 0 to the oldest fossil's minimum age |
| `60:72,195:207` | One time estimated in each window, prior uniform on the window (windows must not overlap). A plain number in the list stays fixed |
| `mass-extinctions` | Fixed at the major extinction events younger than the oldest fossil: K-Pg 66.0, end-Triassic 201.4, end-Permian 251.902, end-Devonian 358.9, Late Devonian (Frasnian-Famennian) 371.1, end-Ordovician 443.8 Ma (ICS chart) |

- Three moves change the times. `shift_time` slides one time or redraws it between its neighbours. `shift_data` proposes a time where the fossils and the tree make a change in fossil sampling likely, and can redraw the fossil-sampling rates of the two intervals with it. `shift_relocate` (`free:K`, K of 2 or more) takes one shift out and puts it back anywhere in the window, so a shift can jump over the others. Each move has weight 5 per estimated time. All are exact Metropolis-Hastings moves. The log gets `shift_time[1]`, ... (youngest first).
- When fossil sampling may change at the shifts, an estimated shift tends to land on a rich fossil bed, where many fossils date to a short interval, rather than on a change in speciation or extinction. With `shift_rates lambda,mu` fossil sampling stays the same in every interval, so the shifts are about speciation and extinction only.
- **Fossils with one identical point age.** With `free:K`, K of 2 or more, two shifts can close in around an age that many fossils share, with a very high fossil-sampling rate between them. The marginal likelihood then keeps rising with K, although the shifts say nothing about the dates. Check the gaps between the `shift_time` columns; if two times stay together, use fixed times, `free:1`, or `shift_rates lambda,mu`, or give the fossils their age ranges.
- Each extra shift adds an interval with three more rates. Choose the number of shifts by marginal likelihood ([Choosing the rate model](#choosing-the-rate-model)), not by adding shifts until the dates stop changing.
- Validation: tests 1c and 2d in [VALIDATION.md](VALIDATION.md) (exact numerical integration, simulation-based calibration, recovery of the number of shifts).

### Rate diffusion through time (a diffusion parameter for speciation and extinction)

Rate diffusion is one more rate model for dating: speciation and extinction change gradually through time, and the data say how fast. Like the skyline model, it shapes the tree prior, which affects the node ages and where each fossil attaches within its constraint. It is the diffusion idea of Quintero et al. (2025), applied to the rates of the whole clade.

In the skyline model above, each interval has its own rates and they are unrelated: with many intervals, an interval with few nodes or fossils just returns its prior. With `--rate-diffusion`, each interval starts from the rate of the interval before it:

- **The model.** Going from the oldest interval to the youngest, the log of a rate takes a random step at each interval. The step has a mean (the **drift**, alpha, per Myr) and a spread (the **diffusion**, sigma, per square root of Myr). A large sigma means the rate changes fast and erratically; a sigma near 0 means it is nearly constant or follows a steady trend. A positive drift means the rate rises towards the present. This is a geometric Brownian motion, the same process as in Quintero et al. (2025).
- **What is estimated.** One sigma and one drift for speciation, and one of each for extinction, together with the rates of every interval and the dates. Sigma is not fixed: its prior is exponential and the data update it. `--diffusion-sigma X` fixes it at X if you prefer.
- **Fossil sampling** (psi) does not diffuse. It keeps one independent value per interval, or one shared value with `--shift-rates lambda,mu`, as in the paper.

```
./ffbd run input.txt --prefix run1 --clock gam --rate-shifts grid:9 --shift-window 0,90 --shift-rates lambda,mu --rate-diffusion lambda,mu
```

| Option | Meaning |
|---|---|
| `--rate-shifts grid:K` | K fixed shift times, equally spaced over the window (`--shift-window lo,hi`, default 0 to the oldest fossil's minimum age). Any list of fixed times also works |
| `--rate-diffusion lambda,mu` | Which rates diffuse: `lambda`, `mu` or both. Input keyword: `rate_diffusion` |
| `--diffusion-prior R,S` | Priors: sigma ~ Exponential(rate R), drift ~ Normal(0, sd S). S = 0 means no drift. Default: R = sqrt(span) and S = 1/span, where span is the oldest shift time. With these, diffusion and drift are each expected to change a rate by a factor of about 2.7 over the whole grid, for a clade of any age |
| `--diffusion-sigma X` | Fix sigma at X instead of estimating it |

- **Details.** The oldest interval has the usual Exponential(rate 10) prior. The step between two intervals is measured between their midpoints; the oldest interval has no upper end and is placed at its lower end.
- **Fixed shift times only.** The grid is fixed; `free:K` and windows cannot be combined with diffusion.
- **The log** gets `diffusion_speciation`, `drift_speciation`, `diffusion_extinction` and `drift_extinction`, next to the rates of each interval.
- **Model choice.** Diffusion, independent intervals and constant rates can be compared by marginal likelihood (`--ss K --ss-power fbd`, [Choosing the rate model](#choosing-the-rate-model)).
- Without `--rate-diffusion` the output is byte-identical to a run of a build without the diffusion model (test 9a).

**For dating.** Choose it by marginal likelihood against constant rates and independent intervals ([Choosing the rate model](#choosing-the-rate-model)). In the tests it gave dates and fossil placements as accurate as the other rate models ([question 9](#9-does-the-rate-diffusion-model-change-the-dates-or-the-fossil-placements)).

**Also a downstream test of the rise and fall of clades.** The same model can be used to ask whether speciation, extinction and diversity rose or fell through time, the question of Quintero et al. (2025). That use is hypothesis testing about diversification, not dating; it has its own page, with how to run it, its tests (including the trees of Quintero et al.), its limits, and whether testing hypotheses on trees dated with the same model is circular: [Rise and fall of clades](RISE_AND_FALL.md).

## Choosing the model

The clock and the rate model are both chosen by marginal likelihood, estimated by stepping-stone sampling (`--ss`) on the phylogram being dated.

### Choosing the clock

**Highly recommended before dating: choose the clock by fit.** fFBD has five clock models (`--clock`), and the clock can move the dates even when the data stay the same (test 7b: the root of the vipers from 42 to 71 Ma across the five clocks). Fit all five on your own phylogram, then date with the best one.

| Clock | Each branch rate |
|---|---|
| `exp` | Exponential around the mean rate |
| `ln` | Lognormal around the mean rate (uncorrelated) |
| `gam` | Gamma around the mean rate |
| `igr` | Gamma whose spread shrinks on longer branches (independent gamma rates, as in MrBayes) |
| `acln` | Lognormal around the rate of its parent branch (autocorrelated) |

To choose one, estimate the marginal likelihood of each by stepping-stone sampling (`--ss K`, with K+1 powers between posterior and prior), then keep the highest. Step 1 of the [quick start](#quick-start) shows the commands; on the example this takes a few seconds per clock.

- **Reading the result.** A difference of more than about 5 log units is strong evidence for the better clock. Smaller differences mean the data hardly prefer one clock; report the dates under the top two clocks.
- **Settings for real trees.** Use many more proposals per power, for example 64 powers, each with 250 million proposals after 50 million of burn-in. Repeat with a second seed to check that the estimate is stable.

### Choosing the rate model

A rate model says whether speciation, extinction and fossil sampling stayed constant or changed at certain times. Like the clock, it is chosen by fit.

Rate models (no shifts, K estimated shifts, fixed or preset shifts, rate diffusion) are compared by the marginal likelihood of the whole model, including the FBD density of the tree and fossils. Use `--ss K --ss-power fbd`: the stepping-stone powers go on the FBD density, while the phylogram stays at full weight. Everything else has the same prior in every rate model, so differences of `stepping_stone` in `PREFIX.ml.tsv` are log Bayes factors between rate models. (The default `--ss-power data` puts the powers on the phylogram; that compares clocks, not rate models.) A difference above 3 log units is strong support, above 5 very strong (Kass and Raftery 1995). Run two replicates of each model; they should agree within about 1 log unit, or the run needs more powers or more proposals per power. On trees of thousands of species, use many more proposals per power: on simulated trees of 1,153 and 2,478 living species, 65 powers of 250 million proposals took 2.3 to 3.4 h per clock on one cluster core, and two seeds still differed by 10 log units, against 93 between the exponential and lognormal clocks (test 8c).

```
for m in none free:1 free:2 free:3 mass-extinctions; do
  ./ffbd run input.txt --prefix ss_${m/:/} --clock gam --burnin 1000000 --rate-shifts $m --ss 100 --ss-power fbd --ss-gens 2000000 --ss-burn 200000 --ss-every 1000
done
```

On large trees the FBD density changes steeply near full power, so they need many more powers and longer runs per power than small ones (several hundred powers on thousands of tips). Check that the replicates agree before comparing models.

## Validation: how fFBD was tested

fFBD is new code, and it replaces the DNA with a phylogram. Both need to earn trust. This section explains the validation in plain language, as the ten questions of the [short answers](#does-it-work-short-answers). For each one: why it matters, how it was tested, and the answer.

Questions 1 to 3 check that the program is correct. Questions 4 to 6 compare fFBD's dates with those of the three other ways to date a tree with fossils: full-DNA FBD (question 4), node calibration on a phylogram (question 5) and Bayesian node calibration from the DNA (question 6). Questions 7 to 9 cover what else changes the dates, large trees, and the rate diffusion model. Question 10 tests the tip-dating mode (TD-fFBD), where fossils with morphological characters are tips, against full total-evidence FBD. What rate diffusion says about the rise and fall of clades is a comparative analysis on the dated tree, tested on its own page, [Rise and fall of clades](RISE_AND_FALL.md).

- All numbers, per-test details and result files are in [VALIDATION.md](VALIDATION.md) and `validation/`, with the same test numbers as here.
- The validation follows the standard recipe for Bayesian software (Cook et al. 2006; Talts et al. 2018; Mendes et al. 2025) and for FBD simulation studies (Heath et al. 2014; Barido-Sottani et al. 2019).

**In this section.** Two notes on how the tests were built, then the ten questions:

- [Where the math comes from: published FBD equations, re-coded in C++](#where-the-math-comes-from-published-fbd-equations-re-coded-in-c)
- [The three kinds of input used in the tests: no data, a phylogram, or the full DNA](#the-three-kinds-of-input-used-in-the-tests-no-data-a-phylogram-or-the-full-dna)
- [1. Is the math right? fFBD and RevBayes score the same trees, term by term](#1-is-the-math-right-ffbd-and-revbayes-score-the-same-trees-term-by-term)
- [2. Does fFBD recover values we already know? Simulated data where the truth is known](#2-does-ffbd-recover-values-we-already-know-simulated-data-where-the-truth-is-known)
- [3. Do MrBayes and RevBayes give the same ages as fFBD? Same tree, same fossils, no DNA](#3-do-mrbayes-and-revbayes-give-the-same-ages-as-ffbd-same-tree-same-fossils-no-dna)
- [4. Does replacing the DNA with a phylogram change the dates? fFBD against full-DNA FBD on the same genes](#4-does-replacing-the-dna-with-a-phylogram-change-the-dates-ffbd-against-full-dna-fbd-on-the-same-genes)
- [5. Is fFBD more accurate than other phylogram-based dating methods? fFBD against RelTime, treePL, chronos and MD-Cat on the same phylogram](#5-is-ffbd-more-accurate-than-other-phylogram-based-dating-methods-ffbd-against-reltime-treepl-chronos-and-md-cat-on-the-same-phylogram)
- [6. Is fFBD as accurate as Bayesian node calibration from the DNA? fFBD from the phylogram against MCMCtree and MrBayes from the alignment](#6-is-ffbd-as-accurate-as-bayesian-node-calibration-from-the-dna-ffbd-from-the-phylogram-against-mcmctree-and-mrbayes-from-the-alignment)
- [7. Which choices change the dates most? The genes, the clock model, the sampling fraction](#7-which-choices-change-the-dates-most-the-genes-the-clock-model-the-sampling-fraction)
- [8. Does it converge and stay fast on trees of thousands of species?](#8-does-it-converge-and-stay-fast-on-trees-of-thousands-of-species)
- [9. Does the rate diffusion model change the dates or the fossil placements?](#9-does-the-rate-diffusion-model-change-the-dates-or-the-fossil-placements)
- [10. Does tip dating give the ages of full total-evidence FBD? Fossils with morphological characters as tips](#10-does-tip-dating-give-the-ages-of-full-total-evidence-fbd-fossils-with-morphological-characters-as-tips)

### Where the math comes from: published FBD equations, re-coded in C++

fFBD does not call RevBayes, BEAST2 or MrBayes. Its likelihood is a new C++ implementation (`ffbd.cpp`), written with the help of an AI coding assistant (Claude, Anthropic), of published equations:

- **FBD density.** The FBD process with sampled ancestors and a sampling fraction of living species: Stadler (2010, Theorem 1), Gavryushkina et al. (2014) and Heath et al. (2014). The functions E(t) (probability that a lineage leaves no sampled descendant) and D(t) (probability density of the observed subtree along a lineage) use the same closed forms as RevBayes `dnBDSTP` (Höhna et al. 2016). This is the `FBD` structure in `ffbd.cpp`.
- **Skyline FBD.** Piecewise-constant rates between shift times, with E and D continuous at each shift: Stadler et al. (2013) and Gavryushkina et al. (2014). This is the `SkyFBD` structure.
- **The rest of the model.** Fossil ages are uniform in their windows. Branch lengths are Normal(rate x time, standard error). The clock priors are standard densities.

**How it was checked.** The math was checked directly, not only by whether final dates agree:

1. **Against an independent implementation, term by term.** On fixed trees and parameter values, each term was compared with RevBayes 1.3.2: tree density, root prior, rate priors, branch-length terms and fossil windows.
    - Constant rates: 17 states of the bears, largest difference 2e-9 (test 1).
    - Rate shifts: 740 states of 7 to 152 tips, largest difference 8e-12 (test 1b).
    - Clock priors: densities match scipy to rounding error (test 7c).
2. **Against exact answers that do not depend on any program.**
    - An analytic 3-species prior (test 2c).
    - Exact numerical integration over estimated shift times (test 1c).
    - A 50-digit evaluation of the cases where fFBD and RevBayes disagree, when a shift time equals a node age; it agrees with fFBD (test 1b).
3. **Sampling, by simulation-based calibration.** The data were simulated by separate programs: `ffbd_sim` (tests 2a, 2d, 2e) and `scripts/sim_study.py` (test 2b, trees of 2 to 8,056 living species), with and without shifts.
4. **Against MrBayes,** an independent program, on the same prior (test 3a: done on the bears and the vipers).

**Not yet done:** a line-by-line review of the code against each equation, by someone who did not write it. Exact agreement with RevBayes over more than 750 states makes an error in the math unlikely. It cannot rule out an error that fFBD shares with RevBayes's formulation; the exact checks in point 2 rule that out only for the cases they cover.

### The three kinds of input used in the tests: no data, a phylogram, or the full DNA

Each test gives the programs one of three kinds of input, so that each part of the model can be checked on its own.

fFBD's data are a **phylogram** estimated from the DNA: the branch lengths of the fixed tree of living species, in substitutions per site, each with a standard error ([how they are made](#branch-lengths-and-their-standard-errors)). The dating works from these numbers, not from the alignment's sites. Each test is labeled by what it uses:

- **No data**: fossils and priors only. This isolates the tree and fossil part of the model, where programs differ most.
- **Phylogram**: branch lengths and standard errors, estimated from DNA or simulated.
- **DNA**: the full alignment, analyzed by RevBayes or MrBayes as the reference. fFBD then gets a phylogram estimated from that same DNA.

The real data are the 8 living and 14 fossil bears of the RevBayes tutorial, and the published data sets listed under [question 4](#4-does-replacing-the-dna-with-a-phylogram-change-the-dates-ffbd-against-full-dna-fbd-on-the-same-genes). All other tests use simulated data.

### 1. Is the math right? fFBD and RevBayes score the same trees, term by term

**In short.** Yes. For the same tree and the same values, fFBD and RevBayes give the same probability, to within rounding error.

**Why it matters.** Every result rests on the probability of a dated tree given the fossils and branch lengths. A small error there biases everything.

**How it was tested.** *Phylogram.* Fixed trees and parameter values were scored by fFBD and by RevBayes, the established FBD program, term by term: tree density, root prior, rate priors, branch-length terms and fossil windows. 17 states of the bears; 740 more states of examples, bears and simulated trees for the FBD density with rate shifts.

**Answer.** The totals match to within 2e-9, which is rounding error (test 1). With rate shifts the density matches RevBayes to within 8e-12 (test 1b). With estimated shift times, the posterior of the times and the marginal likelihood match exact numerical integration (test 1c).

### 2. Does fFBD recover values we already know? Simulated data where the truth is known

**In short.** Yes. On hundreds of simulated data sets, from 2 to 8,056 living species, fFBD's results hold the true values as often as they should.

**Why it matters.** Correct probabilities are not enough; the sampler also has to explore them correctly. Bugs in proposals or bookkeeping show up only here.

**How it was tested.** *No data, and simulated phylograms.* Hundreds of data sets were simulated from the model with known true values, using separate simulation code. If the sampler is correct, the true value falls at a random position among the posterior samples, so its rank is uniform. This is simulation-based calibration (SBC).

- **2a.** Small trees, 500 replicates in each of 3 settings, 13 quantities.
- **2b.** Realistic trees, 500 replicates of 2 to 8,056 living species and up to 15,838 fossils, 9 quantities.
- **2c.** A 3-species case with an exact answer.
- **2d.** Rate shifts: simulation-based calibration with estimated shift times (6 settings, 1,000 replicates each), and recovery of the number of shifts by marginal likelihood on 90 simulated trees.
- **2e.** Heated chains: simulation-based calibration (4 settings, 1,000 replicates each, then 2,000 more in each of the 2 settings with the most failures), and heated against plain chains on one data set (20 runs each).
- **2f.** Time-scale moves (`--timescale-move`): simulation-based calibration with every clock (7 settings, 500 replicates each), the exact 3-species check of 2c, and a check that default runs are unchanged.

**Answer.** All passed. In 4 of the first 9 heated-chain runs one quantity fell below the threshold; a larger repeat with new seeds and the direct comparison with plain chains found no difference ([VALIDATION.md](VALIDATION.md), test 2e). The time-scale moves passed too (2f). One fossil age leans slightly young in some settings with or without them: an open check of the default sampler. Rate diffusion has its own question ([question 9](#9-does-the-rate-diffusion-model-change-the-dates-or-the-fossil-placements)).

### 3. Do MrBayes and RevBayes give the same ages as fFBD? Same tree, same fossils, no DNA

**In short.** Yes for MrBayes, once one of its moves is switched off. On the bears, fFBD and MrBayes 3.2.7 give the same node ages, fossil ages and sampled ancestors when MrBayes's tree move `ExtSprClock` is off, and both match the exact answer in small cases. MrBayes with its default moves and RevBayes 1.3.2 with fossil age ranges are both biased, in opposite directions. With one age per fossil and without its move `mvNNI`, RevBayes matches the exact answer too, and on 26 larger simulated trees it agrees with fFBD (951 node ages, mean difference -0.01%). On the vipers, with one age per fossil, fFBD and RevBayes agree (mean node difference +0.13%; 23.09 sampled ancestors in both), and on the cetaceans with one fossil per age (54 fossils) they agree on node ages (RMS z 0.96), on fossil placements (0.006 apart per fossil, less than between two RevBayes chains) and on sampled ancestors (40.19 and 40.20); MrBayes's two runs on the vipers disagree with each other, so they give no verdict.

**Why it matters.** Two programs written from the same equations can still share a mistake in the way they move through tree space. Agreement between independent code is strong evidence.

**How it was tested.** *No data.* fFBD, MrBayes 3.2.7 and RevBayes 1.3.2 get the same fixed tree of living species, the same fossils with age windows, and the same fixed speciation, extinction, fossil sampling and root age (test 3a). With no data, all three should give the same node ages and the same number of sampled ancestors, meaning fossils that sit directly on a branch rather than on a side branch. Test 3b reruns both programs with one age per fossil, and test 3c repeats both with `--timescale-move`.

| Data set | fFBD against MrBayes, `ExtSprClock` off | fFBD against RevBayes, age ranges | fFBD against RevBayes, one age per fossil |
|---|---|---|---|
| Small cases with an exact answer | Both match it | RevBayes off by up to 1.3 Myr | Both match it |
| Bears, crown age (fFBD 23.37 Ma) | Same: 23.38 | RevBayes 26.35 | Not run |
| Vipers, crown Viperidae (fFBD 40.87 Ma) | 40.90, but MrBayes's two runs disagree (no verdict) | Not compared (two fossil ranges reach 0 Ma) | Same: 40.93; all 97 nodes agree |
| Cetaceans | Not possible (MrBayes has no origin) | Not run | Same, with one fossil per age (54 fossils): 40.19 and 40.20 sampled ancestors, node ages RMS z 0.96. Not compared with all 448 fossils (RevBayes needs about 50 days per chain) |

**Answer.** On the bears, with a phylogram, the node ages of RevBayes and fFBD differ by 9% at the median, far more than two RevBayes chains differ from each other (1.2%). The probabilities are identical (question 1), fFBD recovers known values (question 2), and MrBayes, written independently, agrees with fFBD on the same prior ([test 3a](VALIDATION.md#3a-ffbd-mrbayes-and-revbayes-on-the-same-prior)). MrBayes agrees only with its move `ExtSprClock` switched off: with it on, the bear nodes come out up to 2.4 Myr too young, and in small cases the error reaches 1.5 Myr. Two RevBayes moves explain the RevBayes differences. `mvCollapseExpandFossilBranch` is not reversible when fossils have age ranges (test 3a). `mvNNI` samples node ages that are too old when there are sampled ancestors: in seven small cases with an exact answer, fFBD matched it every time, and RevBayes matched it with four or more fossils only without this move ([test 3b](VALIDATION.md#3b-ffbd-and-revbayes-with-one-age-per-fossil)). Neither the RevBayes nor the MrBayes developers have yet confirmed these faults. BEAST2 is not used, because it cannot hold the tree of living species fixed while fossils move.

### 4. Does replacing the DNA with a phylogram change the dates? fFBD against full-DNA FBD on the same genes

**In short.** Hardly, on simulated DNA: the true ages fall inside fFBD's 95% intervals almost as often with a phylogram as with exact branch lengths. On the published bears and vipers, fFBD gives the ages of full-DNA FBD.

**Why it matters.** This is the question that matters most in practice. The shortcut is what makes fFBD fast, so it must not change the answer.

**How it was tested.**

- **4a. Same DNA, same model.** *DNA vs phylogram.* RevBayes runs full-DNA FBD on the alignment of a published FBD analysis. fFBD gets the phylogram estimated from that same alignment, with the same tree, fossils, priors, clock and substitution model. Every fossil gets one age, the midpoint of its range, in both programs, because RevBayes 1.3.2 cannot sample sampled ancestors correctly when fossils have age ranges ([details](VALIDATION.md#4a-ffbd-against-full-dna-fbd-on-published-data-sets)).
- **4b. Simulated DNA, known true ages.** *Phylogram from simulated DNA.* 100 simulated trees of 30 to 120 species, with DNA simulated on them, analyzed exactly as for real data.
- **4c. Published ages.** *Phylogram.* fFBD's dates for the same data sets against the dates in the original papers. Not like for like, because those analyses used other programs, clocks and priors.

**Answer.**

- **4a.** Bears and vipers: node by node against full-DNA FBD in RevBayes. Cetaceans: RevBayes cannot finish a run with 448 fossils in the cluster's 48-hour limit, so the published BEAST2 ages of crown Cetacea are the reference, against fFBD with the published strict clock. The other four data sets were not run.

    | Data set | Reference | Living species | Fossils | Full-DNA FBD | fFBD | Difference |
    |---|---|---|---|---|---|---|
    | Bears | Heath et al. 2014 | 8 | 14 | root 20.2 Ma | 20.2 Ma | median node +2.1%; 7 of 7 nodes inside the DNA 95% HPD |
    | Vipers, one model | Šmíd and Tolley 2019 | 98 | 28 | root 42.1 Ma | 41.2 Ma | median node +1.3%; 97 of 97 inside |
    | Vipers, 13 partitions | the same | 98 | 28 | root 45.9 Ma | 45.6 Ma | median node +0.1%; 97 of 97 inside |
    | Cetaceans, fossil ages within their ranges | Barido-Sottani et al. 2019 | 87 | 448 occurrences | crown 44 Ma (published, BEAST2) | 44.4 Ma | +1% |
    | Cetaceans, one random age per fossil | the same | 87 | 448 occurrences | 50 Ma (published) | 50.3 Ma | +1% |
    | Cetaceans, middle of each range | the same | 87 | 448 occurrences | 61 Ma (published) | 90.9 Ma | +49%, driven by one fossil ([why](VALIDATION.md#4a-ffbd-against-full-dna-fbd-on-published-data-sets)) |
    | Pines | Saladin et al. 2017 | 115 | 14 or 21 | not run | not run | |
    | New World monkeys | Silvestro et al. 2019 | 87 | 34 | not run | not run | |
    | Pufferfishes and allies | Arcila et al. 2015 | 95 | 36 | not run | not run | |
    | Ants | Economo et al. 2018 | 512 to 679 | about 510 | not run | not run | |

    ![fFBD against full-DNA FBD on published data](validation/ffbd_vs_dna_fbd_published.png)

    *Test 4a, bears and vipers.* Node-age medians of fFBD (vertical) against full-DNA FBD in RevBayes (horizontal), with 95% HPD intervals; dashed line: equal ages. Same tree, fossils, fossil ages, constraints, priors and exponential clock in both programs. DNA chains: 2 (bears), 4 (vipers, one model) and 3 (vipers, 13 partitions); the partitioned chains agree, but their effective sample size is low (smallest 23). "Chains differ" is the median difference between the DNA chains, a measure of their noise.

    UFBD on the bears, with the same data and priors but its own relaxed clocks (it has no exponential clock), dates them much older: root 26.1 Ma (ucln) and 24.4 Ma (gbm) against 20.2 Ma, median node +60% and +98%. On the vipers (one model, ucln) it is +40%, root 60.4 Ma against 42.1 ([tables](VALIDATION.md#4a-ffbd-against-full-dna-fbd-on-published-data-sets)). On the partitioned vipers and the cetaceans UFBD did not meet its own stopping rule within the 47.5-hour limit.

- **4b.** The true ages fall inside the 95% interval 91% of the time with the shortcut, against 93% with exact branch lengths. Nodes under 5 Ma come out about 1 Myr too old with or without the shortcut, so that bias comes from the model and priors.
- **4c. Close to the published ages.** Vipers, best-fitting clock: the median node 8.5% younger than the published BEAST2 tree, 65 of 97 medians inside the published 95% interval, and every interval overlapping. Cetaceans: see 4a.
### 5. Is fFBD more accurate than other phylogram-based dating methods? fFBD against RelTime, treePL, chronos and MD-Cat on the same phylogram

**In short.** Yes, on simulated trees where the true ages are known. fFBD had the lowest mean error of the eight methods in every test, even with few fossils: with only 10 calibrations per tree, and with sparse fossil records of about 30 to 50 fossils per tree. Its lead grew with the number of fossils, because only fFBD can use them all: 1.5 to 1.8 times less error than the best other method with few fossils, 2.6 to 3.5 times less with many. It was not the best under every rate model, though; the exceptions are listed in [When other methods did as well or better](#when-other-methods-did-as-well-or-better).

**What is compared.** fFBD against the phylogram-based dating methods in common use: RelTime, treePL, MD-Cat and four models of chronos. All eight start from the same input, a tree with branch lengths, so this is a like-for-like test of methods that date a phylogram. They differ in how they use fossils. The other seven are node-calibration methods: each node keeps only its oldest fossil as a minimum age, and the other fossils are dropped. fFBD uses every fossil.

**Why it matters.** Questions 1 and 2 show that fFBD computes and samples the FBD model correctly, and question 4 that the phylogram shortcut hardly changes its dates on simulated DNA. They do not show that it dates a phylogram better than the methods most dated trees come from. This question tests that, on simulated trees where the true ages are known.

**How it was tested.** *Simulated phylograms, known true ages.*

- **Trees.** 20 simulated trees of 93 to 120 living species, with the root at 100 Myr. Ten have bursts of fast speciation in the younger part of the tree ("main") and ten near the root ("early burst").
- **Rates.** Each tree got 4 phylograms, one for each way the substitution rate can vary: autocorrelated, uncorrelated, three discrete rates, and a burst of change at each speciation. That gives 80 data sets per test.
- **Methods.** fFBD and 7 other phylogram-based methods, all of them node-calibration methods: RelTime, treePL, MD-Cat and four models of chronos (clock, discrete, correlated, relaxed). Every method got the same phylogram on the true topology and the same fossil information.
- **Rate model.** No method was told the true rate model. fFBD chose its clock for each data set by marginal likelihood, as a user would ([Choosing the clock](#choosing-the-clock)). The four chronos models were scored as four separate methods.
- **Score.** The mean distance between estimated and true node ages, divided by the root age. A score of 0.05 means the ages are off by 5% of the root age on average.

There were three main tests (5d to 5f in [VALIDATION.md](VALIDATION.md) give the clock choices, run checks and repairs):

- **5a. Ten calibrations per tree.** The classic node-calibration setting: a root interval, 2 other intervals and 7 minimum ages. fFBD got the same information, each calibration as one fossil.
- **5b. Simulated fossil records.** Fossils were sampled along every branch of the full tree, extinct lineages included, at a low rate (sparse: about 30 to 50 fossils per tree) or a rate 5 times higher (dense: about 160 to 260). fFBD got every fossil with its age window. The node-calibration methods got each fossil as a minimum age on its node; a node keeps only its oldest minimum. Each fossil set was also run with 50% and 25% of the living species, so that the same fossils sit on fewer nodes.
- **5c. The same nodes.** The six sets of 5b were scored again on the nodes that all of them share, so that sets with different numbers of species can be compared.

Two harder tests followed:

- **5g. Harder rate models.** The fossil records of 5b on 11 rate models with much more rate variation: uncorrelated rates with twice or three times the spread, strongly autocorrelated rates, strong rate classes (up to 20 times apart), whole clades 5 to 10 times faster or slower, and phylograms estimated from simulated DNA in which two blocks of sites have different rates.
- **5h. Poor fossils.** The 10 minimum ages of 5a moved down to 60%, 45% or 30% of the true node age, or to a random share between 30% and 60%. The root interval was either kept as in 5a or its minimum moved down too.

**Answer.**

- **fFBD had the lowest mean error in every set.** With 10 calibrations its lead was small (0.031 and 0.042, against 0.040 and 0.060 for MD-Cat, the best other method). With fossil records it was large.
- **But not under every rate model.** With 10 calibrations (5a), MD-Cat had a lower mean error with discrete rate classes on the main trees (0.036 against 0.043) and with a burst of change at each speciation (0.027 against 0.029 main, 0.032 against 0.034 early burst). With fossil records (5b), fFBD led under every rate model. fFBD was the most accurate of the eight methods in 20 and 27 of 40 data sets with 10 calibrations (MD-Cat, next, in 11 and 7), and in 24 to 39 of 40 with fossil records (MD-Cat in 1 to 9).
- **More fossils help only fFBD.** With 5 times more fossils, fFBD's error on the shared nodes fell from 0.048 to 0.024 (main) and to 0.031 (early burst). The best node-calibration method (MD-Cat or RelTime) did not improve: its error stayed at 0.074 to 0.097 throughout. The extra fossils are lost to them: node calibration used 77% of the fossils in the sparsest set and 9% in the densest.
- **fFBD's lead grows with the fossil record:** 1.5 to 1.8 times less error than the best node-calibration method with sparse fossils, 2.6 to 3.5 times less with dense fossils.
- **Fewer species, with the same fossils, change little on the same nodes.** What limits node calibration in these simulations is the number of fossils it can use, not the number of nodes.
- **The clock choice worked.** When the simulated rates were autocorrelated, fFBD chose its autocorrelated clock in 111 of 120 data sets. When they were uncorrelated or discrete, it chose an uncorrelated clock in 239 of 240. fFBD has no clock for a burst of change at each speciation; there it chose an uncorrelated clock in 91 of 120.
- **fFBD's intervals are a little too narrow here.** The 95% interval held the true age at 87 to 91% of nodes. The root interval held the true root in 39 or 40 of 40 "main" data sets and in 31 to 37 of 40 "early burst" ones.
- **Harder rates (5g):** fFBD stayed the most accurate on average (0.061 and 0.037 with sparse and dense fossils, against 0.085 and 0.070 for MD-Cat, the best other method). One exception: with sparse fossils and strongly autocorrelated rates at a spread of 1.0, RelTime was ahead (0.070 against 0.083).
- **Poor fossils (5h):** with the root interval of 5a, fFBD stayed the most accurate at every level (0.025 to 0.029, against 0.035 to 0.037 for RelTime). When the root's own minimum was moved down too, fFBD followed the fossils and came out too young (0.067 and 0.110 at the 45% and 30% levels, against 0.042 and 0.059 for RelTime), while node calibration stayed near the root maximum. **So with poor fossils fFBD needs a well-constrained root interval.**

![fFBD against phylogram-based node calibration: test 5c and the harder tests 5g and 5h](validation/ffbd_vs_node_dating_extended.png)

*Tests 5c, 5g and 5h.* Each point is the mean error of one method (lower is better). **Top row (a, b), test 5c:** the horizontal axis is the number of fossils per node of the tree. Each line joins 100%, 50% and 25% of the species kept (left to right) with the same fossils; each point is the mean of 40 data sets (10 trees x 4 rate models), scored on the same nodes (those of the 25%-species tree, 22 to 29 per tree). In each panel the lines on the left have sparse fossils and those on the right dense fossils. fFBD (blue) drops from sparse to dense; the node-calibration methods do not. UFBD (orange, dashed, both clocks) ran on the same phylograms in 5c and 5g and had about 1.5 to 3 times fFBD's error; it was not run on 5h. **Bottom row (c to e), tests 5g and 5h:** all species kept, error on all nodes. Each point is the mean over the data sets where every method shown has a result (counts in `ffbd_vs_node_dating_extended.csv`). *(c) 5g:* 11 harder rate models on 5 trees; the line joins sparse to dense fossils. *(d, e) 5h:* every minimum age moved to the share of the true node age on the horizontal axis (10 per tree); the root interval kept as in test 5a (d) or its minimum moved down too (e). The mixed set (0.3 to 0.6) is in the csv but not drawn. With the root minimum poor too, 13 fFBD runs (all `acln`) stayed under the convergence check after 80 billion proposals and are included (8 of them in the data sets compared). fFBD used, for each data set, the clock that fit best by marginal likelihood among its 5 clocks (best-fit clock).

**Limits of this test.**

- **The simulations suit fFBD.** The fossils were simulated with the same kind of process that fFBD assumes, and its rule for branch-length standard errors matches how the phylograms were made. Real fossil records are patchier.
- **Node calibration got minimum ages only,** plus the root interval, as is common practice. Maximum ages from expert judgment, which can help node calibration, were not tested.
- **All methods used the true topology.**
- **Some node-calibration runs failed and were repaired** so that every method could be scored on every data set (treePL on 130 of 480 data sets of test 5b). The repairs allow the same ages; they are listed in the details.

### 6. Is fFBD as accurate as Bayesian node calibration from the DNA? fFBD from the phylogram against MCMCtree and MrBayes from the alignment

**In short.** Yes, on simulated DNA. fFBD, given only the phylogram estimated from the alignment, had a lower age error than MCMCtree and MrBayes run on the alignment itself, in every setting tried; the lead is small with sparse fossils and clear with dense ones. All methods date young nodes poorly relative to their age, fFBD included.

> **Node priors in MCMCtree and MrBayes.** Their node prior scales with the minimum age, so a minimum near 0 Ma pulls its node to about 0. Minimums below 1 Ma are therefore not used in either program.

**What is compared.** fFBD against the Bayesian node-calibration programs that read the DNA: MCMCtree (PAML) and MrBayes. These model the substitution process and the rates of change together, as full-DNA FBD does (question 4), but use the fossils as node calibrations: each node keeps one minimum age, as in question 5. fFBD reads the DNA only through the phylogram, and uses every fossil.

**Why it matters.** Question 5 compares fFBD with methods that date a phylogram. The usual alternative for a careful analysis is Bayesian node calibration from the DNA, which does not depend on a phylogram estimated in advance. If fFBD from a phylogram is as accurate, the shortcut costs nothing against that standard either.

**How it was tested.** *Simulated DNA, known true ages.*

- **6a. Simulated DNA.** The 40 data sets of the "main" trees of question 5 (10 trees x 4 rate models), with the sparse and dense fossil records of test 5b and all species kept. On each, 1,000 sites were simulated along the phylogram (GTR+G).
    - **MCMCtree** got the alignment, the true topology, one minimum age per node (its oldest fossil) and the root interval. Two clocks (independent and correlated rates), each with two priors for how far a node may sit above its minimum: loose (the PAML default) and tight.
    - **fFBD** got the phylogram that IQ-TREE estimates from the same alignment on the true topology, and every fossil. It chose its clock for each data set by marginal likelihood among its 5 clocks (best-fit clock), as a user would. Out of 40 data sets, sparse fossils: lognormal 13, autocorrelated lognormal 11, gamma 10, exponential 6; dense: lognormal 14, autocorrelated 10, gamma 10, exponential 5, IGR 1. The 7 methods of question 5 got the same phylogram, as a reference.
    - **MrBayes** 3.2.7 got the same as MCMCtree, with the IGR clock and the same two priors.
- **6b. UFBD (all 80 data sets).** [UFBD](#the-closest-program-ufbd) gets the same 80 data sets, with the same fossils, fossil clades, root and rate priors as fFBD, and the branch lengths and curvature that MCMCtree used. One difference: an fFBD clade constraint also keeps all other fossils out of the clade, and a UFBD clade does not. fFBD was therefore also run without that extra information.

**Answer.**

| Fossils | Data sets compared | fFBD (best-fit clock) | Best MCMCtree setting | MrBayes (loose prior) | Best phylogram node-calibration method | 95% interval holds the true age: fFBD | MCMCtree, tight / loose | MrBayes loose |
|---|---|---|---|---|---|---|---|---|
| sparse | 29 of 40 | **0.032** | 0.036 (correlated, tight) | 0.039 | 0.051 (RelTime) | 86% | 66 to 69% / 83 to 85% | 74% |
| dense | 34 of 40 | **0.022** | 0.030 (correlated, tight) | 0.031 | 0.052 (MD-Cat) | 89% | 67% / 79 to 80% | 78% |

- **fFBD had the lowest error** with both fossil densities. With sparse fossils the lead is small (1.1 times less error than the best MCMCtree setting) and fFBD was the most accurate method in only 8 of 29 data sets; with dense fossils it is 1.4 times less, and fFBD was best in 30 of 34.
- **MCMCtree and MrBayes (loose prior) came closest,** clearly ahead of the phylogram-based node-calibration methods. Like them, they use only one minimum per node.
- **Their answer depends on a prior that the user has to choose.** With the tight prior, MCMCtree's intervals held the true age at only 66 to 69% of nodes and MrBayes' at 46 to 55%; with the loose prior, 79 to 85% and 74 to 78%. fFBD: 86 and 89%.
- **MrBayes with the tight prior** had about twice fFBD's error (0.062 and 0.049 against 0.032 and 0.022). Over both priors, fFBD was more accurate than MrBayes in 106 of 124 data sets where both passed.
- **Runs that failed do not change the answer.** Scoring every finished run, failed ones included, fFBD still had the lowest error of all Bayesian methods and was more accurate than MrBayes in 139 of 160 data sets over both priors.
- **Run checks.** All fFBD runs passed. 285 of 288 MCMCtree runs and 108 of 144 MrBayes runs (62 of 72 loose, 46 of 72 tight) passed the agreement check (R-hat at most 1.05 and effective sample size at least 200 on every node). Tables: [`validation/ffbd_vs_dna_node_dating_rerun.txt`](validation/ffbd_vs_dna_node_dating_rerun.txt).
- **UFBD (test 6b, all 80 data sets).** Mean error in Myr, dense and sparse fossils: UFBD 4.36 and 5.43 (lognormal clock) and 4.63 and 5.67 (autocorrelated), fFBD 2.23 and 3.47. UFBD clade constraints let other fossils in, so fFBD was also run with that looser rule: 3.69 and 4.25, still lower than UFBD in 31 to 37 of 40 data sets. UFBD's ages were too old on average. Most of that remaining gap closes if UFBD's better clock is picked for each data set after seeing the true ages (fFBD ahead by 0.16 and 0.13 Myr). Numbers: [`validation/ufbd_vs_ffbd.txt`](validation/ufbd_vs_ffbd.txt).

![fFBD against Bayesian node calibration from the DNA](validation/ffbd_vs_dna_node_dating.png)

*Test 6a.* **Left:** mean error on all nodes (lower is better) for every method, with sparse and dense fossil records; the horizontal axis is the number of fossils per node of the tree (MRCA). Each point is the mean over the data sets where every method has a passed result (counts at the top). MCMCtree (purple) and MrBayes (teal) ran on the alignment; fFBD (blue) and the phylogram-based methods ran on the phylogram estimated from it. UFBD (orange) and fFBD with UFBD's fossil rule (blue, dashed) come from test 6b. **Right:** the share of nodes whose true age lies inside the 95% interval, for the methods that give intervals; the dashed line is the 95% target. MrBayes with the tight prior is not drawn: too few of its runs passed. fFBD used, for each data set, the clock that fit best by marginal likelihood among its 5 clocks (best-fit clock). MCMCtree and MrBayes use no node minimum below 1 Ma; data sets: the 19 (sparse) and 20 (dense) data sets where every method drawn has a passed result (also with UFBD).

**Are young nodes dated well?** No method dates them well relative to their age.

![Estimated against true ages, all methods](validation/ffbd_vs_dna_true_vs_estimated.png)

*Test 6a, sparse fossils.* Each point is one node of one data set (19 data sets where every method shown has a passed run; root at 100 Ma, not drawn). Dashed line: equal ages. Estimated ages above 125 Ma are not drawn. MCMCtree and MrBayes with no node minimum below 1 Ma; UFBD from test 6b.

![Error by node age](validation/ffbd_vs_dna_error_by_age.png)

*Test 6a, by node age, with sparse (top) and dense (bottom) fossils.* **A:** mean error. **B:** median error as a percentage of the true age. **C:** share of nodes whose true age lies inside the 95% interval; the dashed line is the 95% target. 19 and 20 data sets where every method drawn has a passed run; MCMCtree and MrBayes with no node minimum below 1 Ma; UFBD and fFBD with UFBD's fossil rule from test 6b. In A, treePL goes off the scale.

- **In Myr, errors shrink toward the present; relative to the age, they grow.** Nodes younger than 5 Ma were off by 1.2 to 1.4 Myr in fFBD, which is 41 to 43% of their age. The other methods were off by 35 to 108% (chronos with correlated or relaxed rates, not drawn, by far more). The cause is the data: a young branch has few substitutions and rarely a fossil.
- **fFBD is not the best for the youngest nodes.** MCMCtree with independent rates and the tight prior was slightly better under 5 Ma (1.0 to 1.2 Myr, 35 to 39% of the age), and at 5 to 10 Ma with sparse fossils (21% against 25%); it is not drawn in the figure. The same setting made older nodes too young, and its intervals held only about half of the true ages between 20 and 40 Ma.
- **Above 10 Ma, fFBD had the lowest error in every age class,** with both fossil densities.
- **fFBD's young nodes are on average too old,** by about 0.9 Myr under 5 Ma, and its intervals hold 79 to 85% of their true ages instead of 95%.

**Limits of this test.**

- **Not every run converged.** The figures and tables use only runs that passed the agreement check (MrBayes failed it on 36 of 144 runs, MCMCtree on 3 of 288), so 19 and 20 of the 40 data sets have a result from every method in the figures (29 and 34 in the main table, which has no UFBD). Scoring the failed runs too does not change the answer (details, test 6a).
- **Same limits as question 5:** the fossils follow fFBD's own model, node calibration got minimum ages only (plus the root interval), and all methods used the true topology.
- **One kind of sequence data.** One alignment of 1,000 sites per data set, simulated under the model that MCMCtree and IQ-TREE fit (GTR+G). Real genes are more varied (question 7, test 7e).
- **MCMCtree used its approximate likelihood,** as is usual for large trees.

### 7. Which choices change the dates most? The genes, the clock model, the sampling fraction

**In short.** On simulated DNA, a good partition scheme for the branch lengths improves the dates more than adding genes does. A 1,000-gene phylogram in fFBD and 23 genes in full-DNA FBD date nodes about equally well (within 0.21 Myr). On published data, the clock can move the dates a lot: the root of the vipers ranged from 42 to 71 Ma across the five clocks, and a strict clock made the crown of the cetaceans 11 Myr older than the relaxed clocks, which agreed within 0.6 Myr. The sampling fraction hardly matters (at most 4.5%).

**Why it matters.** If the shortcut is not the weak link, users should know what is.

**How it was tested.**

- **7a. 1,000 genes in fFBD against 23 genes in full-DNA FBD, known truth.** *Simulated DNA.* Full-DNA FBD can afford a few dozen genes; fFBD can use them all. On 26 simulated trees of 30 to 45 species, RevBayes dates the alignment of 23 genes and fFBD dates phylograms from the same 23 genes and from 1,000 genes, with the same fossils, clock and priors. The main comparison was fixed in advance: one model per gene on both sides, 1,000 genes in fFBD against 23 genes in RevBayes.
- **7b. Which clock.** *Phylogram.* The bears, vipers and cetaceans of question 4, each dated under all five clocks, two chains each.
- **7c. Which clock fits best.** Clocks are compared by marginal likelihood, which measures how well each model predicts the data while penalizing extra flexibility (stepping-stone sampling; Xie et al. 2011). Three of the clocks (gamma, IGR, autocorrelated lognormal) and the stepping-stone code are new, so they first passed the same kinds of checks as questions 1 and 2:
    - their prior densities match an independent implementation (scipy) to rounding error;
    - with no data they recover their priors exactly;
    - on a small example, the stepping-stone estimate matches a brute-force average of the likelihood over 500,000 prior draws within Monte Carlo error;
    - with the exponential clock, the output is byte-identical to that of the program without the other clocks.
- **7d. Sampling fraction.** *Phylogram.* The vipers dated at their rho (the fraction of living species in the tree, 0.81) and at 0.9 and 1.
- **7e. More genes, known truth.** *Phylograms from simulated DNA.* Gene sets were simulated on the 100 trees of test 4b. The genes differ the way real genes do: each has its own rate, base composition and rate variation, and a few are fast, mitochondrial-like genes. There are two sets: 23 genes (about 18,000 sites), and 1,000 genes (about 500,000 sites) that include the 23. Each set was concatenated and analyzed under one model, with ML branch lengths on the true tree.
- **7f. Partitioned branch lengths, known truth.** *Phylograms from simulated DNA.* The same trees, with genes that also differ by codon position. Branch lengths were fitted with one model for all sites, by gene, by codon position, by gene x codon position, and with a ModelFinder-merged scheme.

**Answer.**

- **7a. Close, slightly in favor of full-DNA FBD.** Over all 26 trees, RevBayes on 23 genes by gene had a mean error of 4.50 Myr and fFBD on 1,000 genes by gene 4.71: RevBayes 0.21 Myr lower (se 0.13; fFBD lower on 13 of 26 trees). On the 18 trees where the RevBayes chains agree, the two tie (-0.06 Myr, se 0.05). Exact branch lengths do no better (4.74), so under the exponential clock most of the error comes from the clock, not the data. fFBD takes under a minute per chain; RevBayes chains ran up to 48 hours and disagreed on 8 of 26 trees. Numbers: [`validation/t7a_summary.txt`](validation/t7a_summary.txt).
- **7b. The clock can move the dates a lot.** Vipers (28 fossils): the root ranged from 41.8 Ma (exponential) to 70.5 Ma (IGR); the best-fitting clock, autocorrelated lognormal, gave 50.4 Ma, against 57.5 Ma in the published BEAST2 tree. Cetaceans (448 fossil occurrences): the five relaxed clocks agree (crown Neoceti 32.7 to 33.3 Ma, origin 49.5 to 50.0 Ma), but a strict clock, as in the published analysis, gives 44.4 Ma, close to the published 44 Ma. Bears (14 fossils): the crown moved by less than 1 Myr (19.9 to 20.7 Ma), but young nodes by up to 46%. Numbers: [`validation/clock_rho_published.txt`](validation/clock_rho_published.txt).
- **7c. The clock can be chosen from the phylogram.** On the simulated data of question 5, fFBD chose its autocorrelated clock in 111 of 120 data sets with autocorrelated rates, and an uncorrelated clock in 239 of 240 with uncorrelated or discrete rates. On the bears, three clocks tie (IGR, autocorrelated lognormal, lognormal) and beat gamma by about 2.5 and exponential by about 3.5 log units. On the vipers the autocorrelated clock wins clearly (by 12 log units); on the cetaceans gamma and exponential tie and beat the others by 7.7 or more.
- **7d. The sampling fraction hardly matters.** Raising the vipers' rho from 0.81 to 0.9 and 1 made every node slightly younger, by 1.4% and 3.2% at the median node (at most 4.5%).
- **7e. More genes are more accurate, modestly.** With one model for all genes, 1,000 genes bring node ages closer to the truth on 63% of nodes. The median error drops from 3.55 to 3.39 Myr (3.13 with perfect branch lengths), and 95% coverage rises from 89.5 to 90.7% (93.1% with perfect branch lengths). The gain is largest on nodes under 5 Ma. With one model per gene (50 of the trees), the gain nearly vanishes: 3.35 Myr with 23 genes and 3.31 with 1,000. Both sides of this test are phylograms; test 7a adds full-DNA FBD.
- **7f. Partition the branch lengths.** One model for all sites makes short branches too long, so young nodes come out too old: under 5 Ma, coverage 0.79 and +106% bias. Partitioning by gene x codon position, or the ModelFinder scheme, gives 0.89 to 0.90 and +67 to 68%, close to perfect branch lengths (0.93 and +60%). By codon alone or by gene alone helps much less. Older nodes hardly change.

### 8. Does it converge and stay fast on trees of thousands of species?

**In short.** Yes, on simulated trees. Chains converge at 1,153 and 2,478 living species in about half an hour on one laptop core, and doubling the tree slows each proposal by only 4%.

**Why it matters.** Large trees are the reason fFBD exists.

**How it was tested.** *Phylogram.*

- **8a. Convergence.** Two trees were simulated with 1,153 and 2,478 living species and 599 and 1,170 fossils. Each was dated by two chains of 10 billion proposals, one started from the true tree and one from the automatic starting tree.
- **8b. Crown and stem rules.** The optional rules that keep a fossil inside a crown, on its stem, or on the stem of one of its two daughter groups were compared with unconstrained runs filtered to the same rules.
- **8c. Speed.** Speed was measured on the same two trees.
- **8d. Automatic starting tree.** The starting trees built automatically for these two trees were checked, and the two chains of 8a compared.
- **8e. Clades of fossils.** A clade of fossils only was tested by simulation-based calibration (3 settings, 500 to 1,000 replicates), and by runs from different starts. The move `regraft_clade` lets the clade visit every allowed branch.
- **8f. Few, wide calibrations.** A 150-species simulated tree with 8 wide calibrations was run from a young and an old starting tree, with and without `--timescale-move`. 16 data sets of questions 5 and 6 were rerun with the option.

![Large simulated trees](validation/large_trees.png)

*Test 8a.* Trees of 1,153 (top) and 2,478 (bottom) living species. **A, D:** median node ages in two chains with different starts. Close agreement shows only that the chains converged, not that the ages are right. **B, E:** fFBD ages against the true ages; gray bars are 95% credible intervals. **C, F:** median error as a percentage of the true age.

**Answer.** The chains converge: every node age has an effective sample size above 1,000, and the two chains agree to 0.8% at the median although one started from the true tree and the other from the automatic one. Every automatic starting tree passes all checks. The rules behave exactly as intended (all quantities within 1.4 standard errors for the crown and stem rules and 1.7 for the daughter-stem rule). Speed was about 7.0 million proposals per second at 1,153 species and 6.8 million at 2,478, on one laptop core. Writing trees to disk too often slows large runs: with a tree every 10,000 proposals (the default), they took 39 and 79% longer. With few, wide calibrations, default chains can stay at their starting ages; with `--timescale-move` (8f), chains from a young and an old start reach the same root age (root-age ESS above 600). Run with the option, 16 data sets of questions 5 and 6 kept the dates reported there within chain noise.

**How accurate are the ages?** The mean error was 4.3 and 4.1 Myr, and the 95% intervals held the true age at 91 and 93% of nodes. Error in Myr falls toward the present (1.1 to 1.3 Myr under 2 Ma), but relative to the age it grows: 77 to 108% under 2 Ma, and 5 to 10% above 80 Ma. The youngest nodes also come out about 1 Myr too old on average. These data were simulated under the model that fFBD fits, so this is a best case; question 6 compares the programs on harder data.

### 9. Does the rate diffusion model change the dates or the fossil placements?

**In short.** No. On 60 simulated trees, dates and fossil placements were as accurate under rate diffusion as under constant rates or independent intervals. The sampler is correct, and marginal likelihood picked diffusion where speciation truly changed.

**Why it matters.** [Rate diffusion](#rate-diffusion-through-time-a-diffusion-parameter-for-speciation-and-extinction) is a rate model for the tree prior, so it can move the dates and where each fossil attaches within its constraint (its placement, which fFBD samples along with the dates). A new prior has to be sampled correctly, should not make the dates or placements worse, and should be chosen only when the data support it.

**How it was tested.** *No data, and simulated phylograms.*

- **9a.** Simulation-based calibration (4 settings, 1,000 to 2,000 replicates each), and code checks.
- **9b.** 60 simulated trees of 11 to 836 living species and 9 to 752 fossils, in four scenarios: constant rates, speciation falls, extinction rises, one sharp drop in speciation. Each tree was dated with constant rates, independent intervals and diffusion, and the dates and fossil placements were compared with the truth.
- **9c.** The three rate models compared by marginal likelihood on the same 60 trees.

**Answer.**

- **The sampler is correct.** Calibration passed in all four settings, after one early failure that did not repeat.
- **The dates do not change.** Age error was 0.043 to 0.052 of the root age and 93 to 95% of the 95% intervals held the true age, for all three rate models. Node ages moved by a median of 0.3 to 1.1% of the root age between the diffusion and constant-rate fits.
- **The fossil placements do not change.** The true placement of a fossil had a mean posterior probability of 0.58 under each rate model, and was the most probable placement for 65 to 66% of the 8,161 fossils.
- **Marginal likelihood picks it when it fits.** Diffusion was picked on 14 of 15 trees where speciation falls, and constant rates on 12 of 15 constant-rate trees. Diffusion fitted better than independent intervals on 52 of 60 trees. These estimates are noisy on large trees: two seeds picked the same model on 42 of 60 trees.
- **What this means for dating.** Diffusion is a safe alternative rate model, but it did not make dates more accurate in these simulations: the fossils and branch lengths drive the dates more than the rate model does.

**Limits of this test.** The shift times are fixed. The simulated rate changes are moderate; larger ones may move dates more. The rise and fall of clades, and the trends in speciation and extinction, are tested on their own page: [Rise and fall of clades](RISE_AND_FALL.md).

### 10. Does tip dating give the ages of full total-evidence FBD? Fossils with morphological characters as tips

**In short.** Yes on simulated data and on the bears. TD-fFBD reads the characters and moves the fossils on the fixed tree of the living species, and gives the ages and the fossil placements of full total-evidence FBD (RevBayes). On published Acanthuriformes data, 28 of 32 fossils have the same most probable placement as in the published MrBayes trees (the other 4 have a probability below 0.5 there), the 95% intervals overlap for all 79 clades, and TD-fFBD is 1.0 Ma younger on average (crown Acanthurinae 47.6 against 47.3 Ma). On Tetraodontiformes, whose published ages come from a larger matrix, the match is weaker: 19 of 37 fossils have the same most probable placement, the 95% intervals overlap for 70 of 88 clades, and TD-fFBD is 7.0 Ma younger on average (crown 95 against 104 Ma). All 18 clades without overlap are inside Tetraodontidae, Monacanthidae and Diodontidae, where the two analyses put the early fossils in different places.

**Why it matters.** In [tip-dating mode](#tip-dating-td-ffbd-fossils-with-morphological-characters) fossils scored for morphological characters are tips. TD-fFBD keeps the shortcut of CD-fFBD for the living species (a genomic phylogram, fixed) and reads the characters exactly for the fossils, which move ([TIP_DATING.md](TIP_DATING.md)). Full total-evidence FBD reads the whole alignment and moves every taxon. The two have to give the same ages when the tree of the living species is right.

**How it was tested.**

- **10.0, checks of the default.** TD-fFBD's log-likelihood of the characters against RevBayes' at the same tree and parameters; and the posterior probability of each placement of a moving fossil, on a tree of 4 living species, against the exact value from numerical integration.
- **10.0, simulated data, known true ages.** 10 data sets of 22 to 39 living species and 8 to 22 fossils (1,500 bp, 80 characters), strict morphological clock; 20 more with a lognormal morphological clock (below). TD-fFBD gets the true tree of the living species, as a genomic tree; RevBayes gets the same fixed tree and the full alignment and matrix. In both, the fossils move.
- **10.0, bears (software check).** RevBayes total-evidence tutorial data (cytb + 62 characters, 14 fossils), same model and same fixed tree of living species in both programs. A software check only: their only DNA is cytb, one mitochondrial gene, so the tree is not a genomic tree.
- **10c and 10d. Published data: Tetraodontiformes.** The Bannikov et al. (2017) matrix against the published ages of Troyer et al. (2022), with the default on a tree of the living species from DNA only and the published fossil constraints (10c); and the matrix reduced to 30 living species and all 37 fossils, against RevBayes (10d).
- **10f. TD-fFBD against RevBayes on the same inputs.** Both programs get the same tree of living species, alignment, matrix and priors; ages and fossil placements are compared one part of the data at a time, on simulated sets of rising difficulty (also against the truth), and on living Acanthuriformes species treated as fossils (their true placement known).
- **10g. Deep root attraction.** 12 simulated trees with characters that change at a constant mean rate, in an early burst (5 or 15 times faster), or ever more slowly; dated with one mean rate and with a rate that changes through time (`--morph-time`), against the true ages and fossil placements.
- **10e. Published data: Acanthuriformes.** The matrix of Santaquiteria et al. (2026; 82 living species, 32 fossils, 92 kb of DNA, 107 characters), dated on the maximum-likelihood tree of the DNA alone, and on their published topology, against their published MrBayes tip-dating analysis. In 10c and 10e the DNA clock, the morphological clock, the change of the character rate through time and the rate shifts were chosen by marginal likelihood (stepping-stone sampling; for the Tetraodontiformes shifts, see [VALIDATION.md](VALIDATION.md#10c-tetraodontiformes-published-data-against-published-ages)).

**Answer.**

- **10.0, checks.** The log-likelihoods are equal (bears -458.2006 in both; a Tetraodontiformes matrix with 9 states and ambiguous cells, -3844.926 in both). The placements of the moving fossil match the exact values, all within 1.4 standard errors.
- **10.0, simulations.** 96.8% of the true ages fall inside TD-fFBD's 95% intervals, mean error 0.92 Ma; RevBayes on the same sets: 97.1%, 0.92 Ma. The crown of the living species is inside the interval in 10 of 10 sets in both. The TD-fFBD and RevBayes medians are 0.06 Ma apart on average (median 0.03 Ma), and every RevBayes median is inside TD-fFBD's interval. The probability that a fossil sits in its true placement is 0.68 in TD-fFBD and 0.67 in RevBayes, the same placement is the most probable in both for 144 of 147 fossils, and the probability that it is a sampled ancestor differs by less than 0.01 on average. TD-fFBD's two chains agree on every fossil placement in every set. RevBayes reaches an effective sample size of 200 for every clade age in 7 of the 10 sets; on those 7 the two programs are just as close (medians 0.06 Ma apart, same placement for 95 of 98 fossils).
- **10.0, bears.** The median ages of the 7 clades of living bears are 0.20 Ma from RevBayes on average (at most 0.66 Ma), and all RevBayes medians are inside TD-fFBD's intervals. The probability that each fossil sits where the combined tree puts it differs from RevBayes by 0.01 on average (at most 0.05; the 12 fossils with characters), and the probability that it is a sampled ancestor by 0.01 (at most 0.05; all 14) (`validation/tipdate_bears_free_fossils.tsv`). TD-fFBD takes about 30 s per chain, RevBayes about 2.5 h.
- **10c.** Default (fossils move), on a tree of the living species from DNA only (maximum likelihood on the 95 species with DNA, topology constrained to Troyer's majority tree) and with Troyer's fossil constraints (all fossils inside Tetraodontiformes; Bolcabalistes with Monacanthidae; Zignoichthys with Molidae; Protobalistum and Spinacanthus with Ostracioidea; Balkaria with Tetraodontoidea). **Fossil placements:** 19 of 37 fossils have the same most probable placement as in Troyer's 500 trees. Of the 18 fossils that differ, 8 go deeper in TD-fFBD, on a stem rather than inside a crown, so they no longer date that crown: Eolactoria, Oligolactoria and Proaracana on the stem of Ostraciidae + Aracanidae (Troyer: stem Ostraciidae or stem Aracanidae), Eospinus on the stem of Balistidae + Monacanthidae (stem Monacanthidae), and Eotetraodon, two Archaeotetraodon and Sphoeroides hyperostosus on the stem of Tetraodontidae + Diodontidae (stem or crown Tetraodontidae). The 5 Eocene diodontid fossils (Heptadiodon, two Prodiodon, Pshekhadiodon, Zignodon) go to the stem of Molidae (stem Diodontidae). **Ages:** crown 95 Ma (95% HPD 82-107) against Troyer's 104 Ma (92-144); the intervals overlap for 70 of the 88 clades of living species found in both analyses, and TD-fFBD is younger for 67 (7.0 Ma on average). All 18 clades without overlap are inside Tetraodontidae, Monacanthidae and Diodontidae, (crown Tetraodontidae 33 against 66 Ma, crown Monacanthidae 27 against 56). Four chains agree on the root age (within 0.6 Ma) and on every fossil placement. **Placed-fossil option:** with every fossil held at its placement in Troyer's majority-rule tree, the crown is 101 Ma (88-114), the intervals overlap for 81 of the 88 clades and TD-fFBD is 3.3 Ma younger on average, so about half of the age difference of the default comes from where the fossils are (7 clades without overlap remain, 5 of them inside Monacanthidae). With the fossils held where a maximum-likelihood tree of the DNA and the characters together puts them, the crown is 133 Ma (108-160): a single best tree is not a safe source of fossil placements. Not matched: Troyer's larger matrix, their Ctenoplectus constraint (not in this matrix), their fossil-only clade Plectocretacicoidea (not used here), and their outgroups and root prior.
- **10f.** On 112 simulated sets with both kinds of data, the clade ages of TD-fFBD and RevBayes are 0.12 Ma apart on average, and 95% of the fossils have the same best placement (0.07 Ma and 98% on the 28 sets where RevBayes converged). Against the truth the two are equally good: the 95% intervals hold 93.5% and 93.7% of the true ages, and the true fossil placement gets probability 0.57 in both. Accuracy falls the same way in both when the data get harder: 83% and 86% of the true ages under a wrong model, where the true fossil placement gets 0.31 in both. On published data with both kinds of data: Acanthuriformes 0.15 Ma and Tetraodontiformes 0.49 Ma, same best placement for every fossil. Living Acanthuriformes species used as fossils: probability of the true placement 0.63 and 0.62. With DNA, TD-fFBD gives each piece of a living branch its own DNA rate, as RevBayes does, and uses DNA terms whose error grows with the branch length (both defaults in tip dating). Fossils that share one age distort RevBayes; all comparisons use ages made different by at most 0.002 Ma. RevBayes reached its convergence target in 45 of 148 sets, TD-fFBD in 147.
- **10g.** After an early burst, one mean rate makes the root too old: by 18% on average with a 15-fold burst (mean absolute error 21%), and a maximum root age does not solve it. With one shift of the rate the mean absolute error is 6%, the true root is inside the 95% interval in 11 of 12 trees (9 of 12 with one mean rate), and the true fossil placement gets probability 0.80 (0.78). In trees without fossils near the root it can come out much too young.
- **10d.** On the reduced matrix, TD-fFBD and RevBayes give the same best placement for 34 of the 37 fossils, and placements within one node for all 37. The ages of the 29 clades of living species differ by 1.20 Ma on average (at most 4.3 Ma). All chains of both programs started from the same tree.
- **10e.** Four TD-fFBD chains agree on every age and fossil placement, on each topology. **Fossil placements:** on the DNA-only tree and on the published topology, 28 of 32 fossils have the same most probable placement as in MrBayes. The other 4 (Protozebrasoma, two Tauichthys and Acanthuroides) have a probability of 0.46 to 0.50 there. **Ages:** the 95% intervals overlap for all 79 clades on both topologies, and TD-fFBD is 1.0 and 1.1 Ma younger on average. Crown Acanthurinae is 47.6 Ma (42.8-54.9) on the DNA-only tree against 47.3 Ma (41.1-56.0), and crown Naso 16.7 Ma (9.3-30.5) against 16.3 Ma (12.0-22.8). Not like for like: MrBayes estimates the whole topology from DNA and morphology together. Figures: [ages and fossil placements](validation/tipdate_acanthuriformes_vs_mrbayes_3ways.png), [time trees with fossils](validation/tipdate_acanthuriformes_three_trees.png), [published topology](validation/tipdate_acanthuriformes_her_topology_trees.png).

**Relaxed morphological clock.** With `--morph-clock igr` or `ln` and no data, the clock variance follows its prior (mean 0.094 and 0.118 in two chains, prior 0.1). On 10 data sets simulated with a lognormal morphological clock and characters for a quarter of the living species, the clock sigma is 0.11 to 0.76 over the chains (true 0.5), 98.1% of the true ages fall inside the 95% intervals (RevBayes 98.5%), the mean error is 1.25 Ma (1.27), the true fossil placement gets probability 0.44 (0.47), and TD-fFBD and RevBayes pick the same most probable placement for 124 of 143 fossils. RevBayes reaches an effective sample size of 200 for every clade age in only 2 of these 10 sets; on those 2 the medians are 0.18 Ma apart and the same placement is the most probable for 27 of 29 fossils.

**The placed-fossil option.** `--fossils placed` keeps each fossil where a given tree puts it. It is faster, but the ages are only as good as those placements. Use it only for very large matrices, where run time is the bottleneck.

![TD-fFBD, test 10](validation/tipdate_validation.png)

*Test 10.* A: bears (software check), TD-fFBD with fossils moving (default) and placed (option) against RevBayes total-evidence FBD on the same data, model and fixed tree of living species. B: 10 simulated data sets, TD-fFBD (fossils moving) and RevBayes medians against the true ages of all 278 clades of living species; circles mark the crown of the living species. C and D: Acanthuriformes, ages of 79 clades and placements of 32 fossils against Santaquiteria et al. (2026). E and F: Tetraodontiformes, ages of 88 clades and placements of 37 fossils against Troyer et al. (2022). In C and E, bars are 95% intervals. In D and F, each fossil is plotted at the probability of its best published placement, in the published trees and in TD-fFBD (points moved slightly apart). All the tests of tip dating in one figure, with ages and fossil placements for every data set: [overview](validation/tipdate_overview.png). Tetraodontiformes figures: [ages and fossil placements](validation/tipdate_tetraodontiformes_clades_vs_troyer.png), [time trees with fossils](validation/tipdate_tetraodontiformes_three_trees.png). Details: [VALIDATION.md](VALIDATION.md#10-tip-dating-against-full-total-evidence-fbd).

**Limits of this test.** TD-fFBD does not move the living species: their tree must come from genomic data, and its uncertainty is carried by dating several trees. The simulations give TD-fFBD the true tree of the living species. Tetraodontiformes is compared with published ages from a larger matrix, not like for like. RevBayes runs started with the fossils in wrong placements did not pass the stop rule within their run limit on 4 of the 30 simulated sets of 10.0, nor in most sets of 10f.

## What the tests prove, and what they do not

In short: the tests show that fFBD does the FBD calculation correctly, that the phylogram shortcut costs little on simulated DNA, and that on simulated trees it beats seven other phylogram-based methods and MCMCtree run on the DNA. They do not show that the dates of any real clade are true.

**It shows that:**

- fFBD computes and samples the FBD model correctly (questions 1 and 2), and MrBayes, written independently, gives the same ages from the same tree and fossils without DNA once its move `ExtSprClock` is off (question 3, bears).
- On simulated DNA, the 95% intervals hold the true ages nearly as often with a phylogram as with exact branch lengths (question 4).
- On simulated trees, fFBD gives more accurate dates on average than seven other phylogram-based methods (RelTime, treePL, MD-Cat and four chronos models), even with few fossils, and the gain grows with the number of fossils (question 5). Further tests add much harder rate models and poor fossils with a well-constrained root interval; fFBD stays ahead in both.
- On simulated DNA, fFBD from the phylogram gives more accurate dates than MCMCtree from the alignment, with better 95% intervals (question 6).
- The rate diffusion model gives dates and fossil placements as accurate as the other rate models (question 9).
- In tip-dating mode, with the fossils moving (the default), TD-fFBD gives the ages of full total-evidence FBD on the bears and on simulated data, and the same fossil placements on simulated data (same most probable placement for 144 of 147 fossils); its 95% intervals hold 96.8% of the true ages (question 10).

**It does not show that:**

- **fFBD matches full-DNA FBD on real data in general.** It does on the bears and vipers (question 4); no other published data set with DNA was run. MrBayes on the vipers gave no verdict, because its two runs disagree (question 3).
- **The dates are true.** The true ages of real clades are unknown. More genes and better models reduce error, but model error remains.
- **The clock is right.** The clock and the branch lengths can move the dates (question 7), so they deserve the same care as fossil choice.
- **Very young nodes are accurate.** Nodes under about 5 Ma tend to come out about 1 Myr too old. Part of this comes from the model and priors, so it is not specific to the phylogram; the rest comes from unpartitioned branch lengths and mostly goes away with partitioning (test 7f).
- **The topology is right.** Each run dates one tree of living species. Topological uncertainty is covered by dating several trees ([Tree uncertainty](#tree-uncertainty)).
- **fFBD beats these methods on real data.** Questions 5 and 6 use simulated fossil records that follow fFBD's own model. Real fossil records are patchier, and node calibration with well-chosen maximum ages was not tested.
- **Tip dating fixes the living species.** TD-fFBD moves the fossils with characters but not the living species: their tree must come from genomic data (question 10).
- **Tip dating is safe from deep root attraction.** The characters can pull the deepest nodes too far back in time, in TD-fFBD as in other tip-dating programs. `--morph-time` deals with one cause, fast early change of the characters, and needs fossils near the root ([how to check](TIP_DATING.md#deep-root-attraction-check-the-deep-ages)).
- **fFBD copes with poor fossils whatever the root.** When the fossils are much younger than their nodes and the root's minimum is too, fFBD comes out too young (test 5h).

## Why fFBD may give better dates than full-DNA FBD on real data

Full-DNA FBD is slow, and that forces three compromises in practice. fFBD removes all three.

**1. All the genes, not a few dozen.**

- **Full-DNA FBD in practice** is run on a few dozen genes or fewer, because the likelihood of the whole alignment is recomputed at every step.
- **fFBD** reads the DNA only once, as branch lengths, so those can come from every gene of a genome-scale data set, under a partitioned or mixture model, at no cost to the dating.
- **What tests 7e and 7f show.** With known true ages and one model for all genes, 1,000 genes give more accurate dates than 23 on 63% of nodes, but the gain is small. Fitting the branch lengths gene by gene helps more than adding genes, and leaves little for more genes to add.
- **What test 7a shows.** With known true ages on 26 trees, full-DNA FBD on 23 genes was 0.21 Myr more accurate than fFBD on 1,000 genes (se 0.13), and the two tied where the full-DNA chains agreed; under the exponential clock neither more genes nor exact branch lengths help much.

**2. The clock chosen by fit, not by habit.**

- **Full-DNA FBD in practice.** RevBayes and MrBayes offer several clocks and stepping-stone sampling, but each clock needs dozens of runs on the DNA, so fitting them is practical only for small clades. Studies pick one clock and rarely test it.
- **fFBD** runs the whole pipeline on the phylogram of the tree actually being dated, one core per clock: it fits five clocks by marginal likelihood, keeps the best, and dates with it.
- **What test 5d shows.** On simulated data the fit picks the right kind of clock almost every time (350 of 360 data sets with autocorrelated, uncorrelated or discrete rates). On published data the choice matters (test 7b: the root of the vipers from 42 to 71 Ma across clocks; the crown of the cetaceans 11 Myr older with a strict clock than with any relaxed one).

**3. Rate shifts chosen by fit, not by habit.**

- **Full-DNA FBD in practice.** BEAST2, RevBayes and MrBayes can fit skyline FBD, but comparing no shifts against one, two or three shifts, or against shifts at extinction events, needs a stepping-stone run per model on the DNA: the same cost that limits clock fitting to small clades. Studies therefore keep rates constant or place the shift times by hand. RevBayes 1.3.2 also cannot estimate the shift times themselves (test 1c).
- **fFBD** fits each rate model on the phylogram of the tree being dated (no shifts, K shifts at times estimated from the data, or shifts at preset extinction events) and keeps the one the data support (`--ss-power fbd`).
- **What test 2d shows.** On simulated trees of 30 to 120 living species, the marginal likelihood picked no shift on 30 of 30 trees simulated without a shift, and one shift on 27 of 30 simulated with one, with the true shift time inside the 95% interval on 26 of 30. It is conservative: it rarely adds a shift that is not there, and on trees this small it seldom detects a second one.

## When other methods did as well or better

fFBD had the lowest mean error of the eight phylogram-based methods in every test, and the most accurate dates on most single data sets (20 to 39 of 40 per set in tests 5a and 5b; MD-Cat, most often the runner-up, on 1 to 11). Its lead was largest with many fossils. In a few corners of the tests, another method matched or slightly beat it:

| Condition | What happened | Test |
|---|---|---|
| The root's minimum age, and the fossil minimums, far too young | fFBD followed the minimums and dated the tree too young (error 0.067 and 0.110, against 0.042 and 0.059 for RelTime); node calibration was held up by the root maximum. With a well-constrained root interval, fFBD was the most accurate even with these poor fossils. | 5h |
| Only 10 calibrations, one fossil each, and rates in a few discrete classes or jumping at each speciation | MD-Cat slightly better (0.036 against 0.043 with discrete classes; 0.027 to 0.032 against 0.029 to 0.034 with jumps). With fossil records, fFBD led under every rate model. | 5a |
| Sparse fossils and strongly autocorrelated rates | RelTime slightly better (0.070 against 0.083). | 5g |

**In practice.** Give fFBD a well-constrained root interval, and on real data, where the rate process is unknown, also date the tree with MD-Cat and RelTime (for example through a node-calibration pipeline) and look at where the ages disagree. A separate comparison of eight methods on the same kind of simulations, with one fossil per calibration, reaches the same picture: [PhyloDatingMethodsSimsComps](https://github.com/betanri/PhyloDatingMethodsSimsComps).

## Known limits

What fFBD does not do, or does only with care:

- The topology of living species is fixed within a run; date several trees to cover topological uncertainty.
- Fossils must fall inside a clade constraint below the root in root-conditioned runs.
- With rate shifts, the number of shifts is chosen by marginal likelihood across runs, not estimated within one run (no reversible jump). On large trees, estimated shift times can have several peaks; check them with two seeds, and use heated chains if the seeds disagree. There are no mass extinctions or extra sampling at the shifts. On small trees (30 to 120 living species), two shifts are rarely detected (test 2d in [VALIDATION.md](VALIDATION.md)).
- Rate diffusion works on a fixed grid of shift times, and all lineages alive at one time share the same rates. What it can and cannot tell about the rise and fall of clades is on [its own page](RISE_AND_FALL.md).
- The result depends on the quality of the branch lengths and their standard errors.
- Tip dating (TD-fFBD) moves the fossils with characters on a fixed tree of the living species: give a tree from genomic data, and date several to include its uncertainty. The placed-fossil option (`--fossils placed`) keeps fossils where a combined tree puts them; check those placements.
- With few, wide calibrations the default moves can stay near the starting ages for billions of proposals. Use `--timescale-move` there, and start chains from different root ages. In such data sets the time scale comes mostly from the priors, and the answer can be far from the truth even when the chains agree (test 8f): run with `--no-data` too, and if the dates barely move from the prior, the fossils and phylogram are not setting them.

## How to rerun each test: scripts and result files

Each test can be rerun with the script named here, and its numbers checked against the result file named here. The scripts of tests 5 and 6 are the exception: they belong to a separate simulation pipeline.

Scripts are in `scripts/` and result files in `validation/`.

| Test | Script | Result file |
|---|---|---|
| 1 | `density_check.py` | `density_check_bears.txt` |
| 1b | `sky_density_check.py`, `sbc_sky.py` | `skyline_checks.txt` |
| 1c | `est_grid_check.py`, `est_rb_check.py` (fixed shifts only) | `skyline_estimated_checks.txt` |
| 2a | `sbc.py` | `sbc_with_data_500reps.txt`, `sbc_prior_only_500reps.txt`, `sbc_origin_mode_500reps.txt` |
| 2b | `sim_study.py sbc`, `sbc_ranks.py` | `sbc_realistic_500reps.txt`, `sbc_rank_histograms.png` |
| 2c | `analytic_check.py` | `analytic_check.txt` |
| 2d | `sbc_sky.py --shifts free:K:lo:hi`, `sim_study.py simulate --shifts` | `skyline_estimated_checks.txt`, `shift_moves_heated_checks.txt` |
| 2e | `sbc_sky.py --ffbd-extra "--heated 3 ..."` | `shift_moves_heated_checks.txt` |
| 2f | `sbc.py --ffbd-extra "--clock C --timescale-move"`, `analytic_check.py`, `default_unchanged.sh` | `timescale_sbc.txt`, `timescale_analytic_check.txt`, `timescale_default_unchanged.txt` |
| 3a | `test3/build_inputs.py` (bears), `test3/build_set.py` (published sets), `test3/fixed3a.Rev`, `test3/fixed_set.Rev`, `test3/mb_one.sh`, `test3/tree_table.py`, `test3/compare.py`, `test3/exact_win.cpp`, `test3/mb_checks_compare.py` | `test3a_bears.txt`, `test3a_mrbayes_exact_cases.txt`, `test3a_windows_four.txt`, `test3a_windows_six.txt`, `bears_ffbd_vs_revbayes.txt` (bears, estimated rates), `test3a_vipers.txt` |
| 3b | `revbayes_moves/run.sh`, `test3/build_set.py`, `test3/prune_set.py`, `test3/compare.py`, `test3/place_compare.py` | `revbayes_moves_exact.txt`, `test3b_vipers.txt`, `test3b_cetaceans.txt`, `test3b_cetaceans_kept_fossils.tsv` |
| 3c | `test3/run_3c_exact.sh`, `test3/compare_3c_exact.py`, `test3/run_ffbd_sets.sh` | `test3c_exact_cases.txt`, `test3c_published_sets.txt` |
| 4a | `dna_fbd.Rev`, `dna_fbd.sh` (full-DNA FBD in RevBayes), `compare_dna_ffbd.py`, `branch_scatter.py` | `cetaceans_published.txt`, `ffbd_vs_dna_fbd_published.png`, `ffbd_vs_dna_fbd_published.tsv` (bears, vipers), `ufbd_bears_published.tsv`, `ufbd_vipers_published.tsv` |
| 4b | `sim_study.py simulate`, `sim_study_summary.py` | `sim_study_100reps.txt`, `simulation_coverage_by_age.png` |
| 4c | `compare_published.py` | `clock_rho_published.txt` |
| 5a to 5f | Not in this repository (a separate simulation pipeline) | `ffbd_vs_node_dating_by_set.csv`, `ffbd_vs_node_dating_same_nodes.csv`, `ffbd_vs_node_dating_same_nodes_per_dataset.csv`, `ffbd_vs_node_dating_ffbd_runs.csv` |
| 5g, 5h | Not in this repository (the same simulation pipeline) | `ffbd_vs_node_dating_extended.csv`, `ffbd_vs_node_dating_extended_per_dataset.csv`, `ffbd_vs_node_dating_extended.png` |
| 6a | Not in this repository (the same simulation pipeline) | `ffbd_vs_dna_node_dating.csv`, `ffbd_vs_dna_node_dating_per_dataset.csv`, `ffbd_vs_dna_node_dating.png`, `ffbd_vs_dna_true_vs_estimated.png`, `ffbd_vs_dna_error_by_age.png`, `ffbd_vs_dna_error_by_age.csv` |
| 6b | Not in this repository (the simulation pipeline of tests 5 and 6) | `ufbd_vs_ffbd.txt` (80 data sets) |
| 7a | `make_genes.sh`, `sim_genes.py`, `fish_fast.py`, `dna_fbd.Rev`, `ffbd_arms_pt.sh`, `score_7a.py` | `t7a_summary.txt`, `t7a_trees.tsv`, `t7a_nodes.tsv` |
| 7b | `ffbd --clock C`, `compare_published.py` | `clock_rho_published.txt` |
| 7c | `ffbd --clock C --ss K`; `clock_density_check.py` | `clock_checks.txt`, `clock_rho_published.txt` |
| 7d | `ffbd` with `rho` changed in the input, `compare_published.py` | `clock_rho_published.txt` |
| 7e | `sim_genes.py`, `sim_genes_summary.py` | `sim_genes_100reps.txt` |
| 7f | `sim_codons.py`, `young_fix_summary.py`, `codon_test_summary.py` | `young_fix_50reps.txt`, `codon_test_50reps.txt` |
| 8a, 8c, 8d | `large_trees.py`, `ffbd_convert.py --auto-start`, `plot_large_trees.py` | `large_trees.txt`, `large_trees.png` |
| 8c (against UFBD) | `ufbd_speed_existing.py`, `ufbd_speed_same_hw.py` | `ufbd_vs_ffbd_speed.txt`, `ufbd_vs_ffbd_speed_same_hw.txt`, `ufbd_vs_ffbd_speed_same_hw_runs.tsv` |
| 8b | `examples/example_crown_stem.txt`, `examples/bears_daughter_stem.txt`, `rule_filter_check.py` | `crown_stem_test_11seeds.txt`, `daughter_stem_test_11seeds.txt` |
| 8e | `examples/example_fossil_clade.txt`, `sbc.py --fossil-clade` | `fossil_clade_checks.txt` |
| 8f | Not in this repository (the simulation pipeline of tests 5 and 6) | `timescale_mixing.txt` |
| 9a | `sbc_sky.py --diffusion R,S` | `rate_diffusion_checks.txt` |
| 9b | `diffusion_study.py`, `diffusion_placement.py` | `rate_diffusion_checks.txt`, `rate_diffusion_placement.txt` |
| 9c | `diffusion_study.py`, then `ffbd --ss K --ss-power fbd` on each fit | `rate_diffusion_model_choice.tsv` |
| 10a to 10d | `ffbd_tipdate.py` (builds the input), `te_fbd.Rev`, `te_fbd.sh` (RevBayes total-evidence FBD), `compare_tipdate.py`, `sim_te.py` (simulated data sets), `tipdate_figure.py`, `tipdate_tetra_places.py`, `tipdate_three_trees.py` | `tipdate_bears_ages.tsv`, `tipdate_bears_fossils.tsv`, `tipdate_bears_free_fossils.tsv`, `tipdate_bears_ffbd_vs_revbayes.png`, `tipdate_sim_ffbd_vs_truth.tsv`, `tipdate_sim_clade_ages.tsv`, `tipdate_tetraodontiformes_vs_troyer.tsv`, `tipdate_tetraodontiformes_places.tsv`, `tipdate_tetraodontiformes_clades_vs_troyer.tsv`, `tipdate_tetraodontiformes_clades_vs_troyer.png`, `tipdate_tetraodontiformes_three_trees.png`, `tipdate_validation.png`, `tipdate_sim_free_clade_ages.tsv`, `tipdate_sim_free_fossils.tsv`, `tipdate_fossil_clade_check.tsv`; 10d: in [VALIDATION.md](VALIDATION.md#10d-the-same-matrix-reduced-against-revbayes) |
| 10.0, relaxed morphological clock | `sim_te.py --morph-sigma`, `tipdate_subset_morph.py`, `compare_tipdate.py` | `tipdate_sim_relaxed_morph_clock.tsv` (TD-fFBD and RevBayes), `tipdate_sim_convergence.tsv` (effective sample size and agreement of each set, strict and relaxed clocks) |
| 10e | `tipdate_acanth_places.py`, `tipdate_chain_check.py`, `tipdate_figure.py`, `tipdate_three_trees.py`, `compare_tipdate.py` | `tipdate_acanthuriformes_*.tsv`, `tipdate_acanthuriformes_vs_mrbayes_3ways.png`, `tipdate_acanthuriformes_three_trees.png`, `tipdate_acanthuriformes_her_topology_trees.png` |
| 10f | `ffbd_tipdate.py`, `te_fbd.Rev`, `te_fbd.sh`, `compare_tipdate.py`, `tipdate_td_figure.py`, `tipdate_overview_figure.py` (all the tests of tip dating in one figure) | `td_clade_ages.tsv`, `td_fossil_places.tsv`, `td_living_as_fossils.tsv`, `td_parts.tsv`, `td_sparse.tsv`, `td_summary.tsv`, `td_vs_truth.tsv`, `td_convergence.tsv`, `tipdate_td_ffbd_vs_revbayes.png`, `tipdate_overview.png` |
| Figures | `validation_figures.py` | `validation/*.png` |

## Citation and license

The paper is not yet published. The code is under the [MIT license](LICENSE): anyone may use, change and share it, as long as the copyright notice stays with it. Published data sets used in the examples and tests remain under the terms of their original sources; please cite those papers when you use them.

## References

- Arcila D, Pyron RA, Tyler JC, Ortí G, Betancur-R R (2015). An evaluation of fossil tip-dating versus node-age calibrations in tetraodontiform fishes (Teleostei: Percomorphaceae). *Molecular Phylogenetics and Evolution* 82: 131-145.
- Bannikov AF, Tyler JC, Arcila D, Carnevale G (2017). A new family of gymnodont fish (Tetraodontiformes) from the earliest Eocene of the Peri-Tethys (Kabardino-Balkaria, northern Caucasus, Russia). *Journal of Systematic Palaeontology* 15: 129-146.
- Barido-Sottani J, Aguirre-Fernández G, Hopkins MJ, Stadler T, Warnock R (2019). Ignoring stratigraphic age uncertainty leads to erroneous estimates of species divergence times under the fossilized birth-death process. *Proceedings of the Royal Society B* 286: 20190685.
- Budd GE, Mann RP (2024). Two notorious nodes: a critical examination of relaxed molecular clock age estimates of the bilaterian animals and placental mammals. *Systematic Biology* 73: 223-234.
- Cook SR, Gelman A, Rubin DB (2006). Validation of software for Bayesian models using posterior quantiles. *Journal of Computational and Graphical Statistics* 15: 675-692.
- Demotte P, Panchaksaram M, Kumarasinghe H, Ly-Trong N, dos Reis M, Minh BQ (2025). IQ2MC: a new framework to infer phylogenetic time trees using IQ-TREE 3 and MCMCTree with mixture models. EcoEvoRxiv, doi:10.32942/X2CD2X.
- dos Reis M, Yang Z (2011). Approximate likelihood calculation on a phylogeny for Bayesian estimation of divergence times. *Molecular Biology and Evolution* 28: 2161-2172.
- Economo EP, Narula N, Friedman NR, Weiser MD, Guénard B (2018). Macroecology and macroevolution of the latitudinal diversity gradient in ants. *Nature Communications* 9: 1778.
- Felsenstein J (1985). Confidence limits on phylogenies: an approach using the bootstrap. *Evolution* 39: 783-791.
- Gavryushkina A, Welch D, Stadler T, Drummond AJ (2014). Bayesian inference of sampled ancestor trees for epidemiology and fossil calibration. *PLoS Computational Biology* 10: e1003919.
- Heath TA, Huelsenbeck JP, Stadler T (2014). The fossilized birth-death process for coherent calibration of divergence-time estimates. *PNAS* 111: E2957-E2966.
- Heled J, Drummond AJ (2010). Bayesian inference of species trees from multilocus data. *Molecular Biology and Evolution* 27: 570-580.
- Höhna S, Landis MJ, Heath TA, et al. (2016). RevBayes: Bayesian phylogenetic inference using graphical models and an interactive model-specification language. *Systematic Biology* 65: 726-736.
- Kumar S, Stecher G, Li M, Knyaz C, Tamura K (2018). MEGA X: Molecular Evolutionary Genetics Analysis across computing platforms. *Molecular Biology and Evolution* 35: 1547-1549.
- Lim W, Raskin LY, Li JK, Huelsenbeck JP, Nielsen R (2026). Estimating divergence times and diversification rates with the unresolved fossilized birth-death process. bioRxiv, doi:10.64898/2026.09.10.749957.
- Mai U, Charvel E, Mirarab S (2024). Expectation-maximization enables phylogenetic dating under a categorical rate model. *Systematic Biology* 73: 823-838.
- Mirarab S, Reaz R, Bayzid MS, Zimmermann T, Swenson MS, Warnow T (2014). ASTRAL: genome-scale coalescent-based species tree estimation. *Bioinformatics* 30: i541-i548.
- Mendes FK, Bouckaert R, Carvalho LM, Drummond AJ (2025). How to validate a Bayesian evolutionary model. *Systematic Biology*, doi:10.1093/sysbio/syae064.
- Paradis E (2013). Molecular dating of phylogenies by likelihood methods: a comparison of models and a new information criterion. *Molecular Phylogenetics and Evolution* 67: 436-444.
- Quintero I, Andréoletti J, Silvestro D, Morlon H (2025). Loss of macroevolutionary species fitness explains the rise and fall of clades. *Nature Ecology & Evolution* 9: 2346-2357.
- Rincon-Sandoval M, Duarte-Ribeiro E, Davis AM, et al. (2020). Evolutionary determinism and convergence associated with water-column transitions in marine fishes. *PNAS* 117: 33396-33403.
- Rincon-Sandoval M, et al. (2024). Ecological diversification of sea catfishes is accompanied by genome-wide signatures of positive selection. *Nature Communications* 15: 10040.
- Ronquist F, Lartillot N, Phillips MJ (2016). Closing the gap between rocks and clocks using total-evidence dating. *Philosophical Transactions of the Royal Society B* 371: 20150136.
- Ronquist F, Teslenko M, van der Mark P, et al. (2012). MrBayes 3.2: efficient Bayesian phylogenetic inference and model choice across a large model space. *Systematic Biology* 61: 539-542.
- Saladin B, Leslie AB, Wüest RO, et al. (2017). Fossils matter: improved estimates of divergence times in *Pinus* reveal older diversification. *BMC Evolutionary Biology* 17: 95.
- Santaquiteria A, Miller EC, Rosas-Puchuri U, Pedraza-Marrón CR, Troyer EM, Westneat MW, Carnevale G, Arcila D, Betancur-R R (2025). Colonization dynamics explain the decoupling of species richness and morphological disparity in syngnatharian fishes across oceans. *The American Naturalist* 205(3), doi:10.1086/733931.
- Santaquiteria A, Arcila D, Carnevale G, Rincon-Sandoval M, Melendez-Vazquez F, White WT, Baldwin CC, Westneat MW, Ortí G, Tyler JC, Betancur-R R (2026). Ecological and genomic signatures of the convergent evolution of planktivory in fossil and living reef fishes over deep time. *Nature Communications* 17: 6739, doi:10.1038/s41467-026-73110-3.
- Santaquiteria A, Siqueira AC, Duarte-Ribeiro E, et al. (2021). Phylogenomics and historical biogeography of seahorses, dragonets, goatfishes, and allies (Teleostei: Syngnatharia): assessing factors driving uncertainty in biogeographic inferences. *Systematic Biology* 70: 1145-1162.
- Silvestro D, Tejedor MF, Serrano-Serrano ML, et al. (2019). Early arrival and climatically-linked geographic expansion of New World monkeys from tiny African ancestors. *Systematic Biology* 68: 78-92.
- Šmíd J, Tolley KA (2019). Calibrating the tree of vipers under the fossilized birth-death model. *Scientific Reports* 9: 5510.
- Smith SA, O'Meara BC (2012). treePL: divergence time estimation using penalized likelihood for large phylogenies. *Bioinformatics* 28: 2689-2690.
- Stadler T (2010). Sampling-through-time in birth-death trees. *Journal of Theoretical Biology* 267: 396-404.
- Stadler T, Kühnert D, Bonhoeffer S, Drummond AJ (2013). Birth-death skyline plot reveals temporal changes of epidemic spread in HIV and hepatitis C virus (HCV). *PNAS* 110: 228-233.
- Stadler T, Yang Z (2013). Dating phylogenies with sequentially sampled tips. *Systematic Biology* 62: 674-688.
- Szöllősi GJ, Höhna S, Williams TA, Schrempf D, Daubin V, Boussau B (2022). Relative time constraints improve molecular dating. *Systematic Biology* 71: 797-809.
- Talts S, Betancourt M, Simpson D, Vehtari A, Gelman A (2018). Validating Bayesian inference algorithms with simulation-based calibration. arXiv:1804.06788.
- Tamura K, Battistuzzi FU, Billing-Ross P, Murillo O, Filipski A, Kumar S (2012). Estimating divergence times in large molecular phylogenies. *PNAS* 109: 19333-19338.
- Thorne JL, Kishino H, Painter IS (1998). Estimating the rate of evolution of the rate of molecular evolution. *Molecular Biology and Evolution* 15: 1647-1657.
- Troyer EM, Betancur-R R, Hughes LC, Westneat M, Carnevale G, White WT, Pogonoski JJ, Tyler JC, Baldwin CC, Ortí G, Brinkworth A, Clavel J, Arcila D (2022). The impact of paleoclimatic changes on body size evolution in marine fishes. *PNAS* 119: e2122486119.
- Wang S, Luo H (2025). Dating the bacterial tree of life based on ancient symbiosis. *Systematic Biology* 74: 639-655.
- Xie W, Lewis PO, Fan Y, Kuo L, Chen MH (2011). Improving marginal likelihood estimation for Bayesian phylogenetic model selection. *Systematic Biology* 60: 150-160.
- Zhang C, Stadler T, Klopfstein S, Heath TA, Ronquist F (2016). Total-evidence dating under the fossilized birth-death process. *Systematic Biology* 65: 228-249.
