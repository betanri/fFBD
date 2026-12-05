# Fast FBD (fFBD)

A fast Bayesian program that dates phylogenies with fossils, using the **fossilized birth-death (FBD)** process. It is built for trees of hundreds to thousands of species, where standard FBD programs are too slow.

> **Status: research software, not yet published.** The math and the sampling have passed strict tests. fFBD (given a phylogram) matches full-DNA FBD (given the DNA) on two test clades. On simulated trees it dated nodes more accurately than seven other phylogram-based dating methods (RelTime, treePL, MD-Cat and four chronos models), even with few fossils. See [Does it work? Short answers](#does-it-work-short-answers) and [Validation](#validation-how-ffbd-was-tested) before using results.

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
    - [The input file](#the-input-file)
    - [Crown and stem rules](#crown-and-stem-rules)
    - [Clades of fossils](#clades-of-fossils)
    - [Node calibrations](#node-calibrations)
- [Main options](#main-options)
    - [Heated chains](#heated-chains)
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
    - [5. Which choices change the dates most? The genes, the clock model, the sampling fraction](#5-which-choices-change-the-dates-most-the-genes-the-clock-model-the-sampling-fraction)
    - [6. Does it converge and stay fast on trees of thousands of species?](#6-does-it-converge-and-stay-fast-on-trees-of-thousands-of-species)
    - [7. Is fFBD more accurate than other phylogram-based dating methods (RelTime, treePL, chronos, MD-Cat)?](#7-is-ffbd-more-accurate-than-other-phylogram-based-dating-methods-reltime-treepl-chronos-md-cat)
    - [8. Does rate diffusion find real changes in speciation and extinction through time? Simulated trends, and the trees of Quintero et al. (2025)](#8-does-rate-diffusion-find-real-changes-in-speciation-and-extinction-through-time-simulated-trends-and-the-trees-of-quintero-et-al-2025)
    - [Summary: what these tests prove, and what they do not](#summary-what-these-tests-prove-and-what-they-do-not)
    - [Why fFBD may give better dates than full-DNA FBD on real data: all the genes, and the clock and rate shifts chosen by fit](#why-ffbd-may-give-better-dates-than-full-dna-fbd-on-real-data-all-the-genes-and-the-clock-and-rate-shifts-chosen-by-fit)
    - [How to rerun each test: scripts and result files](#how-to-rerun-each-test-scripts-and-result-files)
    - [References: the papers cited](#references-the-papers-cited)
- [Known limits](#known-limits)
- [Citation and license](#citation-and-license)

## The idea

To date a tree, fossils have to be tied to it. There are two ways to do that.

| | Node dating | FBD dating |
|---|---|---|
| What a fossil becomes | An age limit on a node of the tree | A tip of the tree, with its own age window |
| Fossils used | The oldest fossil of each node; the rest are dropped | All of them |
| Where the dates come from | The DNA, between the age limits the user sets | The DNA, plus one model of speciation, extinction and fossil sampling that explains the living species and every fossil together |

FBD dating uses more of the fossil record, but standard FBD programs recalculate the DNA likelihood at every step and become extremely slow on large trees. fFBD (program `ffbd`) makes FBD dating practical on large trees with three ideas:

1. **The phylogram shortcut.** The DNA alignment is summarized once, as a tree of branch lengths with a standard error for each branch. The standard error says how precisely the DNA measures that branch: the alignment's sites are resampled at random many times (bootstrap replicates), the branch lengths are re-estimated on each copy, and a branch's error is how much its length varies across copies ([details](#branch-lengths-and-their-standard-errors)). The program then asks how well each proposed set of dates and rates explains those branch lengths, instead of recalculating the full DNA likelihood. Because the DNA is read only once, the branch lengths can come from all the genes of a genome-scale data set. Full-DNA FBD is in practice limited to a few dozen genes.
2. **Local updates.** When one age changes, only the affected terms are recalculated. Cost per step does not grow with tree size.
3. **Clock fitting.** Five clock models are built in. Their fit can be measured on the same phylogram (`--ss`), so the clock is chosen by fit on the tree being dated, not by habit. With full-DNA FBD, this kind of fitting is practical only for small clades.

On one CPU core it runs about **2.6 million MCMC proposals per second**, with no slowdown between 1,185 and 2,424 tips.

## What goes in and what comes out

fFBD does not build a tree. It takes a tree of living species that you already have, adds the fossils, and returns that tree with dates.

**You give it** a rooted tree of living species with branch lengths and their standard errors, a list of fossils with age windows, the clade each fossil belongs to, the share of living species in the tree, and a prior on the root age. [What you need](#what-you-need) describes each input.

**You get** a posterior sample of dated trees with the fossils as tips, and a log of node ages and rates that opens in Tracer.

### What is fixed and what is estimated

fFBD keeps the relationships among living species and a few settings fixed. It estimates the dates and everything that follows from them.

| Fixed | Estimated |
|---|---|
| The relationships among living species | Ages of all nodes |
| Sampling fraction of living species (rho) | Speciation, extinction and fossil sampling rates |
| Fossil clade constraints and age windows | Where each fossil attaches, within its constraint |
| Clock model (chosen by fit beforehand; see [Choosing the clock](#choosing-the-clock)) | Clock parameters (mean rate, and the rate variation of the chosen clock) |
| | Each fossil's age, within its window |
| | Whether a fossil is a sampled ancestor |
| | Rates of molecular evolution, per branch |

**Use it when** you have many fossils and a tree of living species estimated from genomic data, and full-DNA FBD is too slow.

**Be careful with** very short or poorly supported branches, where a Normal approximation of branch length is doubtful.

### Tree uncertainty

fFBD does not estimate the topology of living species: it dates a given tree. To carry topological uncertainty into the dates, date several trees and report the spread of ages across them. Good choices are trees estimated from different subsets of the genomic data (for example, different sets of loci), each by both concatenation and coalescent (species-tree) methods (as in Rincon-Sandoval et al. 2020, 2024; Santaquiteria et al. 2021, 2025). In one way this is a stronger test than dating trees from one Bayesian posterior: posterior trees all come from the same alignment and model, while trees from different subsets rest on different data. Coalescent trees give branch lengths in coalescent units, so first estimate substitution branch lengths on each topology from the alignment, for example ML branch lengths on the fixed tree; fFBD needs substitutions per site. Each tree takes hours with fFBD, so dating tens of trees is practical.

## Does it work? Short answers

fFBD is new code, and it replaces the DNA with a phylogram. Both need to earn trust. Its likelihood is a new C++ implementation of published equations, written with the help of an AI coding assistant (Claude, Anthropic); it does not call RevBayes, BEAST2 or MrBayes ([where the math comes from](#where-the-math-comes-from-published-fbd-equations-re-coded-in-c)). The validation is organized as eight questions.

| # | Question | Answer |
|---|---|---|
| | **Is the program correct?** | |
| 1 | Is the math right? | **Yes.** Every term matches RevBayes to within 4e-9 (rounding error). |
| 2 | Does fFBD recover values we already know? | **Yes.** Simulations with known truth pass on trees of 2 to 8,056 living species. |
| 3 | Do MrBayes and RevBayes give the same ages as fFBD? | **Yes.** MrBayes agrees within 0.5%. RevBayes 1.3.2 differs because of one move; with that move off, it agrees too. |
| | **Does the phylogram shortcut cost anything?** | |
| 4 | Does replacing the DNA with a phylogram change the dates? | **No, under the same model.** The differences are as small as those between DNA chains of the same analysis. |
| 5 | Which choices change the dates most? | **The genes behind the branch lengths, and the clock model.** The sampling fraction matters less. |
| | **Is it practical, and is it worth it?** | |
| 6 | Does it converge and stay fast on trees of thousands of species? | **Yes.** Chains converge at 2,424 species, and speed does not drop with tree size. |
| 7 | Is fFBD more accurate than other phylogram-based dating methods (RelTime, treePL, chronos, MD-Cat)? | **Yes, on simulated trees, even with few fossils.** fFBD had the lowest mean error of the eight methods in every test. Its age error was 1.5 to 1.8 times smaller than the best of the other seven with few fossils, and 2.6 to 3.5 times smaller with many. |
| | **Does the rate diffusion option work?** | |
| 8 | Does rate diffusion find real changes in speciation and extinction through time? | **For speciation, mostly; for extinction, no.** On simulated trees it found a true fall in speciation in 9 and 13 of 15 trees, and no false trend. On the trees of Quintero et al. (2025) its speciation trend went the same way as theirs in 13 of 21 groups and never the opposite way. Trends in extinction are not recovered. |

[Validation](#validation-how-ffbd-was-tested), below, takes the questions one at a time, with the plots. It also lists what the validation does **not** show: that the dates of real clades are true, that the clock is right, or that the topology is right.

The result of question 7 in one line: fFBD was on average more accurate than every other phylogram-based method, even with few fossils, and with 5 times more fossils its age error fell by a third to a half while the others, which are all node-dating methods, did not improve ([figure](#7-is-ffbd-more-accurate-than-other-phylogram-based-dating-methods-reltime-treepl-chronos-md-cat)).

## Install

You need a C++17 compiler and nothing else.

```bash
git clone https://github.com/betanri/fFBD.git
cd fFBD
make
```

To check the build, run `make test` (about a minute). It runs every clock on both examples with a full recomputation of the posterior after every proposal, a short stepping-stone run, and the bears example, and reports `all tests passed`.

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

The next step is your own data. The sections below explain each input ([What you need](#what-you-need)), the options ([Main options](#main-options)) and how to choose the clock and the rate model ([Choosing the model](#choosing-the-model)).

## What you need

An analysis needs three things: a tree of living species with branch lengths and their standard errors, the fossils with their ages and clades, and a few settings (sampling fraction, root age prior, clock). The table lists every input, and the subsections explain the ones that need more.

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

**2. Without the alignment: the SE rule.** When you have only a phylogram, for example branch lengths from a genome-scale tree pruned to your clade, the SE of a branch of length b is set to sqrt(b / 20,000), and at least 1 / 20,000. This is the spread expected if the branch's substitutions had been counted on 20,000 sites (a Poisson count): longer branches get larger SEs in absolute terms but smaller ones relative to their length.

```
python3 scripts/fish_fast.py rule tree.nwk out/          # rooted phylogram, lengths in substitutions per site
python3 scripts/fish_fast.py rule tree.nwk out/ 50000    # optional: another number of sites
```

On the two test clades, the SE rule and 500 bootstrap replicates of the same genes gave the same dates (test 5a: "How the standard errors were computed makes no difference"). The bootstrap is still the better choice when you have the alignment, because it measures the uncertainty of your own data instead of assuming it.

**Partition the branch lengths.** Fit them by gene and codon position, or with a scheme merged by ModelFinder (IQ-TREE `-p partitions.nex -m MFP+MERGE`). A single model for all sites gets short branches wrong: young nodes come out too old relative to old ones, and their intervals miss the true age more often (test 5f).

### The input file

All inputs go in one text file. `examples/example_input.txt` shows every section: the settings, then `tips`, `initial_tree`, `constraints`, `extant_nodes`, `branches` and `terms`. If your inputs are already in RevBayes-style files, `scripts/ffbd_convert.py` builds this file for you.

**You do not need a starting tree.** MCMC needs one valid tree to start from: fossils attached, every constraint, crown or stem rule and calibration satisfied. If the input folder has no `initial.nwk`, the converter builds one:

- each fossil goes on the stem of its clade, at its minimum age;
- crown-rule and daughter-stem fossils go inside the crown, on the stem of its first daughter group;
- a clade of fossils only is built as one small clade and goes, as a unit, on the stem of the smallest constraint with living species that holds it;
- node ages are pushed up wherever a fossil or calibration needs it.

It prints `starting tree built automatically`. `--write-start FILE` saves the tree, and `--auto-start` uses it even when `initial.nwk` exists. The start does not affect the result: from an automatic and from a supplied start, the node ages agree within chain noise (test 6d).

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
- Validation: test 6e in [VALIDATION.md](VALIDATION.md).

### Node calibrations

Node calibrations are optional hard age limits on a node, as in node dating. Most analyses do not need them.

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
| `--print N`, `--tree-print N` | How often to log parameters and trees |
| `--checkpoint N`, `--resume` | Save progress and continue a run exactly where it stopped |
| `--mode control` | Run without molecular data, to see what the fossils and priors alone imply |
| `--log-rates` | Also log branch rates |
| `--clock exp\|ln\|gam\|igr\|acln` | Clock model. Always set it, after fitting the clocks ([Choosing the clock](#choosing-the-clock)). If omitted, `exp` is used and a warning is printed |
| `--ss K --ss-gens G` | Instead of a normal run, estimate the marginal likelihood of the phylogram by stepping-stone sampling with K+1 powers, to compare clock models |
| `--ss-power fbd` | With `--ss`: put the powers on the FBD density instead, to compare rate models (no shifts, fixed or estimated shifts) |
| `--rate-shifts SPEC` | Rate shifts: fixed times, `grid:K`, `free:K`, windows `lo:hi`, or `mass-extinctions` (The skyline model, below) |
| `--rate-diffusion lambda,mu` | Speciation and/or extinction change smoothly from one interval to the next, with a diffusion parameter estimated from the data (Rate diffusion through time, below) |
| `--heated K` | Run K heated copies of the chain and log the cold one, for posteriors with several peaks (Heated chains, below) |
| `--check` | Check internal consistency while running (slow) |
| `--rb-sa-move` | **Testing only; never use for dating.** Imitates the RevBayes sampled-ancestor move `mvCollapseExpandFossilBranch` (validation test 3b). That move is not reversible when fossils have age ranges: it can accept a collapse whose reverse expansion is impossible, so it samples the wrong posterior. The default move is exact |

### Heated chains

Heated chains help a run that gets stuck on one of several possible answers. Most analyses do not need them.

On a large tree the posterior of estimated shift times can have several separate peaks, and a single chain can stay on one of them. Two chains with different seeds that disagree on the shift times show this. `--heated K` runs K copies of the chain side by side (Metropolis-coupled MCMC). Copy r targets the posterior with the FBD density raised to the power H^(r/(K-1)), H = `--hottest` (default 0.3), so the hotter copies cross between peaks more easily. Every `--swap-every` proposals two neighbouring copies may swap states. Only the cold copy (power 1) is logged, so the output is a sample of the posterior.

| Option | Meaning |
|---|---|
| `--heated K` | Number of copies (2 or more) |
| `--hottest H` | Power of the hottest copy, between 0 and 1 (default 0.3) |
| `--heat-on fbd\|all` | Heat the FBD density only (default), or the FBD density and the phylogram |
| `--swap-every N` | Proposals of each copy between swap attempts (default 1000) |
| `--threads T` | Threads (default one per copy); the output does not depend on it |

- The end of the run prints the swap acceptance between neighbouring copies. If one pair rarely swaps (below about 0.05), the heats are too far apart: add copies or raise `--hottest`. On a tree of thousands of tips the FBD density is very sharp, so neighbouring copies need powers that differ by about 0.01.
- Copies wait for each other at every swap, and a few moves take much longer than the rest on large trees. Use `--swap-every 10000` or more on trees of thousands of tips: on 1,192 living species with 8 copies and one estimated shift, it halved the run time against 1000.
- Heated chains also work with `--ss` (the stepping-stone power multiplies the heats) and with `--checkpoint` and `--resume`.
- A run with K copies does K times the work. Use it when two plain chains disagree, and still run two heated chains with different seeds and check that they agree.
- Validation: test 2e in [VALIDATION.md](VALIDATION.md).

## The model

The model has three parts. The FBD process describes how lineages split, die out and leave fossils. The clock describes how fast the DNA changes on each branch. The phylogram is the data that ties the two together. In detail:

- Fossilized birth-death process with sampled ancestors, conditioned on the root age (or the origin). Rates are constant by default, or piecewise-constant between shift times, fixed or estimated (skyline FBD, below). The density matches RevBayes 1.3.2 `dnBDSTP` (with `timeline` when there are shifts) inside `dnConstrainedTopology`.
- Fossil ages are uniform within their windows.
- Conditioning is on the root (or origin) time only, as RevBayes `condition="time"`: the density is not divided by the probability that the lineages survive and are sampled.
- Root priors: normal, uniform, or soft-bound uniform (`root_prior soft MIN MAX SD P`). The origin prior (origin conditioning) is uniform only. A soft bound has probability P inside [MIN, MAX], spread uniformly, and 1 - P outside, split equally between two half-normal tails with standard deviation SD. This differs from RevBayes 1.3.2, whose soft bound weights the tails by 1 - P/2: that density does not integrate to 1, and puts 36% of the prior outside the bounds for P = 0.95 instead of 5% (found by an independent code audit, November 2026; fixed in fFBD).
- Data: for each branch, observed length ~ Normal(rate x time, standard error). The two branches at the root share one observation.

### The clock model (rate changes across branches)

The molecular substitution rate can differ from branch to branch, so lineages and clades can evolve at different speeds. There is no built-in trend through time.

- One rate per branch of the living-species tree, with mean rate m ~ Exp(10). Five clock priors (`--clock`):
    - `exp`: each rate ~ Exponential(mean m).
    - `ln`: uncorrelated lognormal, mean m.
    - `gam`: each rate ~ Gamma(shape k, mean m).
    - `igr`: independent gamma rates as in MrBayes; the rate variance shrinks on longer branches.
    - `acln`: autocorrelated lognormal; each branch's rate is centered on its parent branch's rate, with variance growing with branch duration.
- The clock with the best fit can be chosen by marginal likelihood (`--ss`; test 5c).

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
- Validation: test 1b in [VALIDATION.md](VALIDATION.md) (density equals RevBayes on 1,012 states, cache check, prior recovery, simulation-based calibration).

**Estimated shift times.** The shift times can be parameters of the model:

| `--rate-shifts` | Shift times |
|---|---|
| `66,201.3` | Fixed (as above) |
| `free:K` | K times estimated anywhere in a window, ordered; prior uniform (density K!/W^K). Window: `--shift-window lo,hi`, default 0 to the oldest fossil's minimum age |
| `60:72,195:207` | One time estimated in each window, prior uniform on the window (windows must not overlap). A plain number in the list stays fixed |
| `mass-extinctions` | Fixed at the major extinction events younger than the oldest fossil: K-Pg 66.0, end-Triassic 201.4, end-Permian 251.902, end-Devonian 358.9, Late Devonian (Frasnian-Famennian) 371.1, end-Ordovician 443.8 Ma (ICS chart) |

- Three moves change the times. `shift_time` slides one time or redraws it between its neighbours. `shift_data` proposes a time where the fossils and the tree make a change in fossil sampling likely, and can redraw the fossil-sampling rates of the two intervals with it. `shift_relocate` (`free:K`, K of 2 or more) takes one shift out and puts it back anywhere in the window, so a shift can jump over the others. Each move has weight 5 per estimated time. All are exact Metropolis-Hastings moves. The log gets `shift_time[1]`, ... (youngest first).
- When fossil sampling may change at the shifts, an estimated shift tends to land on a rich fossil bed, where many fossils date to a short interval, rather than on a change in speciation or extinction. With `shift_rates lambda,mu` fossil sampling stays the same in every interval, so the shifts are about speciation and extinction only.
- Each extra shift adds an interval with three more rates. Choose the number of shifts by marginal likelihood ([Choosing the rate model](#choosing-the-rate-model)), not by adding shifts until the dates stop changing.
- Validation: tests 1c and 2d in [VALIDATION.md](VALIDATION.md) (exact numerical integration, simulation-based calibration, recovery of the number of shifts).

### Rate diffusion through time (a diffusion parameter for speciation and extinction)

Rate diffusion lets speciation and extinction change gradually through time, and estimates how fast they change. It is the diffusion idea of Quintero et al. (2025), applied to the rates of the whole clade.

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
- Without `--rate-diffusion` the output is byte-identical to the previous version.

**What it is not: rates that differ between lineages.** In Quintero et al. (2025) every lineage has its own speciation and extinction rate, inherited at speciation and diffusing along each branch. That model has no formula for its likelihood: the authors' program, Tapestree, simulates the unseen extinct lineages and the rate of every branch, on trees that are already dated. In fFBD all lineages alive at one time share the same rates, which is what keeps the formula and the speed. The two can be combined: date with fFBD, then run Tapestree on the dated trees.

**The two routes, side by side.** Both were run on the same simulated data ([question 8](#8-does-rate-diffusion-find-real-changes-in-speciation-and-extinction-through-time-simulated-trends-and-the-trees-of-quintero-et-al-2025)).

| | Diffusion through time, inside fFBD | Diffusion along each lineage: Tapestree on fFBD's dated trees |
|---|---|---|
| How to run | `--rate-diffusion lambda,mu` | `julia scripts/fbdd_tapestree.jl run1.trees RHO out` (needs Julia and Tapestree) |
| What diffuses | The rates of the whole clade, from one time interval to the next | The rates of every lineage, along every branch |
| Dates | Estimated in the same run as the rates | Taken as given: it runs after the dating, one dated tree at a time |
| Likelihood | The skyline FBD formula | No formula: the unseen lineages and their rates are simulated |
| What it can tell | Whether speciation or extinction rose or fell through time, and how unevenly | The same, and which lineages have the faster rates |
| Run time, 122 living species and 89 fossils | About 40 seconds for 40 million proposals | 6 to 18 minutes per dated tree for 100,000 iterations; the paper used 5.5 million per tree |
| Tested here | Simulation-based calibration, a recovery study on 60 trees, and the trees of Quintero et al. (2025) | It reads fFBD's trees unchanged; short runs on 6 data sets, not a validation |

**Validation.** How rate diffusion was tested, and which of its results can be trusted, is under Validation, [question 8](#8-does-rate-diffusion-find-real-changes-in-speciation-and-extinction-through-time-simulated-trends-and-the-trees-of-quintero-et-al-2025): simulated data with known trends, and the dated trees of Quintero et al. (2025).

## Choosing the model

The clock and the rate model are both chosen by marginal likelihood, estimated by stepping-stone sampling (`--ss`) on the phylogram being dated.

### Choosing the clock

**Highly recommended before dating: choose the clock by fit.** fFBD has five clock models (`--clock`), and on the same DNA a different clock moved some dates by about 10 million years (test 5b), more than the phylogram shortcut ever does. Fit all five on your own phylogram, then date with the best one.

| Clock | Each branch rate |
|---|---|
| `exp` | Exponential around the mean rate |
| `ln` | Lognormal around the mean rate (uncorrelated) |
| `gam` | Gamma around the mean rate |
| `igr` | Gamma whose spread shrinks on longer branches (independent gamma rates, as in MrBayes) |
| `acln` | Lognormal around the rate of its parent branch (autocorrelated) |

To choose one, estimate the marginal likelihood of each by stepping-stone sampling (`--ss K`, with K+1 powers between posterior and prior), then keep the highest. Step 1 of the [quick start](#quick-start) shows the commands; on the example this takes a few seconds per clock.

- **Reading the result.** A difference of more than about 5 log units is strong evidence for the better clock. Smaller differences mean the data hardly prefer one clock; report the dates under the top two clocks.
- **Settings for real trees.** Use many more proposals per power: test 5c uses 64 powers, each with 250 million proposals after 50 million of burn-in. Repeat with a second seed to check that the estimate is stable.

### Choosing the rate model

A rate model says whether speciation, extinction and fossil sampling stayed constant or changed at certain times. Like the clock, it is chosen by fit.

Rate models (no shifts, K estimated shifts, fixed or preset shifts) are compared by the marginal likelihood of the whole model, including the FBD density of the tree and fossils. Use `--ss K --ss-power fbd`: the stepping-stone powers go on the FBD density, while the phylogram stays at full weight. Everything else has the same prior in every rate model, so differences of `stepping_stone` in `PREFIX.ml.tsv` are log Bayes factors between rate models. (The default `--ss-power data` puts the powers on the phylogram; that compares clocks, not rate models.) A difference above 3 log units is strong support, above 5 very strong (Kass and Raftery 1995). Run two replicates of each model; they should agree within about 1 log unit, or the run needs more powers or more proposals per power.

```
for m in none free:1 free:2 free:3 mass-extinctions; do
  ./ffbd run input.txt --prefix ss_${m/:/} --clock gam --burnin 1000000 --rate-shifts $m --ss 100 --ss-power fbd --ss-gens 2000000 --ss-burn 200000 --ss-every 1000
done
```

On large trees the FBD density changes steeply near full power, so they need many more powers and longer runs per power than small ones (several hundred powers on thousands of tips). Check that the replicates agree before comparing models.

## Validation: how fFBD was tested

fFBD is new code, and it replaces the DNA with a phylogram. Both need to earn trust. This section explains the validation in plain language, as the eight questions of the [short answers](#does-it-work-short-answers). For each one: why it matters, how it was tested, and the answer.

- All numbers, per-test details and result files are in [VALIDATION.md](VALIDATION.md) and `validation/`, with the same test numbers as here.
- The validation follows the standard recipe for Bayesian software (Cook et al. 2006; Talts et al. 2018; Mendes et al. 2025) and for FBD simulation studies (Heath et al. 2014; Barido-Sottani et al. 2019).

### Where the math comes from: published FBD equations, re-coded in C++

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

### The three kinds of input used in the tests: no data, a phylogram, or the full DNA

Each test gives the programs one of three kinds of input, so that each part of the model can be checked on its own.

fFBD's data are a **phylogram** estimated from the DNA: the branch lengths of the fixed tree of living species, in substitutions per site, each with a standard error ([how they are made](#branch-lengths-and-their-standard-errors)). The dating works from these numbers, not from the alignment's sites. Each test is labeled by what it uses:

- **No data**: fossils and priors only. This isolates the tree and fossil part of the model, where programs differ most.
- **Phylogram**: branch lengths and standard errors, estimated from DNA or simulated.
- **DNA**: the full alignment, analyzed by RevBayes or MrBayes as the reference. fFBD then gets a phylogram estimated from that same DNA.

The real test clades are Gobiaria (24 living species, 10 fossils) and Protacanthopterygii (22 living species, 14 fossils), each with 23 genes (16,107 sites), plus catfishes (713 living species, 94 fossils) and the RevBayes bear tutorial.

### 1. Is the math right? fFBD and RevBayes score the same trees, term by term

**In short.** Yes. For the same tree and the same values, fFBD and RevBayes give the same probability, to within rounding error.

**Why it matters.** Every result rests on the probability of a dated tree given the fossils and branch lengths. A small error there biases everything.

**How it was tested.** *No data and phylogram.* Fixed trees and parameter values were scored by fFBD and by RevBayes, the established FBD program, term by term: tree density, root prior, rate priors, branch-length terms and fossil windows. 89 states on 4 data sets.

**Answer.** The totals match to within 4e-9, which is rounding error (test 1). With rate shifts the density matches RevBayes too (test 1b). With estimated shift times, the posterior of the times and the marginal likelihood match exact numerical integration (test 1c).

### 2. Does fFBD recover values we already know? Simulated data where the truth is known

**In short.** Yes. On hundreds of simulated data sets, from 2 to 8,056 living species, fFBD's results hold the true values as often as they should.

**Why it matters.** Correct probabilities are not enough; the sampler also has to explore them correctly. Bugs in proposals or bookkeeping show up only here.

**How it was tested.** *No data, and simulated phylograms.* Hundreds of data sets were simulated from the model with known true values, using separate simulation code. If the sampler is correct, the true value falls at a random position among the posterior samples, so its rank is uniform. This is simulation-based calibration (SBC).

- **2a.** Small trees, 500 replicates in each of 3 settings, 13 quantities.
- **2b.** Realistic trees, 500 replicates of 2 to 8,056 living species and up to 15,838 fossils, 9 quantities.
- **2c.** A 3-species case with an exact answer.
- **2d.** Rate shifts: simulation-based calibration with estimated shift times (6 settings, 1,000 replicates each), and recovery of the number of shifts by marginal likelihood on 90 simulated trees. Repeated with the new shift-time moves.
- **2e.** Heated chains: simulation-based calibration (4 settings, 1,000 replicates each, then 2,000 more in each of the 2 settings with the most failures), and heated against plain chains on one data set (20 runs each).

**Answer.** All passed. In 4 of the first 9 heated-chain runs one quantity fell below the threshold; a larger repeat with new seeds and the direct comparison with plain chains found no difference ([VALIDATION.md](VALIDATION.md), test 2e). Testing found and fixed two bugs along the way (a cached rate sum and a checkpoint restart), and all tests were rerun after the fixes. Rate diffusion has its own question ([question 8](#8-does-rate-diffusion-find-real-changes-in-speciation-and-extinction-through-time-simulated-trends-and-the-trees-of-quintero-et-al-2025)).

### 3. Do MrBayes and RevBayes give the same ages as fFBD? Same tree, same fossils, no DNA

**In short.** MrBayes does: its node ages are within about 0.5% of fFBD's. RevBayes 1.3.2 differs because of one of its moves, and agrees once that move is switched off.

**Why it matters.** Two programs written from the same equations can still share a mistake in the way they move through tree space. Agreement between independent code is strong evidence.

**How it was tested.** *No data.* fFBD, MrBayes 3.2.7 and RevBayes 1.3.2 got the same fixed tree of living species, the same fossils with age windows, and the same fixed speciation, extinction, fossil sampling and root age (test 3a). With no data, all three should give the same node ages and the same number of sampled ancestors, meaning fossils that sit directly on a branch rather than on a side branch. Test 3b reran RevBayes with one move switched off.

**Answer.** fFBD and MrBayes agree (node ages within 0.4 to 0.6%, the same number of sampled ancestors). RevBayes finds about one extra sampled ancestor and makes young nodes up to a third older. The likely cause is the RevBayes move `mvCollapseExpandFossilBranch`, which is not reversible when fossils have age ranges (details in [VALIDATION.md](VALIDATION.md), test 3a). With it off, RevBayes agrees with fFBD within 0.4% (test 3b). The RevBayes developers have not yet confirmed this. BEAST2 was not used, because it cannot hold the tree of living species fixed while fossils move.

![fFBD, MrBayes and RevBayes on the same prior](validation/three_programs_no_data.png)

*Test 3a.* Each dot is a node. Top: how far each program is from MrBayes, in %. Blue (fFBD) sits on zero; orange (RevBayes) sits above it, mostly on young nodes. Bottom: the number of sampled ancestors per tree. fFBD and MrBayes match; RevBayes is shifted by about one.

### 4. Does replacing the DNA with a phylogram change the dates? fFBD against full-DNA FBD on the same genes

**In short.** No, when the genes and the model are the same. fFBD's ages differ from full-DNA FBD by 1.3 to 1.8%, which is no more than two DNA chains of the same analysis differ from each other.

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

### 5. Which choices change the dates most? The genes, the clock model, the sampling fraction

**In short.** The genes used for the branch lengths and the clock model change the dates more than the phylogram shortcut does. The sampling fraction matters less.

**Why it matters.** If the shortcut is not the weak link, users should know what is.

**How it was tested.**

- **5a. Which genes.** *DNA vs several phylograms.* Everything stayed the same except the phylogram given to fFBD: one from the same 23 genes, one from all genes (about 1,100 genes, 580,000 sites), and one from a genome-scale phylogram of a larger tree, pruned to the clade.
- **5b. Which clock, by a second DNA program.** *DNA vs phylogram.* MrBayes ran full-DNA FBD on the same 23 genes. MrBayes cannot run the clock that fFBD and RevBayes use (one exponential rate per branch), so it used independent gamma rates (IGR).
- **5c. Which clock fits best.** Clocks are compared by marginal likelihood, which measures how well each model predicts the data while penalizing extra flexibility (stepping-stone sampling; Xie et al. 2011). There are two complementary fits:
    - *DNA.* RevBayes on the 23 genes of the two test clades, with six clocks: strict, exponential (the clock used in tests 1 to 5b), lognormal, gamma, IGR and autocorrelated lognormal. Node ages are either fixed at the DNA estimates or estimated with fossil minimum ages.
    - *Phylogram.* fFBD itself (`--ss`) on the 1,184-species phylogram used for dating, with all five fFBD clocks.

    The best-fitting clock will be used for the final dates. With full-DNA FBD, this kind of clock fitting is practical only on small clades (see [Why fFBD may give better dates](#why-ffbd-may-give-better-dates-than-full-dna-fbd-on-real-data-all-the-genes-and-the-clock-and-rate-shifts-chosen-by-fit), below); fFBD can do it on the full tree being dated. Three of the clocks (gamma, IGR, autocorrelated lognormal) and the stepping-stone code are new, so they first passed the same kinds of checks as questions 1 and 2:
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

### 6. Does it converge and stay fast on trees of thousands of species?

**In short.** Yes. Chains converge at 1,185 and 2,424 species in about 2 hours on one core, and speed does not drop with tree size.

**Why it matters.** Large trees are the reason fFBD exists.

**How it was tested.** *Phylogram.*

- **6a. Convergence.** Two independent chains each were run at 1,185 and 2,424 species, with 20 billion proposals each (about 2 hours on one core).
- **6b. Crown and stem rules.** The optional rules that keep a fossil inside a crown, on its stem, or on the stem of one of its two daughter groups were compared with unconstrained runs filtered to the same rules.
- **6c. Speed.** Speed was measured at both tree sizes.
- **6d. Automatic starting tree.** Starting trees were built automatically for two small clades and for two 1,184-species sets (1,587 and 1,588 fossils, 430 constraints, crown and stem rules, node calibrations). The same analysis was then run from the automatic start and from a supplied one.
- **6e. Clades of fossils.** A clade of fossils only was tested by simulation-based calibration (3 settings, 500 to 1,000 replicates), by runs from different starts, and on the Gobiaria set, where the new move `regraft_clade` lets the clade visit every allowed branch.

**Answer.** The chains converge (effective sample sizes 500 to 800 for the main parameters; the two chains agree on node ages to 0.9% at the median). The rules behave exactly as intended (all quantities within 1.4 standard errors for the crown and stem rules and 1.7 for the daughter-stem rule). Every automatic starting tree passes all checks. From the automatic and the supplied start, node ages agree to 0.17 and 0.29% at the median (largest 0.7 and 1.1%), within chain noise. Speed is the same at both sizes, about 2.6 million proposals per second.

### 7. Is fFBD more accurate than other phylogram-based dating methods (RelTime, treePL, chronos, MD-Cat)?

**In short.** Yes, on simulated trees where the true ages are known. fFBD had the lowest error in every test, and its lead grew with the number of fossils: 1.5 to 1.8 times less error than the best other method with few fossils, 2.6 to 3.5 times less with many.

**What is compared.** fFBD against the phylogram-based dating methods in common use: RelTime, treePL, MD-Cat and four models of chronos. All eight start from the same input, a tree with branch lengths, so this is a like-for-like test of methods that date a phylogram. They differ in how they use fossils. The other seven are node-dating methods: each node keeps only its oldest fossil as a minimum age, and the other fossils are dropped. fFBD uses every fossil.

**Why it matters.** Questions 1 to 6 show that fFBD computes and samples the FBD model correctly. They do not show that it dates a phylogram better than the methods most dated trees come from. This question tests that, on simulated trees where the true ages are known.

**In short.** fFBD had the lowest mean error of the eight methods in every test. That holds even with few fossils: with only 10 calibrations per tree, and with sparse fossil records of about 30 to 50 fossils per tree. Its lead grew as fossils were added, because only fFBD can use them all.

**How it was tested.** *Simulated phylograms, known true ages.*

- **Trees.** 20 simulated trees of 93 to 120 living species, with the root at 100 Myr. Ten have bursts of fast speciation in the younger part of the tree ("main") and ten near the root ("early burst").
- **Rates.** Each tree got 4 phylograms, one for each way the substitution rate can vary: autocorrelated, uncorrelated, three discrete rates, and a burst of change at each speciation. That gives 80 data sets per test.
- **Methods.** fFBD and 7 other phylogram-based methods, all of them node-dating methods: RelTime, treePL, MD-Cat and four models of chronos (clock, discrete, correlated, relaxed). Every method got the same phylogram on the true topology and the same fossil information.
- **Rate model.** No method was told the true rate model. fFBD chose its clock for each data set by marginal likelihood, as a user would ([Choosing the clock](#choosing-the-clock)). The four chronos models were scored as four separate methods.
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

![fFBD against seven other phylogram-based dating methods on simulated trees](validation/ffbd_vs_node_dating_same_nodes.png)

*Test 7c.* Each point is the mean error of one method over 40 data sets (lower is better). The horizontal axis is the number of fossils per node of the tree (the figure calls a node an MRCA, the most recent common ancestor of a group). Along each line the species go from 100% to 50% to 25% while the fossils stay the same, and every point is scored on the same nodes. In each panel, the lines on the left have sparse fossils and those on the right dense fossils. fFBD (blue) drops from sparse to dense; the node-dating methods do not.

**Limits of this test.**

- **The simulations suit fFBD.** The fossils were simulated with the same kind of process that fFBD assumes, and its rule for branch-length standard errors matches how the phylograms were made. Real fossil records are patchier.
- **Node dating got minimum ages only,** plus the root interval, as is common practice. Maximum ages from expert judgment, which can help node dating, were not tested.
- **All methods used the true topology.**
- **Some node-dating runs failed and were repaired** so that every method could be scored on every data set (treePL on 130 of 480 data sets of test 7b). The repairs allow the same ages; they are listed in the details.

### 8. Does rate diffusion find real changes in speciation and extinction through time? Simulated trends, and the trees of Quintero et al. (2025)

**In short.** For speciation, mostly yes; for extinction, no. On simulated trees rate diffusion found a true fall in speciation in 9 and 13 of 15 trees, and no false trend on trees with constant rates. On the dated trees of Quintero et al. (2025) its speciation trend went the same way as theirs in 13 of 21 groups, and never the opposite way. Trends in extinction were not recovered in the simulations, and did not match the paper's.

**Why it matters.** [Rate diffusion](#rate-diffusion-through-time-a-diffusion-parameter-for-speciation-and-extinction) is an option for learning how speciation and extinction changed through time. It takes the diffusion idea of Quintero et al. (2025) and applies it to the rates of the whole clade, not to each lineage. Two things need checking: that the sampler is correct, and which of the trends it reports can be trusted.

**How it was tested.**

- **8a. Simulated data, where the truth is known.** *No data, and simulated phylograms.* First, simulation-based calibration (4 settings, 1,000 to 2,000 replicates each). Then 60 simulated trees of 11 to 836 living species in four scenarios: constant rates, speciation falls, extinction rises, and one sharp drop in speciation. Each tree was fitted with constant rates, independent intervals and diffusion. Tapestree, the program of Quintero et al. (2025), was run on 6 of the data sets, in short runs.
- **8b. The trees of Quintero et al. (2025).** *No DNA: the paper's dated trees, held fixed.* The paper analysed 27 groups, from horses to turtles, each as a set of dated trees with fossils. fFBD's rate diffusion was run on those same trees, with the tree and its dates held fixed, so that only the rate model differs: up to 10 trees per group, 2 seeds and 2 priors, 788 runs. 21 groups were run, of 1 to 327 living species and 6 to 1,064 fossils. Five groups have no living species, which fFBD needs, and lungfishes were not run. fFBD's rates through time were compared with the paper's average rate over its lineages through time. The archive of the paper holds its trees and scripts but not its results, so that average was **read by eye** from the paper's supplementary figures, at three times: oldest, middle and present.

**Answer, simulated data (8a).** Calibration passed in all four settings, after one early failure that did not repeat. On the 60 simulated trees:

- **The dates do not change.** Age error and coverage are the same for the three rate models. Rate diffusion is for learning about the rates, not for better dates.
- **A trend in speciation is found far more often.** Where speciation truly fell through time, diffusion detected the fall in 9 of 15 trees and independent intervals in 1 of 15; with one sharp drop, 13 against 7. On 15 constant-rate trees neither found a false trend.
- **Trends in extinction are not recovered.** A true rise in extinction was detected in 0 of 15 trees. Extinction is also underestimated by every fit. Quintero et al. (2025) give the same warning for their extinction diffusion.
- **Use the trend, the drift and sigma, not the rate of one interval.** With diffusion the 95% interval of a single interval's rate is too narrow: it held the true value in 61 to 79% of cases for speciation.
- **Model choice by marginal likelihood points the same way.** Diffusion was picked on 14 of 15 trees where speciation falls, and constant rates on 12 of 15 constant-rate trees. Diffusion fitted better than independent intervals on 52 of 60 trees. These estimates are noisy on large trees: two seeds picked the same model on 42 of 60 trees.
- **Tapestree on the same data.** On 6 of the data sets, in short runs, Tapestree found the fall in speciation in 3 of 3 (fFBD: 1 of 3). It also reported a rise in extinction in 5 of 6, including 2 of the 3 where extinction was constant. fFBD reported no extinction trend in any: it missed the true rises and made no false one.

![Rate diffusion through time: true and estimated rates](validation/rate_diffusion_recovery.png)

Speciation (top) and extinction (bottom) through time in four simulated scenarios, as the mean over 15 trees. Black is the true rate; blue is diffusion through time, orange independent intervals, grey constant rates. Green is Tapestree on fFBD's dated trees (three data sets per scenario, two scenarios). Blue follows the fall in speciation more smoothly than orange. No method follows extinction.

**Answer, the trees of Quintero et al. (2025) (8b).** "Change" compares the rate at the youngest time with the rate at the oldest: a rise, a fall, or flat.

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

*Test 8b.* Each point is one of the 21 groups. Horizontal: how much the rate changed from the oldest to the youngest time in the paper. Vertical: the same in fFBD, with its 95% interval. Points on the dashed line agree exactly; points above 0 on both axes rose in both. Filled points are groups where fFBD's change is clear. Speciation (left) follows the line; extinction (right) does not. Only some groups are named; all are in `validation/rate_diffusion_vs_paper.tsv`, and the rates through time of every group are plotted in [VALIDATION.md](VALIDATION.md), test 8b.

**Limits of this test.**

- **The paper's rates were read by eye** from its figures, at three times only. They are approximate.
- **Agreement with the paper is not truth.** The paper's rates are estimates too. Test 8b shows where two methods agree on the same trees; test 8a shows which trends can be trusted.
- **The two models differ.** The paper gives every lineage its own rates and one fossil sampling rate per geological epoch; fFBD gives the whole clade one rate per time interval. Their average through time should be similar, not identical.
- **Extinction.** Use rate diffusion for trends in speciation. A trend in extinction is reliable only when its interval is clearly away from zero, and a missing trend says nothing.
- **In the simulations** the shift times are fixed, there are 15 trees per scenario, and Tapestree was run far shorter than in its paper.

### Summary: what these tests prove, and what they do not

In short: the tests show that fFBD does the FBD calculation correctly, that the phylogram shortcut does not change the dates, and that it beats seven other methods on simulated trees. They do not show that the dates of any real clade are true.

**It shows that:**

- fFBD computes and samples the FBD model correctly (questions 1 and 2).
- An independent program, MrBayes, gives the same answer (question 3).
- Given the same DNA and model, the phylogram shortcut gives the same dates as analyzing the DNA (question 4).
- On simulated trees, fFBD gives more accurate dates than seven other phylogram-based methods (RelTime, treePL, MD-Cat and four chronos models), even with few fossils, and the gain grows with the number of fossils (question 7).
- Rate diffusion finds real trends in speciation, and on the trees of Quintero et al. (2025) its speciation trends mostly agree with theirs (question 8).

**It does not show that:**

- **The dates are true.** The true ages of real clades are unknown. More genes and better clocks reduce error, but model error remains.
- **The clock is right.** The clock and the genes behind the branch lengths can move dates more than the shortcut does (question 5), so they deserve the same care as fossil choice.
- **Very young nodes are accurate.** Nodes under about 5 Ma tend to come out about 1 Myr too old. Part of this comes from the model and priors, and full-DNA FBD shares it; the rest comes from unpartitioned branch lengths and mostly goes away with partitioning (test 5f).
- **The topology is right.** Each run dates one tree of living species. Topological uncertainty is covered by dating several trees ([Tree uncertainty](#tree-uncertainty)).
- **Rate diffusion recovers trends in extinction.** It did not in the simulations, and its extinction trends did not match those of Quintero et al. (2025) (question 8).
- **fFBD beats these methods on real data.** Question 7 uses simulated fossil records that follow fFBD's own model. Real fossil records are patchier, and node dating with well-chosen maximum ages was not tested.

### Why fFBD may give better dates than full-DNA FBD on real data: all the genes, and the clock and rate shifts chosen by fit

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

### How to rerun each test: scripts and result files

Each test can be rerun with the script named here, and its numbers checked against the result file named here. The scripts of test 7 are the exception: they belong to a separate simulation pipeline.

Scripts are in `scripts/` and result files in `validation/`.

| Test | Script | Result file |
|---|---|---|
| 1 | `density_check.py` | `density_check_A06_A12.txt`, `density_check_bears_catfish.txt` |
| 1b | `sky_density_check.py`, `sbc_sky.py` | `skyline_checks.txt` |
| 1c | `est_grid_check.py`, `est_rb_check.py` (fixed shifts only) | `skyline_estimated_checks.txt` |
| 2a | `sbc.py` | `sbc_with_data_500reps.txt`, `sbc_prior_only_500reps.txt`, `sbc_origin_mode_500reps.txt` |
| 2b | `sim_study.py sbc`, `sbc_ranks.py` | `sbc_realistic_500reps.txt`, `sbc_rank_histograms.png` |
| 2c | `analytic_check.py` | `analytic_check.txt` |
| 2d | `sbc_sky.py --shifts free:K:lo:hi`, `sim_study.py simulate --shifts` | `skyline_estimated_checks.txt`, `shift_moves_heated_checks.txt` |
| 2e | `sbc_sky.py --ffbd-extra "--heated 3 ..."` | `shift_moves_heated_checks.txt` |
| 3a | `make_fixed3.py`, `compare_fixed3.py` | `three_program_prior_A06_A12.txt`, `compare_pilots_summary.txt` |
| 3b | `compare_runs.py` | `E1_noCE_summary.txt` |
| 4a, 4c | `branch_scatter.py --ages-only` | `node_ages_full_vs_fast.tsv` |
| 4b | `sim_study.py simulate`, `sim_study_summary.py` | `sim_study_100reps.txt`, `simulation_coverage_by_age.png` |
| 5a | `ctrl_compare.py` | `phylogram_vs_dna_controlled.txt` |
| 5b | `make_mb_dna.py`, `compare_mbdna.py` | `mrbayes_dna_A06_A12.txt` |
| 5c | `clock_ss.py` (DNA, RevBayes); `ffbd --clock C --ss K` (phylogram); `clock_density_check.py` | `clock_checks.txt`, `clock_fit_results.txt` |
| 5e | `sim_genes.py`, `sim_genes_summary.py` | `sim_genes_100reps.txt` |
| 5f | `sim_codons.py`, `young_fix_summary.py`, `codon_test_summary.py` | `young_fix_50reps.txt`, `codon_test_50reps.txt` |
| 6b | `examples/example_crown_stem.txt`, `examples/bears_daughter_stem.txt`, `rule_filter_check.py` | `crown_stem_test_11seeds.txt`, `daughter_stem_test_11seeds.txt`, `regression_previous_release.txt` |
| 6d | `ffbd_convert.py --auto-start` | `auto_start_check.txt` |
| 6e | `examples/example_fossil_clade.txt`, `sbc.py --fossil-clade` | `fossil_clade_checks.txt` |
| 7a to 7f | Not in this repository (a separate simulation pipeline) | `ffbd_vs_node_dating_by_set.csv`, `ffbd_vs_node_dating_same_nodes.csv`, `ffbd_vs_node_dating_same_nodes_per_dataset.csv`, `ffbd_vs_node_dating_ffbd_runs.csv` |
| 8a | `sbc_sky.py --diffusion R,S`, `diffusion_study.py`, `fbdd_tapestree.jl` (needs Julia and Tapestree) | `rate_diffusion_checks.txt`, `rate_diffusion_model_choice.tsv`, `rate_diffusion_recovery.png` |
| 8b | `fbdd_paper_study.py` (needs the archive of Quintero et al. 2025, doi 10.5281/zenodo.15535408) | `rate_diffusion_vs_paper.tsv`, `rate_diffusion_vs_paper_wide.tsv`, `rate_diffusion_paper_read_by_eye.tsv`, `rate_diffusion_vs_paper.png`, `rate_diffusion_vs_paper_speciation.png`, `rate_diffusion_vs_paper_extinction.png` |
| Figures | `validation_figures.py` | `validation/*.png` |

### References: the papers cited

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
- Quintero I, Andréoletti J, Silvestro D, Morlon H (2025). Loss of macroevolutionary species fitness explains the rise and fall of clades. *Nature Ecology & Evolution* 9: 2346-2357.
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

## Known limits

What fFBD does not do, or does only with care:

- The topology of living species is fixed within a run; date several trees to cover topological uncertainty.
- Fossils must fall inside a clade constraint below the root in root-conditioned runs.
- With rate shifts, the number of shifts is chosen by marginal likelihood across runs, not estimated within one run (no reversible jump). On large trees, estimated shift times can have several peaks; check them with two seeds, and use heated chains if the seeds disagree. There are no mass extinctions or extra sampling at the shifts. On small trees (30 to 120 living species), two shifts are rarely detected (test 2d in [VALIDATION.md](VALIDATION.md)).
- Rate diffusion works on a fixed grid of shift times, and all lineages alive at one time share the same rates; rates that differ between lineages need Tapestree on the dated trees. In the tests it found trends in speciation but not in extinction, it underestimated extinction, and its intervals for the rate of a single time interval were too narrow (question 8).
- The result depends on the quality of the branch lengths and their standard errors.

## Citation and license

Not yet published. No license has been chosen yet, so please contact the author before reusing the code.
