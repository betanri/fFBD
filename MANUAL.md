# fFBD manual

How to prepare the inputs, run `ffbd` and choose the model.

- For what fFBD is and why to use it, see the [README](README.md). It also has the [install](README.md#install) steps and a [quick start](README.md#quick-start) on real data.
- Test numbers in this manual (for example "test 5c") refer to [VALIDATION.md](VALIDATION.md), which explains each test, and to [validation/README.md](validation/README.md), which has the numbers.

## Contents

- [What you need](#what-you-need)
    - [Branch lengths and their standard errors](#branch-lengths-and-their-standard-errors)
    - [The input file](#the-input-file)
    - [Crown and stem rules](#crown-and-stem-rules)
    - [Clades of fossils](#clades-of-fossils)
    - [Node calibrations](#node-calibrations)
- [Tree uncertainty](#tree-uncertainty)
- [Main options](#main-options)
    - [Heated chains](#heated-chains)
- [The model](#the-model)
    - [The clock model (rate changes across branches)](#the-clock-model-rate-changes-across-branches)
    - [The skyline model (rate changes through time)](#the-skyline-model-rate-changes-through-time)
- [Choosing the model](#choosing-the-model)
    - [Choosing the clock](#choosing-the-clock)
    - [Choosing the rate model](#choosing-the-rate-model)

## What you need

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

A clade constraint may hold fossils only, for example two species of one fossil genus, or a group of fossils that a study places together, as in the figure of a phylogenetic analysis. List the fossils as one constraint, inside the constraint they share with living species. Fossil clades can be nested (a fossil pair inside a larger fossil group). The fossils then always form that clade; where the clade attaches inside its parent constraint, and its ages, are estimated.

- The move `regraft_clade` moves a whole fossil clade to another branch of its parent constraint, as `regraft_global` moves one fossil. Single fossils still move inside their clade.
- Crown, stem and daughter-stem rules of fossils in a fossil clade are checked where the clade attaches. The converter cannot build a starting tree for such fossils; give `initial.nwk` for them.
- Constraints must nest: two constraints either share no tip or one contains the other.
- `examples/example_fossil_clade.txt` holds two fossils that form a clade inside a clade with two living species.
- Validation: test 6e in [validation/README.md](validation/README.md).

### Node calibrations

A node of the living tree, the root included, can be held between a minimum and a maximum age. Add a section `calibrations K` followed by K lines `node min max` (extant node index, ages in Ma). The bounds are hard: the node never leaves them, and inside them its age follows the FBD density and the data, with a uniform calibration density. The converter reads them from `calibrations.Rev` in the input folder, one line per node in the RevBayes form `cal_X ~ dnUniform(age_X - MAX, age_X - MIN)` (X = extant node name).

Fossils already date the tree, so most analyses need no calibrations. One case where they help is the root: if the root has few fossils close to it, its age can swing widely between chains or runs. A hard maximum on the root (with the root prior kept) stops that.

## Tree uncertainty

fFBD does not estimate the topology of living species: it dates a given tree. To carry topological uncertainty into the dates, date several trees and report the spread of ages across them. Good choices are trees estimated from different subsets of the genomic data (for example, different sets of loci), each by both concatenation and coalescent (species-tree) methods (as in Rincon-Sandoval et al. 2020, 2024; Santaquiteria et al. 2021, 2025). In one way this is a stronger test than dating trees from one Bayesian posterior: posterior trees all come from the same alignment and model, while trees from different subsets rest on different data. Coalescent trees give branch lengths in coalescent units, so first estimate substitution branch lengths on each topology from the alignment, for example ML branch lengths on the fixed tree; fFBD needs substitutions per site. Each tree takes hours with fFBD, so dating tens of trees is practical.

## Main options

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
| `--rate-shifts SPEC` | Rate shifts: fixed times, `free:K`, windows `lo:hi`, or `mass-extinctions` (The skyline model, below) |
| `--heated K` | Run K heated copies of the chain and log the cold one, for posteriors with several peaks (Heated chains, below) |
| `--check` | Check internal consistency while running (slow) |
| `--rb-sa-move` | **Testing only; never use for dating.** Imitates the RevBayes sampled-ancestor move `mvCollapseExpandFossilBranch` (validation test 3b). That move is not reversible when fossils have age ranges: it can accept a collapse whose reverse expansion is impossible, so it samples the wrong posterior. The default move is exact |

### Heated chains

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
- Validation: test 2e in [validation/README.md](validation/README.md).

## The model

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
- Each free rate ~ Exponential(rate 10), as in the constant model, with no smoothing between intervals: an interval with few nodes or fossils stays close to the prior.
- rho applies at the present only; there are no mass extinctions or extra sampling at the shifts.
- The log gets one column per interval: `speciation_rate[1]`, `extinction_rate[1]`, `psi[1]`, ... (youngest first).
- Without shifts the output is byte-identical to the constant-rate model. With 2 shifts a run takes about 60% longer per proposal.
- Validation: test 1b in [validation/README.md](validation/README.md) (density equals RevBayes on 1,012 states, cache check, prior recovery, simulation-based calibration).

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
- Validation: tests 1c and 2d in [validation/README.md](validation/README.md) (exact numerical integration, simulation-based calibration, recovery of the number of shifts).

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

To choose one, estimate the marginal likelihood of each by stepping-stone sampling (`--ss K`, with K+1 powers between posterior and prior), then keep the highest. Step 1 of the [quick start](README.md#quick-start) shows the commands; on the example this takes a few seconds per clock.

- **Reading the result.** A difference of more than about 5 log units is strong evidence for the better clock. Smaller differences mean the data hardly prefer one clock; report the dates under the top two clocks.
- **Settings for real trees.** Use many more proposals per power: test 5c uses 64 powers, each with 250 million proposals after 50 million of burn-in. Repeat with a second seed to check that the estimate is stable.

### Choosing the rate model

Rate models (no shifts, K estimated shifts, fixed or preset shifts) are compared by the marginal likelihood of the whole model, including the FBD density of the tree and fossils. Use `--ss K --ss-power fbd`: the stepping-stone powers go on the FBD density, while the phylogram stays at full weight. Everything else has the same prior in every rate model, so differences of `stepping_stone` in `PREFIX.ml.tsv` are log Bayes factors between rate models. (The default `--ss-power data` puts the powers on the phylogram; that compares clocks, not rate models.) A difference above 3 log units is strong support, above 5 very strong (Kass and Raftery 1995). Run two replicates of each model; they should agree within about 1 log unit, or the run needs more powers or more proposals per power.

```
for m in none free:1 free:2 free:3 mass-extinctions; do
  ./ffbd run input.txt --prefix ss_${m/:/} --clock gam --burnin 1000000 --rate-shifts $m --ss 100 --ss-power fbd --ss-gens 2000000 --ss-burn 200000 --ss-every 1000
done
```

On large trees the FBD density changes steeply near full power, so they need many more powers and longer runs per power than small ones (several hundred powers on thousands of tips). Check that the replicates agree before comparing models.
