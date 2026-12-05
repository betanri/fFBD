# Validation of fFBD: details

This file holds the settings and numbers behind the [README Validation section](README.md#validation-how-ffbd-was-tested), which gives the plain-language questions, the approach and the references. Tests are numbered the same way in both. "RevBayes" means RevBayes 1.3.2 and "MrBayes" means MrBayes 3.2.7. Result files and figures are in `validation/` and the scripts are in `scripts/`.

**Data labels.** fFBD's data are a phylogram estimated from the DNA: branch lengths of the fixed living-species tree, in substitutions per site, with standard errors from bootstrapping the alignment. The dating works from these numbers, not from the alignment's sites.

- **No data**: fossils and priors only.
- **Phylogram**: branch lengths and standard errors, estimated from DNA or simulated.
- **DNA**: the full alignment, analyzed by RevBayes or MrBayes as the reference, while fFBD gets a phylogram estimated from the same DNA.

**Data sets.**

- **Gobiaria**: 24 living species and 10 fossils (code A06 in file names).
- **Protacanthopterygii**: 22 living species and 14 fossils (code A12 in file names).
- Each of these two clades has a 23-gene alignment of 16,107 sites.
- **Bears**: the RevBayes tutorial data.
- **Catfishes**: 713 living species and 94 fossils.
- **Simulated** data sets, described under each test.

## Contents

- [Summary](#summary)
- [1. Right probabilities](#1-right-probabilities)
    - [Test 1. Probabilities on fixed trees (passed)](#test-1-probabilities-on-fixed-trees-passed)
    - [Test 1b. Rate shifts, skyline FBD (passed)](#test-1b-rate-shifts-skyline-fbd-passed)
    - [Test 1c. Estimated shift times and the FBD-power stepping-stone (passed)](#test-1c-estimated-shift-times-and-the-fbd-power-stepping-stone-passed)
- [2. Finds the known truth](#2-finds-the-known-truth)
    - [2a. Simulation-based calibration, small trees (passed)](#2a-simulation-based-calibration-small-trees-passed)
    - [2b. Simulation-based calibration at realistic size (passed)](#2b-simulation-based-calibration-at-realistic-size-passed)
    - [2c. Exact 3-species prior (passed)](#2c-exact-3-species-prior-passed)
    - [2d. Estimated shift times (passed)](#2d-estimated-shift-times-passed)
    - [2e. Heated chains (passed on a larger repeat)](#2e-heated-chains-passed-on-a-larger-repeat)
- [3. Independent program agrees](#3-independent-program-agrees)
    - [3a. fFBD, MrBayes and RevBayes on the same prior (fFBD = MrBayes)](#3a-ffbd-mrbayes-and-revbayes-on-the-same-prior-ffbd--mrbayes)
    - [3b. fFBD and RevBayes with the collapse-expand move off (passed)](#3b-ffbd-and-revbayes-with-the-collapse-expand-move-off-passed)
- [4. Shortcut = DNA](#4-shortcut--dna)
    - [4a. fFBD against RevBayes full-DNA FBD (agree)](#4a-ffbd-against-revbayes-full-dna-fbd-agree)
    - [4b. Simulation study at realistic size](#4b-simulation-study-at-realistic-size)
    - [4c. Catfishes (close, not identical)](#4c-catfishes-close-not-identical)
- [5. What matters more than the shortcut](#5-what-matters-more-than-the-shortcut)
    - [5a. Which phylogram (23-gene phylogram = 23-gene DNA)](#5a-which-phylogram-23-gene-phylogram--23-gene-dna)
    - [5b. fFBD against MrBayes full-DNA FBD (Gobiaria agrees; Protacanthopterygii is clock-sensitive)](#5b-ffbd-against-mrbayes-full-dna-fbd-gobiaria-agrees-protacanthopterygii-is-clock-sensitive)
    - [5c. Clock models by marginal likelihood (gamma or lognormal; exponential worse)](#5c-clock-models-by-marginal-likelihood-gamma-or-lognormal-exponential-worse)
    - [5d. Sampling fraction (rho)](#5d-sampling-fraction-rho)
    - [5e. Few against many genes, with known true ages](#5e-few-against-many-genes-with-known-true-ages)
    - [5f. Partitioned branch lengths, with known true ages](#5f-partitioned-branch-lengths-with-known-true-ages)
- [6. Large trees](#6-large-trees)
    - [6a. Convergence (passed)](#6a-convergence-passed)
    - [6b. Crown, stem and daughter-stem rules (passed)](#6b-crown-stem-and-daughter-stem-rules-passed)
    - [6c. Speed](#6c-speed)
    - [6d. Automatic starting tree (passed)](#6d-automatic-starting-tree-passed)
    - [6e. Clades of fossils only (passed)](#6e-clades-of-fossils-only-passed)
- [7. fFBD against node dating](#7-ffbd-against-node-dating)
    - [7a. Ten node calibrations per tree](#7a-ten-node-calibrations-per-tree)
    - [7b. Simulated fossil records](#7b-simulated-fossil-records)
    - [7c. The same nodes: error against fossils per node](#7c-the-same-nodes-error-against-fossils-per-node)
    - [7d. Clock models: no method was told the true rate model](#7d-clock-models-no-method-was-told-the-true-rate-model)
    - [7e. fFBD run checks](#7e-ffbd-run-checks)
    - [7f. Node-dating failures and how they were repaired](#7f-node-dating-failures-and-how-they-were-repaired)
    - [Limits of test 7](#limits-of-test-7)
- [8. Rate diffusion through time](#8-rate-diffusion-through-time)
    - [8a. Simulated data: calibration and recovery of trends (passed; extinction trends not recovered)](#8a-simulated-data-calibration-and-recovery-of-trends-passed-extinction-trends-not-recovered)
    - [8b. The trees of Quintero et al. (2025) (speciation trends mostly agree; extinction trends do not)](#8b-the-trees-of-quintero-et-al-2025-speciation-trends-mostly-agree-extinction-trends-do-not)

## Summary

| Question | # | Test | Data | Result |
|---|---|---|---|---|
| 1. Right probabilities | 1 | Every probability term against RevBayes, on fixed trees | No data and phylogram | Passed: difference at most 4e-9 |
| | 1b | Rate shifts (skyline FBD): density against RevBayes; simulation-based calibration | No data and phylogram | Passed: difference at most 2e-9 |
| | 1c | Estimated shift times: exact numerical integration; fixed shifts against RevBayes | No data | Passed: marginal likelihood within 0.01 of exact |
| 2. Finds the known truth | 2a | Simulation-based calibration, small trees | No data and simulated phylogram | Passed |
| | 2b | Simulation-based calibration, 2 to 8,056 living species | Simulated phylogram | Passed |
| | 2c | Exact 3-species prior | No data | Passed |
| | 2d | Estimated shift times: simulation-based calibration; number of shifts by marginal likelihood | No data and simulated phylogram | Passed; 0 or 1 shift recovered on 29 and 27 of 30 trees |
| | 2e | Heated chains (Metropolis-coupled MCMC): simulation-based calibration; heated against plain chains | Simulated phylogram | Passed on a larger repeat; no difference from plain chains |
| 3. Independent program agrees | 3a | fFBD, MrBayes and RevBayes on the same fixed-rate prior | No data | fFBD = MrBayes; RevBayes differs |
| | 3b | fFBD and RevBayes with one RevBayes move off | No data | Agree |
| 4. Shortcut = DNA | 4a | fFBD against RevBayes full-DNA FBD | DNA vs phylogram | Agree, within DNA chain noise |
| | 4b | Simulation study, 100 trees of 30 to 120 tips | Phylogram from simulated DNA | Near 95% coverage |
| | 4c | Catfishes against an earlier full-DNA analysis | DNA vs phylogram | Close, not like for like |
| 5. What matters more | 5a | Which phylogram: 23 genes, all genes, larger tree | DNA vs phylograms | 23-gene phylogram = 23-gene DNA; more genes give younger ages |
| | 5b | fFBD against MrBayes full-DNA FBD (IGR clock) | DNA vs phylogram | Gobiaria agrees; Protacanthopterygii is clock-sensitive |
| | 5c | Clock models by marginal likelihood, on DNA (RevBayes) and on the phylogram (`ffbd --ss`) | DNA; phylogram | Gamma and lognormal best or near best; exponential 9 to 147 log units worse |
| | 5d | Sampling fraction (rho) | Phylogram | Up to 8% younger at rho 50% |
| | 5e | Few against many genes, known true ages | Phylograms from simulated DNA | 1,000 genes more accurate than 23 (63% of nodes closer) |
| | 5f | Partitioned branch lengths, known true ages | Phylograms from simulated DNA | One model makes young nodes too old; gene x codon (or ModelFinder) partitions remove most of it |
| 6. Large trees | 6a | Convergence at 1,185 and 2,424 tips | Phylogram | Passed |
| | 6b | Crown, stem and daughter-stem rules | Phylogram | Passed |
| | 6c | Speed | Phylogram | No slowdown with size |
| | 6d | Automatic starting tree | Phylogram | Passed: valid on 1,184 species; same answer as a supplied start |
| | 6e | Clades of fossils only (`regraft_clade`) | No data and simulated phylogram | Passed: simulation-based calibration in 3 settings; the clade moves between branches; same answer from different starts |
| 7. Better than node dating | 7a | fFBD and 7 node-dating methods, 10 calibrations per tree | Simulated phylogram | fFBD lowest mean error (0.031 and 0.042, against 0.040 and 0.060) |
| | 7b | The same, with simulated fossil records: sparse or dense fossils, 100, 50 or 25% of the species | Simulated phylogram | fFBD lowest in every set; best in 24 to 39 of 40 data sets |
| | 7c | The six sets of 7b scored on the same nodes | Simulated phylogram | More fossils cut fFBD's error by a third to a half and do not help node dating; fFBD's lead is 1.5 to 3.5 times |
| | 7d | Clock chosen by fFBD against the simulated rate model | Simulated phylogram | Autocorrelated clock chosen in 111 of 120 autocorrelated data sets |
| | 7e | fFBD interval coverage and run time | Simulated phylogram | 95% intervals hold the true age at 87 to 91% of nodes |
| | 7f | Node-dating failures and repairs | Simulated phylogram | treePL repaired in 130 of 480 data sets, chronos in 17, MD-Cat in 18 |
| 8. Rate diffusion | 8a | Simulation-based calibration; recovery of trends on 60 simulated trees; Tapestree on the same data | No data and simulated phylogram | Passed; a fall in speciation detected on 9 and 13 of 15 trees (1 and 7 with independent intervals); extinction trends not recovered |
| | 8b | fFBD's rate diffusion on the dated trees of Quintero et al. (2025), trees held fixed, against the paper's average rates through time (read by eye) | No DNA: the paper's dated trees, 21 groups | Speciation: same direction in 13 of 21 groups, opposite in 0, rank correlation 0.63. Extinction: 12 of 21, opposite in 2, rank correlation 0.10 |

## 1. Right probabilities

### Test 1. Probabilities on fixed trees (passed)

*Data: no data and phylogram.* For fixed trees and parameter values, every term was compared with RevBayes: FBD density, root prior, rate priors, data terms and fossil windows (`scripts/density_check.py`).

| Data set | States compared | Largest difference in the total |
|---|---|---|
| Gobiaria | 24 | 3.7e-10 |
| Protacanthopterygii | 24 | 2.8e-9 |
| Bears | 17 of 18 | 2.0e-9 |
| Catfish | 24 | 3.7e-9 |

RevBayes refused to build one bear state, because its origin was below a fossil's window maximum. That is a check at model construction, not a difference in density.

**Soft-bound root prior (changed after the audit).** An independent audit of the code against the published equations (November 2026) found that the soft-bound root prior, copied from RevBayes 1.3.2 `SoftBoundUniformNormalDistribution`, weights the two tails by 1 - p/2 instead of 1 - p. That density does not integrate to 1: for p = 0.95 it puts 36% of the prior outside the bounds after normalizing, instead of 5%. fFBD now uses 1 - p, so its root prior differs from RevBayes by the constant ln((1 - p)/(1 - p/2)) whenever the root lies outside the bounds; it is identical inside the bounds and for normal and uniform priors. Checks:
- The new density integrates to 1.00003 on a 0.001 Myr grid, with 0.0500 of its mass outside the bounds (p = 0.95, sd 2.5, bounds 420.7-444.9).
- On a run with soft bounds 30-40 Ma, sd 2 and p 0.9 (example tree, no data, FBD density off), the odds of a root above 40 Ma against inside fall by 5.54 compared with the old code; 1 - p/2 over 1 - p predicts 5.50.
- `make test` passes.

### Test 1b. Rate shifts, skyline FBD (passed)

*Data: no data and phylogram.* With `rate_shifts`, lambda, mu and psi are piecewise-constant between fixed times (README, The skyline model). Results: `validation/skyline_checks.txt`; scripts `sky_density_check.py`, `sbc_sky.py`.

| Check | Result |
|---|---|
| No shifts: same output as the constant-rate model | 18 of 18 `.log`/`.trees` files byte-identical (examples and bears, six option sets, 3 million proposals); `make test` passes |
| FBD density against RevBayes 1.3.2 `dnBDSTP(timeline=...)` | 1,012 states, 1 to 3 shifts, both conditionings, 4 to 2,772 tips: largest difference 7.8e-12 up to 152 tips, 2e-9 on the 1,184-species tree |
| Equal rates in every interval | equals the constant-rate density |
| Cache check (`--check-every-step`) | no error in 135 runs on the examples and 11 on the 1,184-species tree, all five clocks |
| Prior recovery | with the FBD density switched off, every interval's rates recover Exp(10) (KS tests, smallest p 0.021 of 26) |
| Simulation-based calibration, 2 shifts | ranks uniform in 4 settings, 1,600 replicates (smallest p 0.0045, Bonferroni threshold 0.0029) |
| Speed, 1,184 species | 0.18 s per million proposals without shifts; 0.30 with 2 shifts, 0.33 with 3 |

Differences from RevBayes that remain, and why:
- RevBayes adds a constant from an approximation of ln N! (-4.7e-8 at 7 tips); it was removed before comparing.
- In 28 states of the 1,184-species tree where a node or fossil age equals a shift time exactly, RevBayes differs by up to 5.2e-5; an independent 50-digit evaluation agrees with fFBD there.
- One degenerate state (a fossil branch of zero length that is not a sampled ancestor) differs by 0.58; the constant-rate code can reach it only by rounding.

### Test 1c. Estimated shift times and the FBD-power stepping-stone (passed)

*Data: no data.* With `--rate-shifts free:K` or `lo:hi` windows the shift times are parameters (README, The skyline model); `--ss-power fbd` puts the stepping-stone powers on the FBD density to compare rate models. Results: `validation/skyline_estimated_checks.txt`; scripts `est_grid_check.py`, `est_rb_check.py`.

| Check | Result |
|---|---|
| No new option: same output as the previous release | 24 run settings (3 examples; default, burn-in, no data, gam, acln, control, fixed shifts) byte-identical, plus checkpoint and stepping-stone files; 120 `ffbd_sim` runs identical |
| Cache check (`--check-every-step`) | no error in 60 runs: 3 examples, 5 clocks, `free:1`, `free:2`, windows, windows with a fixed time |
| Restart from a checkpoint | byte-identical to an uninterrupted run |
| Prior recovery | with the FBD density switched off, shift times follow their prior (order statistics of uniforms; KS p 0.07 to 0.74) and rates Exp(10) |
| Exact integration, one time | bears tree and rates fixed, one time in a 3-10 Ma window: posterior against a 1,400-cell grid, KS p 0.74; marginal likelihood -186.577 and -186.572 against exact -186.576 |
| Exact integration, two free times | `free:2` on [0, 33.9]: marginal likelihood -188.950 and -188.942 against -188.944 on a 0.01 Myr grid (5.7 million cells); posterior against the grid, KS p 0.37 (first time) and 0.06 (second) |
| New moves `shift_data`, `shift_relocate` | cache check in 105 runs; prior recovered by each move alone (KS p 0.17 to 0.95); one time: KS p 0.43, marginal likelihood within 0.004 of exact; two times: within 0.01, posterior against the grid KS p 0.32 and 0.25 (20,000 samples); runs without estimated shifts byte-identical to the previous release |
| Fixed shifts against RevBayes | bears tree fixed, rates free: posterior means of all 9 rates agree (within 1.9 Monte Carlo standard errors); marginal likelihood -201.050 / -201.035 against RevBayes -201.048 / -201.092 |

Notes:
- The FBD density jumps where a shift time crosses a node or fossil age, because the event then falls in the other interval, so the grid has to be fine: on a 0.1 Myr grid the two-time posterior seemed off (KS p < 0.001); on the 0.01 Myr grid it agrees. The grid is computed with the test option `--eval-shifts FILE`, which prints the FBD density of the start tree and rates for each line of shift times.
- The grid KS test interpolates the grid CDF inside each 0.01 Myr cell. An earlier version of the script gave each sample the CDF at the top of its cell, which made the first time look slightly off (KS p 0.015 to 0.033) for the old and new moves alike.
- RevBayes 1.3.2 cannot check estimated shift times. With a stochastic timeline (`t ~ dnUniform(...)`, `timeline := v(t, ...)`), dnBDSTP gives the right value after `setValue`, but during MCMC it is not recomputed when the time moves: the likelihood stays at its start value in every sample, so the time samples its prior (KS p 8e-112 against the exact posterior). Exact integration replaces RevBayes for these checks.

## 2. Finds the known truth

### 2a. Simulation-based calibration, small trees (passed)

*Data: no data, and simulated phylograms.* Data sets were simulated exactly from the model with known true values, using `ffbd_sim` (separate code from the sampler; `scripts/sbc.py`). If the sampler is correct, the rank of each true value among the posterior samples is uniform. There were 500 replicates per setting. 13 parameters were tested by chi-square and Kolmogorov-Smirnov tests, with a Bonferroni threshold of 0.0038.

| Setting | Smallest p-value | Result |
|---|---|---|
| Root-conditioned, with data | 0.014 | Passed |
| Root-conditioned, no data | 0.079 | Passed |
| Origin-conditioned, with data | 0.014 | Passed |

Testing found and fixed two bugs: a cached sum of rates that could become corrupted, and a checkpoint restart that was not exactly reproducible. All tests were rerun after the fixes, and a restarted run now gives byte-identical output.

### 2b. Simulation-based calibration at realistic size (passed)

*Data: simulated phylograms.* Run with `scripts/sim_study.py sbc`.

- **Priors and truth.** Each of 500 replicates draws speciation, extinction, fossil sampling and the mean clock rate from the fFBD priors (exponential, rate 10), and the root from the analysis prior Normal(30, 2).
- **Simulation.** It then simulates an FBD tree with no size filter. Only information that is exact for this test is used: fossil windows on a fixed 4-Myr grid, one constraint per side of the root, and a constant observation standard deviation (0.01).
- **Tree sizes.** 2 to 8,056 living tips (median 20) and 0 to 15,838 fossils (median 25).
- **Scoring.** Each replicate ran 100 million proposals, thinned to 99 draws. The rank of the true value among them was scored with `scripts/sbc_ranks.py` (`validation/sbc_realistic_500reps.txt`).
- **Threshold.** Bonferroni for 9 tests: p < 0.0056.

| Quantity | n | Uniformity p (20 bins) | Mean rank (0.5 expected) | Median ESS |
|---|---|---|---|---|
| Speciation | 500 | 0.66 | 0.490 | 361 |
| Extinction | 500 | 0.50 | 0.503 | 361 |
| Fossil sampling | 500 | 0.65 | 0.488 | 361 |
| Mean clock rate | 500 | 0.087 | 0.485 | 320 |
| Root age | 500 | 0.79 | 0.493 | 361 |
| Number of sampled ancestors | 500 | 0.91 | 0.504 | 361 |
| Crown age, root side 1 | 407 | 0.24 | 0.522 | 172 |
| Crown age, root side 2 | 407 | 0.17 | 0.513 | 180 |
| One random fossil's age | 482 | 0.87 | 0.494 | 361 |

![Simulation-based calibration](validation/sbc_rank_histograms.png)

Each panel is a histogram of the rank of the true value (0 to 99) over the 500 replicates. A correct sampler gives flat bars. The dashed line is the expected height, and the dotted lines are the 99% range for chance. Low ends would mean intervals too narrow, a central hump intervals too wide, and a slope bias. All nine panels are flat.

### 2c. Exact 3-species prior (passed)

*Data: no data.* An exact analytic check of a 3-species, 1-fossil prior agreed (`scripts/analytic_check.py`; `validation/analytic_check.txt`):

| Quantity | MCMC | Exact |
|---|---|---|
| Sampled-ancestor probability | 0.6871 | 0.6889 |
| Mean fossil age | 4.913 | 4.914 |

### 2d. Estimated shift times (passed)

*Data: no data and simulated phylograms.*

**Simulation-based calibration.** `ffbd_sim` draws the shift times from their prior inside its rejection loop, jointly with the rates (`sbc_sky.py --shifts free:K:lo:hi` or windows). 1,000 replicates per setting, 17 to 21 quantities including the shift times, chi-square and KS tests; Bonferroni threshold 0.05 divided by the number of quantities (0.0024 to 0.0029).

| Setting | Smallest p-value | Shift times | Result |
|---|---|---|---|
| `free:1` on [2, 16] | 0.011 | uniform | Passed |
| `free:2` on [2, 16] | 0.0022 (a node age; KS 0.029); repeated with new seeds: 0.041 | p 0.07 to 0.94 | Passed on repeat |
| Windows 3-8 and 10-15 Ma | 0.0088 | uniform | Passed |
| `free:2`, origin conditioning | 0.012 | uniform | Passed |
| `free:2`, only lambda and mu vary | 0.064 | uniform | Passed |
| `free:2`, no data | 0.013 | uniform | Passed |

**Recovery of the number of shifts.** `sim_study.py simulate --shifts` simulated 90 trees forward (31 to 119 living species, 11 to 60 fossils, phylogram from the model), 30 per scenario. Each tree was fitted with no shift, `free:1` and `free:2`, two stepping-stone replicates each (`--ss 100 --ss-power fbd --ss-gens 2000000`).

| True model | Picked | Notes |
|---|---|---|
| No shift (lambda 0.10, mu 0.06, psi 0.01) | none 29, one 1 | the one miss by 0.3 log units |
| One shift at 50 Ma (fossil sampling 0.03 before, 0.006 after) | one 27, two 2, none 1 | median log Bayes factor one vs none +6.1; true time inside the 95% interval on 26 of 30 |
| Two shifts at 30 and 70 Ma | one 18, none 11, two 1 | two shifts are rarely detected on trees this small |

Replicate stepping-stone estimates differed by a median of 0.45 log units (largest 3.3).

**With the new shift-time moves** (`shift_data`, `shift_relocate`; README, The skyline model) all six SBC settings were rerun with 1,000 new replicates each: smallest p-values 0.010 to 0.069 (chi-square or KS), shift times p 0.015 to 0.98; all passed. The recovery study was rerun on 90 new trees: no shift picked on 30 of 30, one shift on 27 of 30 (two on 3) with the true time inside the 95% interval on 26 of 30, and for two true shifts one 15, none 11, two 4. Details: `validation/shift_moves_heated_checks.txt`. The four misses of the shift time all fell on the older side (lower bounds 51 to 55 Ma); this study simulates with fixed parameters and a tree-size filter, so unlike SBC it does not have to give exactly 95%.

### 2e. Heated chains (passed on a larger repeat)

*Data: simulated phylograms.* `--heated K` runs K copies with the FBD density (or FBD and phylogram) raised to powers between 1 and `--hottest`, and logs the cold copy (README, Heated chains). Results: `validation/shift_moves_heated_checks.txt`.

**Code checks.** Cache check of every copy after every proposal: 72 runs (4 examples, 3 clocks, no shift / `free:2` / fixed shifts, heat on FBD or on FBD and data), no error. Output with 1 and 4 threads byte-identical; checkpoint and resume byte-identical. Exact integration, one shift time: KS p 0.17, marginal likelihood -186.579 to -186.572 against exact -186.576.

**Simulation-based calibration.** 3 copies, `--swap-every 100`, 1,000 replicates per run. Every run is listed:

| Run | Burn-in | Replicates | Smallest p (chi-square, KS) | Result |
|---|---|---|---|---|
| `free:2`, heat on FBD | 100k | 1,000 | 0.011, 0.13 | Passed |
| `free:2`, heat on FBD and data | 100k | 1,000 | 0.022, 0.059 | Passed |
| Windows 3-8 and 10-15 Ma, heat on FBD | 100k | 1,000 | 0.0019 (first shift time), 0.005 | Failed |
| Fixed shifts 6 and 12, heat on FBD and data, hottest 0.2 | 100k | 1,000 | 0.034, 0.027 | Passed |
| Windows, heat on FBD, new seeds | 100k | 755 (stopped) | 0.062, 0.0011 (a node age) | Failed |
| `free:2`, heat on FBD, new seeds | 2M | 1,000 | 0.0004 (sampled ancestors), 0.018 | Failed |
| Windows, heat on FBD, new seeds | 2M | 468 (stopped) | 0.0022 (sampled ancestors), 0.014 | Failed |
| Windows, heat on FBD, hottest 0.9 | 2M | 1,000 | 0.15, 0.024 | Passed |
| Windows, heat on FBD, new seeds | 10M | 1,000 | 0.022, 0.11 | Passed |
| **Repeat**, `free:2`, heat on FBD, new seeds | 100k | 2,000 | 0.0067, 0.010 | Passed |
| **Repeat**, windows, heat on FBD, new seeds | 100k | 2,000 | 0.019, 0.010 | Passed |

Four of the first nine runs had one quantity below the Bonferroni threshold (0.0024), more than the about 1 in 10 expected by chance, all with the heat on the FBD density only. The failing quantity changed from run to run, and a longer burn-in did not remove it. The code was checked again (every acceptance ratio uses the same power as the swap step), and two tests with more power were run. A repeat with new seeds and 2,000 replicates in each of the two settings with failures, decided before seeing any result, passed. The direct comparison below found no difference. The earlier failures are most likely chance, made more frequent by rerunning the settings that had failed. Heated chains have still been checked less than the plain sampler.

**Heated against plain chains.** One data set (`examples/example_input.txt`, gamma clock), 20 plain and 20 heated runs (3 copies, heat on FBD, powers 1, 0.55, 0.3), 40 million proposals each, different seeds. Welch t-test of the run means for 24 quantities: smallest p 0.23 with two shift windows, 0.12 with `free:2`. No quantity differs. Earlier, on the bears data, 4 seeds of 30 million: largest difference 1.9 standard errors over 32 quantities.

## 3. Independent program agrees

### 3a. fFBD, MrBayes and RevBayes on the same prior (fFBD = MrBayes)

*Data: no data.* `scripts/make_fixed3.py` writes the same model for all three programs:

- the Gobiaria or Protacanthopterygii living-species tree, fixed (in MrBayes, one partial constraint per living-species node, with fossils free);
- the same clade constraints;
- uniform fossil age windows (MrBayes `calibrate`);
- speciation 0.10, extinction 0.04, fossil sampling 0.03 and the root age, all **fixed**.

With every rate fixed, the three programs must give the same node ages and the same number of sampled ancestors. There were two chains per program and data set, compared with `scripts/compare_fixed3.py` (`validation/three_program_prior_A06_A12.txt`).

| Data set | Mean sampled ancestors, fFBD / MrBayes / RevBayes | Node ages, fFBD vs MrBayes (median, largest) | RevBayes vs MrBayes (median, largest) | MrBayes chain 1 vs chain 2 (median, largest) |
|---|---|---|---|---|
| Gobiaria | 7.01 / 7.02 / 7.95 | 0.36%, 2.7% | 3.2%, 34% | 0.89%, 7.4% |
| Protacanthopterygii | 9.55 / 9.58 / 10.13 | 0.59%, 4.2% | 6.5%, 28.5% | 0.86%, 6.4% |

fFBD and MrBayes agree within chain noise. RevBayes gives about one extra sampled ancestor and older young nodes. The difference is largest on two-tip nodes: for example, 10.6 Ma in MrBayes and 14.2 Ma in RevBayes.

The same pattern appears when RevBayes and fFBD are compared directly, with estimated rates (`validation/compare_pilots_summary.txt`):

| Data set | Data | Median difference in node ages | Largest difference |
|---|---|---|---|
| Gobiaria | No data | 1.64% | 12.8% |
| Protacanthopterygii | No data | 4.97% | 8.1% |
| Gobiaria | Phylogram | 1.13% | 21.5% |
| Protacanthopterygii | Phylogram | 2.59% | 13.0% |
| Bears | Phylogram | 8.96% | 12.6% |

RevBayes node-age ESS was low on these runs (32 to 35 per chain on the phylogram runs), so part of each difference is RevBayes sampling noise.

**Explanation.** The cause is the RevBayes move `mvCollapseExpandFossilBranch` (`CollapseExpandFossilBranchProposal.cpp`, v1.3.2):

- When the move adds a sampled ancestor's branch, it draws the new age from above the maximum of the fossil's age window.
- The reverse move can start from attachments inside the window, and the forward move cannot reach those.
- So the move is not reversible for fossils with age ranges.

Four results support this:

1. The probabilities are identical (test 1).
2. The two programs agree once the move is removed (test 3b).
3. fFBD recovers the truth in simulation (tests 2a to 2c).
4. MrBayes, written independently, agrees with fFBD (this test).

This has not yet been confirmed with the RevBayes developers. `ffbd --rb-sa-move` imitates that proposal, for testing only.

**BEAST2.** The sampled-ancestor package of BEAST2 (Gavryushkina et al. 2014) was not used. Its clade constraints count fossils as clade members, so it cannot hold the living-species tree fixed while fossils move within their clades.

![fFBD, MrBayes and RevBayes on the same prior](validation/three_programs_no_data.png)

### 3b. fFBD and RevBayes with the collapse-expand move off (passed)

*Data: no data.* `scripts/compare_runs.py`; `validation/E1_noCE_summary.txt`.

| Data set | Node-age medians, median difference | Largest difference | Two RevBayes chains differ by (median) |
|---|---|---|---|
| Gobiaria | 0.28% | 1.44% | 0.59% |
| Protacanthopterygii | 0.41% | 1.44% | 0.70% |

## 4. Shortcut = DNA

### 4a. fFBD against RevBayes full-DNA FBD (agree)

*Data: DNA (RevBayes) against a phylogram from the same DNA (fFBD).*

- **Model.** RevBayes full-DNA FBD and fFBD were run on Gobiaria and Protacanthopterygii with GTR+G, an exponential clock, the fixed living-species tree, and the 23 genes (16,107 sites).
- **Shared settings.** Both used the same fossils, constraints, priors and uniform root prior.
- **One difference.** The RevBayes collapse-expand move was removed (test 3), so the only remaining difference is the branch-length shortcut.
- **Summary.** Each side was summarized as an extant time tree (median node ages), and nodes were matched by clade (`scripts/branch_scatter.py --ages-only`; `validation/node_ages_full_vs_fast.tsv`).

| Data set | Nodes | r | Median difference | Mean difference (Fast minus full) | Root age, full vs Fast | DNA chains 1-3 vs 4-6 (median) |
|---|---|---|---|---|---|---|
| Gobiaria | 23 | 0.9995 | 1.3% | +0.5 Myr | 75.2 vs 75.2 Ma | 1.5% |
| Protacanthopterygii | 21 | 0.9997 | 1.8% | +0.7 Myr | 139.0 vs 139.0 Ma | 3.2% |

| Side | Chains | Length per chain | Run time per chain |
|---|---|---|---|
| Full DNA, RevBayes | 6 | 250,000 generations | ~22 to 25 h |
| Phylogram, fFBD | 2 | 400 million proposals | ~2.5 min |

Full-DNA node-age ESS per chain is low (median 19 for Gobiaria and 35 for Protacanthopterygii on the first chains), which is why six chains were pooled.

![Node ages, full-DNA FBD against fFBD](validation/node_ages_full_vs_fast.png)

### 4b. Simulation study at realistic size

*Data: simulated phylograms, exact and estimated from simulated DNA.* After Heath et al. (2014), `scripts/sim_study.py simulate`:

- **Trees.** FBD trees grow forward from a known root (100 Ma; speciation 0.10, extinction 0.06, fossil sampling 0.01, extant sampling 0.5). Trees are kept at 30 to 120 living tips with at least 5 fossils.
- **Fossils.** Each fossil gets an age window of 2 to 8 Myr containing its true age, and a clade constraint that is true on the true tree.
- **Rates.** Branch rates are drawn from an exponential with mean 0.004.

Every tree has two versions:

- **exact**: branch lengths drawn from the fFBD likelihood itself. This tests the sampler.
- **dna**: 2,000 sites simulated with AliSim (GTR+G4), then ML branch lengths and 100 bootstrap standard errors on the true topology, exactly as for the real clades (`scripts/fish_fast.py`). This tests the shortcut.

The root prior is soft-bounded on 90 to 110 Ma, with 200 million proposals per run and 100 trees. Scoring: `scripts/sim_study_summary.py` (`validation/sim_study_100reps.txt`). Coverage of the 95% interval:

| Version | Node ages (6,911) | Fossil ages (3,631) | Root | Speciation | Extinction | Fossil sampling | Sampled ancestors | Mean clock rate |
|---|---|---|---|---|---|---|---|---|
| exact | 0.931 | 0.956 | 0.99 | 0.58 | 0.60 | 0.89 | 0.83 | 0.87 |
| dna | 0.914 | 0.954 | 0.99 | 0.56 | 0.54 | 0.92 | 0.82 | 0.38 |

- **Coverage.** Node and fossil ages are close to 95% coverage, and the DNA shortcut costs only 1 to 2 points.
- **Young nodes.** Nodes younger than 5 Ma come out too old in both versions (median error +56% in exact and +59% in dna, about 1.2 Myr). The error falls with age: +10 to 12% at 15 to 30 Ma, and +1 to 2% above 60 Ma. Both versions show it, so it comes from the model and prior, not from the shortcut.
- **Rates.** Speciation and extinction are under-covered, and the dna version overestimates the mean clock rate. Test 2b shows the sampler itself is calibrated, so this comes from the study design: one fixed set of true values, trees kept only at 30 to 120 tips, and exponential priors that pull the rates down.

![Simulation study, coverage by node age](validation/simulation_coverage_by_age.png)

Left: coverage of the 95% interval by true node age (target 0.95). Right: median error in % (above 0 means too old). Blue uses exact branch lengths, orange branch lengths estimated from simulated DNA.

### 4c. Catfishes (close, not identical)

*Data: DNA (an earlier RevBayes analysis, 21 genes) against a phylogram (fFBD).* 553 nodes were matched by clade: r = 0.994, fFBD 1.8 Myr younger on average (median difference 10.5%, largest on young nodes). The earlier analysis used an uncorrelated lognormal clock in RevBayes with the collapse-expand move, so this is not a like-for-like comparison.

## 5. What matters more than the shortcut

### 5a. Which phylogram (23-gene phylogram = 23-gene DNA)

*Data: DNA (RevBayes, 23 genes; the reference of test 4a) against several phylograms given to fFBD.* For Gobiaria and Protacanthopterygii, every run has the same taxa, fixed living-species tree, fossils, constraints, priors and root prior. Only the phylogram changes. The phylograms (IQ-TREE 2.3.6, GTR+G4, branch lengths on the fixed tree) are:

- **23 genes**: the 16,107 sites of test 4a, with 500 bootstrap standard errors.
- **All genes**: every gene of the genome-scale data set (1,132 to 1,133 genes, about 580,000 sites), with 500 bootstrap standard errors.
- **All genes, SE rule**: the same lengths, with the standard errors used for large trees: sqrt(b / 20,000), with a floor of 1 / 20,000.
- **Larger tree, pruned**: branch lengths of a genome-scale phylogram estimated on a much larger tree, pruned to the clade, with the SE rule. Two such phylograms were tested; their branch lengths are identical within these clades, so they are shown once.

Each input was checked: the converter rebuilds the original 4a input exactly, and each phylogram input differs from it only in its branch-length lines. There were two fFBD chains per phylogram, 400 million proposals each. Comparison: `scripts/ctrl_compare.py` (`validation/phylogram_vs_dna_controlled.txt`).

| Data set | Phylogram | Median difference from DNA | Largest | Mean shift | Nodes inside the DNA 95% interval | Root (Ma) |
|---|---|---|---|---|---|---|
| Gobiaria | DNA chains 1-3 vs 4-6 (noise) | 1.5% | 11.9% | | 23 of 23 | 75.4 |
| Gobiaria | 23 genes | 1.0% | 4.6% | +0.5 Myr | 23 of 23 | 75.2 |
| Gobiaria | All genes | 6.3% | 26.8% | -2.7 Myr | 23 of 23 | 75.4 |
| Gobiaria | All genes, SE rule | 6.0% | 26.8% | -2.7 Myr | 23 of 23 | 75.4 |
| Gobiaria | Larger tree, pruned | 8.1% | 38.7% | -3.8 Myr | 23 of 23 | 75.4 |
| Protacanthopterygii | DNA chains 1-3 vs 4-6 (noise) | 3.2% | 12.0% | | 21 of 21 | 138.8 |
| Protacanthopterygii | 23 genes | 1.5% | 3.4% | +0.7 Myr | 21 of 21 | 139.0 |
| Protacanthopterygii | All genes | 5.0% | 46.2% | -2.5 Myr | 21 of 21 | 139.4 |
| Protacanthopterygii | All genes, SE rule | 4.7% | 45.6% | -2.5 Myr | 21 of 21 | 139.5 |
| Protacanthopterygii | Larger tree, pruned | 8.8% | 48.6% | -3.7 Myr | 21 of 21 | 139.4 |

- **Same genes as DNA or as a phylogram: no difference.** With the 23-gene phylogram, ages match the 23-gene DNA analysis as closely as the DNA chains match each other.
- **More genes give younger ages.** The all-gene and larger-tree phylograms make nodes 2.5 to 3.8 Myr younger on average, most on young nodes. Every node stays inside the 23-gene DNA 95% interval. This is a difference in the data, not in the method: the all-gene trees are 17 to 24% shorter than the 23-gene trees, and their relative branch lengths differ (log-log r 0.81 to 0.91 against the 23-gene lengths).
- **The standard errors hardly matter.** Bootstrap standard errors and the large-tree rule give the same ages (within 0.3% at the median).
- **Precision of the inputs.** Median SE/b is 0.116 (Gobiaria) and 0.121 (Protacanthopterygii) for the 23-gene phylograms, against 0.023 and 0.019 for the all-gene phylograms.
- **Mitochondrial share.** Mitochondrial genes (COI and CYTB in the 23-gene set; 10 mitochondrial genes in the all-gene set) make up less than 2% of the all-gene sites. That is one plausible reason the trees differ in length.
- **What this cannot tell.** The true ages of these clades are unknown, so this test shows that the input changes the ages, not which input is more accurate.

![Phylograms against 23-gene DNA](validation/phylogram_vs_dna_controlled.png)

### 5b. fFBD against MrBayes full-DNA FBD (Gobiaria agrees; Protacanthopterygii is clock-sensitive)

*Data: DNA (MrBayes) against a phylogram (fFBD), with RevBayes DNA (test 4a) alongside.* `scripts/make_mb_dna.py` sets up MrBayes with everything it can share with the RevBayes run:

- the same 23-gene alignment (16,107 sites, GTR+G4);
- the fixed living-species tree (partial constraints);
- the same clade constraints, fossil windows, sampling fraction and root prior.

Two settings differ because MrBayes requires it:

- **Clock.** MrBayes has no exponential-per-branch clock, so it uses the independent gamma rates (IGR) clock.
- **FBD priors.** These are set on MrBayes's own parameters: net diversification, turnover and sampling proportion.

A no-data run with the same priors shows how much of each age comes from the DNA. Each clade had two DNA chains and two no-data chains of 50 million generations, sampled every 5,000, with the first 10% dropped. MrBayes trees are in substitutions, so each node age is the node height divided by that sample's clock rate. Scoring: `scripts/compare_mbdna.py` (`validation/mrbayes_dna_A06_A12.txt`; per node and program, `validation/plotdata_mbdna_A06.tsv` and `plotdata_mbdna_A12.tsv`).

| Comparison (node-age medians) | Gobiaria median % (largest), mean shift | Protacanthopterygii median % (largest), mean shift |
|---|---|---|
| Noise: MrBayes DNA chain 1 vs chain 2 | 0.5% (1.7%), -0.1 Myr | 4.1% (17%), +1.3 Myr |
| Noise: RevBayes DNA chains 1-3 vs 4-6 | 1.4% (10.6%), -0.9 Myr | 3.3% (13.7%), +1.4 Myr |
| MrBayes DNA vs RevBayes DNA | 3.1% (21%), -0.2 Myr | 20% (42%), -10.3 Myr |
| fFBD 23-gene phylogram vs MrBayes DNA | 2.8% (25%), +0.6 Myr; 23 of 23 inside the MrBayes 95% interval | 28% (77%), +10.9 Myr; 14 of 21 inside |
| fFBD 23-gene phylogram vs RevBayes DNA | 1.0% (4.6%), +0.5 Myr | 1.5% (3.4%), +0.7 Myr |
| MrBayes no data vs MrBayes DNA | 8% | 54% |
| Root age (Ma): RevBayes DNA / MrBayes DNA / fFBD | 75.2 / 74.0 / 75.2 | 138.9 / 138.8 / 139.0 |

**Gobiaria.** All three agree, within about twice the chain noise.

**Protacanthopterygii.** The two DNA programs differ beyond their chain noise.

- MrBayes puts the inner nodes 5 to 24 Myr younger. For example, one 11-tip node is 91 Ma in RevBayes and 68 Ma in MrBayes (95% interval 53 to 86).
- MrBayes intervals are about twice as wide.
- The root, held by its prior, agrees.
- fFBD stays within 1.5% of RevBayes, whose clock and priors it shares.
- The DNA moves the MrBayes ages far from its no-data run (54% at the median). So the difference comes from how the DNA is read under each clock, not from the priors alone.

**Reading.** Given the same model, the shortcut reproduces full-DNA FBD (tests 4a and 5a). This test shows that the clock model can change node ages more than the shortcut does.

### 5c. Clock models by marginal likelihood (gamma or lognormal; exponential worse)

The clock is chosen by marginal likelihood, estimated by stepping-stone sampling (Xie et al. 2011), with path sampling reported alongside. Two fits answer slightly different questions: which clock best explains the DNA of small clades, and which best explains the phylogram that is actually dated.

**DNA fit (RevBayes).** *Data: DNA.* `scripts/clock_ss.py` writes a RevBayes 1.3.2 power-posterior analysis for each clock on the Gobiaria and Protacanthopterygii 23-gene alignments (GTR+G4, fixed living-species tree, 63 powers).

| Clock | Rate prior | Hyperprior |
|---|---|---|
| Strict | one rate m | |
| Exponential (used in tests 1 to 5b) | rate ~ Exponential(mean m) | |
| Lognormal | lognormal, mean m, log-scale sd sigma | sigma ~ Exp(mean 0.587) |
| Gamma | Gamma(shape k, mean m) | k ~ Exp(1) |
| IGR | Gamma(shape t/v, mean m), t = branch duration | v ~ Exp(10) |
| Autocorrelated lognormal | log rate ~ Normal(log parent rate - s^2 t/2, s^2 t); root branches centered on m | s ~ Exp(10) |

All clocks use m ~ Exp(10). Node ages are set in one of three ways: fixed at the RevBayes DNA medians, fixed at the MrBayes DNA medians, or estimated under a birth-death prior with the oldest fossil of each clade as a minimum age. Each setting has two replicates.

**Phylogram fit (fFBD).** *Data: phylogram.* `ffbd --clock C --ss 64` on the 1,184-species phylogram with 1,588 fossils (SE rule, rho 3.25%), for the five fFBD clocks, with the same priors as above. That is 65 powers, beta = (i/64)^(1/0.3). Each power runs 50 million burn-in proposals and 250 million sampled proposals, after 4 billion tuning proposals at power 1. Two replicates per clock.

**Checks of the new code** (`validation/clock_checks.txt`). The gamma, IGR and autocorrelated lognormal clocks and the stepping-stone code are new in fFBD.

1. **Regression.** With the exponential clock, the lognormal input and the no-data mode, the program gives byte-identical log and tree files to the previous version.
2. **Caches.** With a full recompute after every proposal (`--check-every-step`), there is no error for any clock, on the small example (300,000 proposals) and on a 1,184-species input (5,000 proposals).
3. **Densities.** The clock prior matches `scipy.stats` (`scripts/clock_density_check.py`). The largest difference is 7e-15 to 2e-9 on the small example, and 4e-12 to 1e-6 on 2,366 branches (ages read from the log at 10 significant digits).
4. **Prior recovery.** With no data, the hyperparameter of each clock follows its exponential prior (Kolmogorov-Smirnov p 0.38 to 0.97). The mean rate follows Exp(10) (p 0.69 to 0.98), and every branch rate averages 0.097 to 0.104 (expected 0.1).
5. **Stepping-stone against brute force.** On the small example, the marginal likelihood was also estimated as the mean likelihood over 500,000 prior draws:

| Clock | Stepping-stone | Brute force |
|---|---|---|
| Exponential | 7.387 | 7.393 +- 0.013 |
| IGR | 7.286 | 7.291 +- 0.010 |
| Autocorrelated lognormal | 7.468 | 7.466 +- 0.009 |

Path sampling comes out about 0.1 lower, a known discretization bias with few powers, so stepping-stone is the main estimate.

**Results** (`validation/clock_fit_results.txt`). The tables give the log marginal likelihood by stepping-stone; the replicates are listed where there are two.

DNA (RevBayes, 23 genes). Node ages are set three ways: fixed at the RevBayes DNA medians, fixed at the MrBayes DNA medians, or free under fossil minimum ages.

| Clock | Gobiaria, ages RevBayes | Gobiaria, ages MrBayes | Gobiaria, ages free | Protacanthopterygii, ages RevBayes | Protacanthopterygii, ages MrBayes | Protacanthopterygii, ages free |
|---|---|---|---|---|---|---|
| Strict | -63,210.4 / -63,211.0 | -63,126.9 | -63,087.7 / -63,087.6 | -49,031.6 / -49,032.2 | -48,733.1 | -48,772.7 / -48,772.2 |
| Exponential | -62,479.9 / -62,479.8 | -62,480.8 | -62,571.6 / -62,572.7 | -48,520.8 / -48,522.0 | -48,519.5 | -48,632.2 / -48,631.4 |
| Lognormal | **-62,470.6 / -62,471.7** | **-62,472.2** | -62,564.6 / -62,566.2 | **-48,510.0 / -48,508.6** | -48,499.9 | -48,622.4 / -48,622.9 |
| Gamma | -62,472.8 / -62,472.3 | -62,475.8 | -62,566.1 / -62,566.3 | -48,510.6 / -48,511.3 | -48,503.2 | -48,624.2 / -48,623.1 |
| IGR | -62,499.6 / -62,497.4 | -62,491.7 | -62,594.0 / -62,589.0 | -48,544.3 / -48,545.2 | -48,515.1 | -48,642.3 / -48,646.2 |
| Autocorrelated lognormal | -62,485.8 / -62,486.4 | -62,490.9 | **-62,564.2 / -62,564.1** | -48,512.6 / -48,511.4 | **-48,497.4** | **-48,617.4 / -48,617.5** |

Phylogram (`ffbd --ss`, 1,184 species, 1,588 fossils, seeds 1101 / 1102, run time on one core):

| Clock | Stepping-stone | Run time |
|---|---|---|
| **Gamma** | **5,745.6 / 5,761.4** | 3.1 h |
| Lognormal | 5,746.9 / 5,749.4 | 2.9 h |
| Autocorrelated lognormal | 5,709.8 / 5,712.7 | 3.6 h |
| Exponential | 5,609.0 / 5,603.1 | 2.5 h |
| IGR | 5,264.5 / 5,315.0 | 3.8 h |

- **Gamma and lognormal fit best or nearly best everywhere.** They lead with RevBayes ages, on Gobiaria with MrBayes ages, and on the phylogram, and stay within about 6 log units of the best elsewhere (with free ages, lognormal is within 1 of the best on Gobiaria and 5 on Protacanthopterygii). They are within about 5 log units of each other in every column, so the data cannot separate them. The final dates use gamma (best on the phylogram that is dated), with lognormal as a check.
- **Exponential is clearly worse:** by 9 to 22 log units on the DNA with fixed ages, by 8 to 14 with free ages, and by about 147 on the phylogram.
- **IGR fits poorly,** especially on the large phylogram. This bears on test 5b, where MrBayes had to use IGR.
- **The autocorrelated clock is mixed:** best with free ages on both sets (on Gobiaria tied with lognormal) and for Protacanthopterygii with MrBayes ages, but far behind on the phylogram.
- **Seed agreement.** RevBayes replicates agree within about 2 log units (IGR with free ages: 4 to 5). On the phylogram, the gamma seeds differ by 16 and the IGR seeds by 51, which is small next to the gaps between clocks.
- **Path sampling is unusable on the 1,184-species phylogram.** Its estimates vary by tens of thousands between seeds, because the likelihood is very large and negative near power 0, where the trapezoid rule fails. Stepping-stone is stable there, and it is the estimate used.

### 5d. Sampling fraction (rho)

*Data: phylogram.* fFBD fixes rho, the fraction of living species in the tree. A 1,184-species phylogram (pruned from a genome-scale phylogram of a larger tree, SE rule) with 1,588 fossils was dated at rho = 3.25% (the true fraction) and at 10, 15, 25 and 50%. Each setting had two chains of 20 billion proposals. Change in the median ages of 17 major crown nodes and the root:

| rho | Root | Major crown nodes |
|---|---|---|
| 10% | -0.5% | 0.2 to 2% younger |
| 15% | -0.5% | 0.5 to 4% younger |
| 25% | -0.7% | 1 to 5% younger |
| 50% | -0.7% | 1 to 8% younger, most on younger crowns |

Overstating rho makes dates somewhat younger, but even a 15-fold error moves them less than the choice of genes (5a) or clock (5b).

### 5e. Few against many genes, with known true ages

*Data: phylograms estimated from simulated DNA.* Test 5a showed that more genes change the ages on real clades, but it could not tell which answer is right. This test uses the 100 true trees of test 4b (`scripts/sim_genes.py`).

**Genes.** A multi-gene data set is simulated on each tree, gene by gene:

- **Nuclear genes.** Each has its own rate multiplier (Gamma, shape 2, mean 1), its own GTR rates and base frequencies, and its own rate-variation shape (alpha uniform 0.3 to 1.5). Lengths are 500 to 1,000 sites for 21 exon-like genes, and 300 to 700 sites for the rest.
- **Mitochondrial-like genes.** Each evolves at 10 times the rate, with AT-rich composition and alpha 0.3, so they saturate on deep branches.

**Two gene sets.** The small set is part of the large one, as in the real data:

- **few**: 21 nuclear plus 2 mitochondrial-like genes (about 18,000 sites).
- **many**: 1,000 genes (about 500,000 sites).

**Analysis.** Each set is analyzed like the real clades: concatenated under one GTR+G4 model, with ML branch lengths on the true topology. The arms are:

- **few**: 100 bootstrap SEs.
- **few, SE rule** and **many, SE rule**: the SE rule.
- **exact**: the true branch lengths, from test 4b. This is the reference for a perfect phylogram.

Each arm ran fFBD for 200 million proposals per tree, with the same fossils, constraints and priors. Scoring: `scripts/sim_genes_summary.py` (`validation/sim_genes_100reps.txt`), over 6,911 nodes.

| Arm | Coverage of the 95% interval | Median relative error | Median error | Mean error | Median interval width |
|---|---|---|---|---|---|
| exact (true branch lengths) | 0.931 | 12.0% | 3.13 Myr | 4.41 Myr | 21.2 Myr |
| few (23 genes, bootstrap SE) | 0.895 | 19.6% | 3.55 Myr | 4.90 Myr | 22.1 Myr |
| few (23 genes, SE rule) | 0.894 | 19.6% | 3.55 Myr | 4.90 Myr | 22.0 Myr |
| many (1,000 genes, SE rule) | 0.907 | 17.1% | 3.39 Myr | 4.77 Myr | 21.9 Myr |

By true node age (coverage / median relative error):

| Arm | 0-5 Ma | 5-10 | 10-20 | 20-40 | 40-60 | 60-100 |
|---|---|---|---|---|---|---|
| exact | 0.92 / +56% | 0.93 / +21% | 0.93 / +14% | 0.94 / +8% | 0.93 / +4% | 0.97 / +1% |
| few | 0.83 / +92% | 0.91 / +35% | 0.91 / +22% | 0.91 / +11% | 0.91 / +6% | 0.96 / +2% |
| many | 0.87 / +73% | 0.91 / +30% | 0.91 / +20% | 0.92 / +10% | 0.91 / +6% | 0.95 / +2% |

- **More genes are more accurate.** The 1,000-gene ages are closer to the truth than the 23-gene ages on 4,333 of 6,911 nodes (62.7%). They close about 40% of the gap between 23 genes and perfect branch lengths.
- **The gain is largest on young nodes.** Under 5 Ma, coverage rises from 0.83 to 0.87 and the bias falls from +92% to +73%. Above 40 Ma the gene sets hardly differ.
- **Young nodes still come out too old.** Even with perfect branch lengths they are +56% too old. That bias comes from the model and priors (test 4b).
- **The SE rule and bootstrap SEs give the same result,** as on the real clades (test 5a).
- **Caveat.** The simulated genes evolve under models the analysis can fit, so model misspecification on real genes could make the gain smaller or larger.

### 5f. Partitioned branch lengths, with known true ages

*Data: phylograms from simulated DNA, trees 51 to 100 of test 5e (3,393 nodes).* In test 5e, nodes under 5 Ma came out +93% too old with 23 genes, against +60% with perfect branch lengths. The extra bias comes from the branch lengths, not from fFBD. One GTR+G4 model for genes that evolve at different rates makes short branches too long relative to long ones: on edges touching nodes under 5 Ma, +25% with 23 genes, +13% with 1,000 genes and +1% with perfect branch lengths. Those inflated short branches push young nodes older.

**Part 1: genes differ in rate (the data of test 5e).** Arms, all with the SE rule unless stated:

- **one model**: concatenated, one GTR+G4 (test 5e).
- **SEs inflated**: one model, with each standard error multiplied by a factor per branch-length class, calibrated on trees 1 to 50 (so not tuned on the trees scored here).
- **by gene**: one GTR+F+G4 per gene, edge-proportional branch lengths (IQ-TREE `-p`).

| Arm | Coverage of the 95% interval | Median relative error | Under 5 Ma: coverage / median relative error |
|---|---|---|---|
| exact (true branch lengths) | 0.930 | 12.3% | 0.93 / +60% |
| 23 genes, one model (bootstrap SE) | 0.890 | 20.1% | 0.83 / +93% |
| 23 genes, SEs inflated | 0.902 | 19.5% | 0.87 / +90% |
| 23 genes, by gene | 0.910 | 15.1% | 0.90 / +65% |
| 1,000 genes, one model | 0.901 | 17.4% | 0.87 / +73% |
| 1,000 genes, by gene | 0.909 | 15.0% | 0.90 / +63% |

**Part 2: genes also differ by codon position.** Real protein-coding genes differ at least as much between codon positions as between genes, and the genes of part 1 have no codon structure. `scripts/sim_codons.py` re-simulates the 23 genes codon by codon on the same trees: positions 1, 2 and 3 get rate multipliers of 0.55, 0.30 and 2.15 (nuclear) or 0.35, 0.12 and 2.53 (mitochondrial-like), each varied by gene, and position 3 has its own composition, transition bias and rate variation. The true scheme is gene x codon position. Five schemes were compared:

| Scheme (23 genes, codon structure) | Coverage of the 95% interval | Median relative error | Under 5 Ma: coverage / median relative error |
|---|---|---|---|
| exact (true branch lengths) | 0.930 | 12.3% | 0.93 / +60% |
| one model for all sites | 0.879 | 21.5% | 0.79 / +106% |
| by codon position (3 parts) | 0.882 | 20.4% | 0.81 / +100% |
| by gene (23 parts) | 0.900 | 17.2% | 0.87 / +79% |
| by gene x codon position (69 parts) | 0.905 | 15.6% | 0.89 / +68% |
| ModelFinder, gene x codon merged (`-m MFP+MERGE`) | 0.909 | 15.1% | 0.90 / +67% |

- **Partitioning removes most of the extra bias.** Under 5 Ma, the right scheme takes coverage from 0.79 to 0.90 (0.93 with perfect branch lengths) and the bias from +106% to +67% (+60%). The remaining bias comes from the model and priors (test 4b).
- **The scheme has to match where rates differ.** By codon position alone is hardly better than one model, and by gene alone gets only part of the way. Gene x codon position and the ModelFinder scheme are best. ModelFinder merged the 69 parts into 20 to 45 subsets (median 32) and lost nothing.
- **Inflating the standard errors does not fix it.** It widens the intervals a little but leaves the bias.
- **Old nodes hardly change.** Above 20 Ma the schemes differ by at most 1 to 2 points.
- **Caveat.** How much each scheme helps depends on how much rates differ between genes and between codon positions. Here genes differ a lot (rate multipliers Gamma with shape 2, mitochondrial-like genes 10 times faster). Where codon positions dominate, partitioning by gene alone will do worse than here.

Scoring: `scripts/young_fix_summary.py` (`validation/young_fix_50reps.txt`) and `scripts/codon_test_summary.py` (`validation/codon_test_50reps.txt`), as in test 5e.

## 6. Large trees

### 6a. Convergence (passed)

*Data: phylogram.* There were two chains each at 1,185 and 2,424 tips, with 20 billion proposals each (about 2 hours on one core).

- Effective sample sizes are 500 to 800 for the main parameters, and at least 139 for node ages.
- Node-age medians agree between chains to 0.9% at the median, and 95% of nodes agree within 5%.

### 6b. Crown, stem and daughter-stem rules (passed)

*Data: phylogram (small example, bears).* The rules restrict where a fossil may attach: only below the crown node (crown), never below it (stem), or below it but in neither of its two daughter crowns (daughter stem). They add no density term. Proposals that would break a rule are rejected, which leaves the target distribution as the unconstrained one restricted to the allowed states. Three checks:

1. **Exact conditioning test.**
    - **Setup.** On the small example (`examples/example_crown_stem.txt`), a run with a crown rule (FOSSIL_1) and a stem rule (FOSSIL_3) was compared with unconstrained runs, keeping only the samples where both rules held. There were 11 seeds per side and 100,001 samples each.
    - **Result.** The rules held in every sample of the constrained runs, and all quantities agreed within 1.4 standard errors (`validation/crown_stem_test_11seeds.txt`).
    - **Further checks.** A crown-only test with 2 seeds also agreed. `--check` runs, which validate the full state after every proposal, raised no error.
2. **Regression.** With no crown or stem rules, the new version gives byte-identical log and tree files to the previous release on Gobiaria, Protacanthopterygii, bears and catfish, with and without DNA (`validation/regression_previous_release.txt`).
3. **Daughter-stem rule, exact conditioning test.**
    - **Setup.** On the bears example (`examples/bears_daughter_stem.txt`), *Ursus abstrusus* was given the daughter stem of the node of *Ursus* + *Helarctos* (daughters: the *Helarctos* group and *U. arctos* + *U. maritimus*), and *U. spelaeus* the daughter stem of *U. arctos* + *U. maritimus* (daughters: the two living species). Runs with both rules were compared with runs without them, keeping only the samples where both held (`scripts/rule_filter_check.py`). There were 11 seeds per side, 50 million proposals and 10,000 samples each.
    - **Result.** The rules held in all 110,000 samples with the rule (9,521 of 110,000 unconstrained samples met them). All 20 logged quantities agreed within 1.7 standard errors. Both daughters were used: *U. abstrusus* sat on the *Helarctos*-group stem in 27% of samples and on the *arctos* + *maritimus* stem in 73% (`validation/daughter_stem_test_11seeds.txt`).
    - **Further checks.** An initial tree that breaks the rule is refused by ffbd and by the converter, and `--auto-start` builds a valid start. `--check-every-step` runs, which validate the full state (rules included) after every proposal, raised no error. With no daughter-stem rule, output is byte-identical to the previous release (15 settings).

### 6c. Speed

The run time was 0.39 seconds per million proposals on one core of a compute cluster, about 2.6 million proposals per second. On a laptop it was 0.13 to 0.16 seconds per million. Speed was the same at 1,185 and 2,424 tips.

### 6d. Automatic starting tree (passed)

*Data: phylogram.* Without an `initial.nwk`, or with `--auto-start`, `scripts/ffbd_convert.py` builds the starting tree from the tree of living species, the fossil windows and the clade constraints:

- **Fossils.** Each fossil goes on the stem of the smallest constraint containing it, at its minimum age. Fossils on one stem are stacked from the smallest constraint up.
- **Crown-rule and daughter-stem fossils** go on the stem of the crown node's first child (a daughter crown node), which meets both rules.
- **Node ages** start at the mean path height of the tree's branch lengths, scaled to the initial root age. They are then pushed up 0.01 Myr above any child or fossil, and to the minimum of any node calibration.

The converter then runs the same checks as on a supplied tree. If the tree cannot be built, it stops with a message, for example when a constraint's living species are not a clade of the tree.

Tests (`validation/auto_start_check.txt`):

1. **Validity.** The automatic trees pass every check on Gobiaria, Protacanthopterygii and two 1,184-species sets: 1,588 and 1,587 fossils, 430 constraints, crown and stem rules, and hard minimum ages on calibrated nodes. Apart from the starting tree, the input files are identical to those built from the supplied start (the internal node numbering follows the tree shape). A per-step consistency check (`--check-every-step`, 20,000 proposals) raised no error.
2. **Same answer.** Gobiaria and Protacanthopterygii were run from both starts (200 million proposals, the same seed). Node-age medians:

| Data set | Median difference | Largest | Root, supplied vs automatic |
|---|---|---|---|
| Gobiaria | 0.17% | 0.73% | 74.83 vs 74.82 Ma |
| Protacanthopterygii | 0.29% | 1.12% | 138.60 vs 138.53 Ma |

### 6e. Clades of fossils only (passed)

*Data: no data and simulated phylograms.* A clade constraint may hold fossils only (README, Clades of fossils). The move `regraft_clade` moves such a clade as a whole to another branch of its parent constraint. Results: `validation/fossil_clade_checks.txt`.

- **Why the move is needed.** Without it the fossils stayed together, but the clade never left its starting branch: on the Gobiaria set (24 living species) with a test clade of three fossils inside a 16-species group, the clade sat on the same branch in all 1,001 samples. With the move it visited 16 branches.
- **Cache check** after every proposal: no error with every clock (5), with estimated shift times (`free:2`), and with heated chains (heat on FBD or on FBD and data). Restart from a checkpoint byte-identical.
- **Start does not matter.** On `examples/example_fossil_clade.txt` (FOSSIL_1 and FOSSIL_3 form a clade inside the clade of A and B), two runs started with the fossil clade on the stem of A and B and two started with it on branch A (20 million proposals each) agree: stem of A and B 0.905 to 0.911, branch A 0.043 to 0.050, branch B 0.044 to 0.047; root age 19.14 to 19.23.
- **Simulation-based calibration.** `ffbd_sim` with `FFBD_SIM_FOSSIL_CLADE=1` keeps only trees in which FOSSIL_1 and FOSSIL_3 form a clade of their own (`sbc.py --fossil-clade`). SBC starts each chain at the true tree, so it tests that the moves are correct, not that they mix; the two tests above cover mixing.

| Setting | Replicates | Smallest p (chi-square, KS) | Result |
|---|---|---|---|
| Root conditioning, with data | 500 | 0.020, 0.036 | Passed |
| Root conditioning, no data | 1,000 | 0.025, 0.007 | Passed |
| Origin conditioning, with data | 500 | 0.018, 0.053 | Passed |

14 quantities each; Bonferroni threshold 0.0036.

- **No fossil clade: same output as before.** 24 settings without estimated shifts are byte-identical to the two previous releases, and 14 settings with estimated shifts, heated chains or stepping-stone are byte-identical to the previous release (this release also makes the shift-time move `shift_data` faster without changing its output). `ffbd_sim` without the option writes the same files.
- **Automatic starting tree.** `ffbd_convert.py` builds each fossil-only clade (nested ones kept as clades) and hangs it, as one unit, on the stem of the smallest constraint with living species that holds it. Tested on the Gobiaria set with a fossil pair nested in a fossil trio: the start is valid and both clades hold in every sample.

## 7. fFBD against node dating

*Data: simulated phylograms, with known true ages.* fFBD (fast mode, phylogram input) was compared with 7 node-dating methods. Every method got the same phylogram of the living species, on the true topology, and the same fossil information. Result tables: `validation/ffbd_vs_node_dating_*.csv` (listed at the end of this section).

**Methods and settings.**

| Method | Version | Settings |
|---|---|---|
| fFBD | commit 39c8391 (20 Nov 2026) | The clock was chosen by stepping-stone marginal likelihood among `exp`, `ln`, `gam`, `igr` and `acln` (2 seeds each). Then 2 chains of 500 million proposals were run with the best clock. If the root-age ESS was under 200 in either chain, both were rerun with 2 billion. Branch-length standard errors used the SE rule, sqrt(b / 1000) with a floor of 1 / 1000. Ages are posterior means. |
| RelTime | MEGA 10.2.6 | Default settings. |
| treePL | 1.0 | Smoothing chosen by leave-one-out cross-validation. |
| chronos, 4 models | ape 5.8.1 | Clock, discrete (2, 3 or 5 rate categories), correlated and relaxed. Lambda 0.01 to 100; the tree with the best fit score was kept. Each model is scored as a separate method. |
| MD-Cat | 1.0.2 | Default settings. |

**Simulated data.**

- **Trees.** Birth-death trees (speciation 0.045, extinction 0.025 per lineage per Myr) with 3 short bursts of fast speciation. The root is at 100 Myr, and each tree has 93 to 120 living species. There are two families of 10 trees: **main** (bursts at 40 to 85% of the time from the root) and **early burst** (bursts at 3 to 25%).
- **Phylograms.** Branch length = rate x time, plus Poisson noise at 1000 sites. Each tree has 4 phylograms, one per rate model:
    - **acln**: autocorrelated lognormal rates;
    - **ucln**: uncorrelated lognormal rates (sd 0.5);
    - **discrete**: each branch has one of 3 rates (0.4, 1, 2.5);
    - **punct**: near-clock rates plus a burst of substitutions at each speciation.
- **Data sets.** 10 trees x 4 rate models = 40 data sets per family, and 80 per fossil set.
- **Error.** Mean |estimated age - true age| over the nodes, divided by the true root age. One value per data set; tables give the mean over 40 data sets.
- **Rate model.** No method was told the true rate model (test 7d).

### 7a. Ten node calibrations per tree

Each tree had 10 calibrations: a root interval, 2 other intervals and 7 minimum ages. The minima were 60 to 98% of the true age. For fFBD, each calibration became one fossil with its age at the minimum, placed in the calibrated crown. The two intervals also became hard node calibrations, and the root interval became a uniform root prior. This gave fFBD the same information as node dating.

| Sim | fFBD error | Best other method | fFBD best in (of 40) |
|---|---|---|---|
| main | 0.031 | MD-Cat 0.040 | 20 |
| early burst | 0.042 | MD-Cat 0.060 | 27 |

fFBD had the lowest mean error, but its lead was small. MD-Cat was slightly better for the punctuated rate model in both families (0.027 against 0.029, and 0.032 against 0.034) and for the discrete rate model in sim main (0.036 against 0.043).

### 7b. Simulated fossil records

The fossil rules follow test 4b.

- **Fossils.** A Poisson process along every branch of the full tree, on living and extinct lineages. Two rates were used: **sparse**, 0.01 per lineage per Myr, and **dense**, 0.05.
- **Age window.** Each fossil's window is 2 to 8 Myr wide (uniform) and holds the true age.
- **Placement.** Each fossil is placed on the living clade where its lineage joins the tree. With probability 0.25 it goes on the parent clade instead, and with probability 0.25 on the grandparent clade, as when the morphology places a fossil less exactly.
- **fFBD input.** Every fossil with its age window, the clade constraints and the root prior.
- **Node-dating input.** Each fossil gives a minimum age (the lower end of its window) to its node. Each node keeps only its oldest minimum. The root keeps its interval, and there are no other maximum ages.
- **Fewer species.** 50% or 25% of the living species were kept at random, with the same fossils. The 25% set is inside the 50% set, and both sides of the root are always kept. Fossil placement and node minima were then recomputed on the kept species, and fFBD got rho equal to the kept share.

All 8 methods gave a tree for 80 of 80 data sets in every set (after the repairs of test 7f). Mean error on all nodes of each set's tree:

| Fossils | Species kept | Fossils per tree | Sim main: fFBD | Sim main: best other | fFBD best in | Early burst: fFBD | Early burst: best other | fFBD best in |
|---|---|---|---|---|---|---|---|---|
| sparse | 100% | 30 / 51 | 0.035 | 0.058 (RelTime, MD-Cat) | 26 | 0.038 | 0.059 (MD-Cat) | 30 |
| sparse | 50% | 30 / 51 | 0.040 | 0.067 (RelTime) | 26 | 0.045 | 0.071 (MD-Cat) | 30 |
| sparse | 25% | 30 / 51 | 0.048 | 0.074 (RelTime) | 24 | 0.048 | 0.087 (RelTime) | 33 |
| dense | 100% | 158 / 258 | 0.021 | 0.056 (MD-Cat) | 38 | 0.028 | 0.058 (MD-Cat) | 37 |
| dense | 50% | 158 / 258 | 0.024 | 0.072 (MD-Cat) | 37 | 0.032 | 0.079 (MD-Cat) | 38 |
| dense | 25% | 158 / 258 | 0.027 | 0.082 (RelTime) | 39 | 0.034 | 0.097 (MD-Cat) | 38 |

"Fossils per tree" gives the mean for sim main / early burst. "fFBD best in" counts data sets out of 40. treePL and the 4 chronos models were always further behind, at 0.09 to 0.19.

These numbers use a different set of nodes at each species level, because a pruned tree keeps mostly the deeper nodes. Test 7c compares the levels on the same nodes.

### 7c. The same nodes: error against fossils per node

All 6 sets were scored on the same nodes: the internal nodes of the 25%-species tree, with the root (22 to 29 per tree). "Fossils per node" is the number of fossils divided by the number of internal nodes of the set's tree (the figure calls a node an MRCA). "Fossils used" is the share of the fossils that node dating keeps: calibrated nodes divided by fossils.

| Sim | Fossils | Species kept | Fossils per node | Fossils used (node dating) | fFBD error | Best other method | Other / fFBD | fFBD best in (of 40) |
|---|---|---|---|---|---|---|---|---|
| main | sparse | 100% | 0.28 | 77% | 0.048 | RelTime 0.081 | 1.7x | 24 |
| main | sparse | 50% | 0.57 | 61% | 0.044 | RelTime 0.076 | 1.7x | 28 |
| main | sparse | 25% | 1.16 | 46% | 0.048 | RelTime 0.074 | 1.5x | 24 |
| main | dense | 100% | 1.50 | 36% | 0.024 | MD-Cat 0.080 | 3.3x | 37 |
| main | dense | 50% | 3.04 | 23% | 0.024 | MD-Cat 0.083 | 3.5x | 38 |
| main | dense | 25% | 6.16 | 13% | 0.027 | RelTime 0.082 | 3.0x | 39 |
| early burst | sparse | 100% | 0.48 | 57% | 0.048 | MD-Cat 0.079 | 1.6x | 31 |
| early burst | sparse | 50% | 0.98 | 44% | 0.048 | MD-Cat 0.080 | 1.7x | 31 |
| early burst | sparse | 25% | 1.99 | 32% | 0.048 | RelTime 0.087 | 1.8x | 33 |
| early burst | dense | 100% | 2.46 | 25% | 0.031 | MD-Cat 0.082 | 2.6x | 37 |
| early burst | dense | 50% | 4.96 | 15% | 0.033 | MD-Cat 0.093 | 2.8x | 35 |
| early burst | dense | 25% | 10.10 | 9% | 0.034 | MD-Cat 0.097 | 2.9x | 38 |

- **More fossils help only fFBD.** With 5 times more fossils, fFBD's error fell from 0.048 to 0.024 (main) and to 0.031 (early burst). MD-Cat and RelTime did not improve.
- **Fewer species, with the same fossils, change little on the same nodes.** fFBD stayed flat. MD-Cat and RelTime stayed about flat, and chronos and treePL improved somewhat.
- **Why errors rise with fewer species in test 7b.** The pruned trees keep mostly deeper nodes, which have larger errors. On the same nodes the rise goes away.

![fFBD against seven node-dating methods on simulated trees](validation/ffbd_vs_node_dating_same_nodes.png)

Each point is the mean error of one method over 40 data sets. Along each line the species go from 100% to 50% to 25% (left to right) with the same fossils. In each panel the left group of lines has sparse fossils and the right group dense fossils.

### 7d. Clock models: no method was told the true rate model

- **fFBD** chose the clock for each data set by stepping-stone marginal likelihood among its 5 clocks, then ran the chains with the winner.
- **chronos**: all 4 models were run and scored as 4 separate methods. None was picked as "the" chronos result.
- **RelTime, treePL, MD-Cat**: each has its own fixed way to handle rate variation, so there was no model to choose. treePL chose only its smoothing value, by cross-validation.

Clock that fFBD chose, over the 480 data sets of test 7b (120 per simulated rate model):

| Simulated rate model | Clock fFBD chose |
|---|---|
| acln (autocorrelated lognormal) | `acln` 111, `ln` 9 |
| ucln (uncorrelated lognormal) | `ln` 65, `gam` 51, `exp` 3, `acln` 1 |
| discrete (3 rates) | `gam` 73, `exp` 38, `ln` 9 |
| punct (burst at each speciation) | `ln` 81, `acln` 29, `igr` 10 |

fFBD's choice followed the simulated model. It has no discrete or punctuated clock, so for those two it mostly picked an uncorrelated clock. In test 7a the pattern was the same (acln: `acln` 20 of 20; ucln: `ln` 13, `gam` 7; discrete: `gam` 14, `exp` 4, `ln` 2; punct: `ln` 17, `acln` 3).

### 7e. fFBD run checks

| Set | 95% interval holds the true age (share of nodes) | Root in the 95% interval (of 40): main / early burst |
|---|---|---|
| 7a | 0.90 / 0.89 | 39 / 31 |
| 7b sparse, 100% / 50% / 25% species | 0.87 to 0.91 | 40, 40, 40 / 32, 37, 37 |
| 7b dense, 100% / 50% / 25% species | 0.87 to 0.90 | 39, 39, 40 / 31, 33, 35 |

- **Intervals.** The 95% intervals held the true age at 87 to 91% of nodes, a little below 95%.
- **Root.** The root interval missed more often on early-burst trees: 31 to 37 of 40 held the true root.
- **Chain length.** The longer chains (2 billion proposals) were needed in 26 of 80 data sets of test 7a and 80 of 480 of test 7b. After them the root-age ESS was still under 200 in 13 and 36 data sets, mostly early-burst ones. These were kept; their mean error is close to that of the others (0.040 against 0.036 in 7a, 0.032 against 0.035 in 7b).
- **Run time** per data set, with the clock choice and both chains, averaged 6 to 13 min in the sets of test 7b and 16 min in test 7a; the longest took 66 min. The runs were on a laptop, 3 data sets at a time, with other jobs running.

### 7f. Node-dating failures and how they were repaired

So that all 8 methods could be compared on every data set, failed node-dating runs were repaired. Counts are out of the 480 data sets of test 7b:

- **treePL** stopped with "problem initializing" in 130 data sets. These had crossed nested minima: a node with an older minimum than its ancestor. treePL was rerun with each node's bounds rewritten to the bounds that the nesting implies, which allow the same ages.
- **chronos** gave no valid tree for 21 model fits in 17 data sets, mostly the clock model. These were refitted with guards against invalid values; 3 of them needed a small fix of slightly negative branches (0.01 to 0.12 Myr). Two of the 17 data sets had fits that hung for hours and were stopped after 60 min.
- **MD-Cat** gave no tree in 18 data sets. A rerun worked in 10 (8 of them with another seed), and the ECOS solver was needed in 8.

fFBD needed no repair.

### Limits of test 7

- **The simulations match fFBD's model.** The fossil process in the simulations is the same kind of process that fFBD assumes.
- **The SE rule matches the data.** fFBD's rule for branch-length standard errors matches how the phylograms were made (Poisson noise at 1000 sites).
- **True topology.** All methods used the true topology.
- **Minimum ages only.** Node dating got minimum ages (plus the root interval), as is common practice. Maximum ages from expert judgment were not tested.
- **Scripts.** The simulation and scoring scripts belong to a separate simulation pipeline and are not in this repository; the result tables are.

Result files (in `validation/`):

| File | Contents |
|---|---|
| `ffbd_vs_node_dating_by_set.csv` | Tests 7a and 7b: mean error, rank and number of data sets won, per method, set and rate model |
| `ffbd_vs_node_dating_same_nodes.csv` | Test 7c: the table above for all 8 methods |
| `ffbd_vs_node_dating_same_nodes_per_dataset.csv` | Test 7c: one row per data set, set and method |
| `ffbd_vs_node_dating_ffbd_runs.csv` | Tests 7d and 7e: for each fFBD run, the clock chosen, chain length, root ESS, error and interval coverage |
| `ffbd_vs_node_dating_same_nodes.png` | The figure |

## 8. Rate diffusion through time

### 8a. Simulated data: calibration and recovery of trends (passed; extinction trends not recovered)

*Data: no data and simulated phylograms.* `--rate-diffusion` links the skyline intervals: the log of speciation and of extinction takes a random step from one interval to the next, with an estimated spread (sigma) and drift (README, Rate diffusion through time). Results: `validation/rate_diffusion_checks.txt`.

**Code checks.** Without `--rate-diffusion`, the log and tree files are byte-identical to the previous release in 32 settings (4 examples; default, no data, fixed shifts, `free:2` with 3 heated copies; gamma and exponential clocks). Cache check after every proposal: 10 runs (5 option sets, 2 clocks) and a run resumed from a checkpoint, no error. With the FBD density and the data off, the chain returns the priors: sigma mean 0.250 and sd 0.250 (prior 0.25 for both), drift sd 0.0500 (prior 0.05), variance of the standardized steps 0.98 to 1.02, oldest interval mean 0.099 (prior 0.1).

**Simulation-based calibration.** `ffbd_sim` draws sigma, the drift, the rate of the oldest interval and every step from their priors, then the tree and the phylogram (`sbc_sky.py --diffusion R,S`). 19 to 26 quantities, including the 2 or 4 diffusion parameters; chi-square and KS tests; Bonferroni threshold 0.05 divided by the number of quantities. Every run is listed:

| Run | Moves | Replicates | Smallest p (chi-square, KS) | Threshold | Result |
|---|---|---|---|---|---|
| A: shifts 5 and 10; sigma ~ Exp(10), drift ~ Normal(0, 0.05) | first | 1,000 | 0.046, 0.013 | 0.0022 | Passed |
| B: shifts 5 and 10; sigma ~ Exp(3), drift ~ Normal(0, 0.1) | first | 1,000 | 0.0059, 0.012 | 0.0022 | Passed |
| C: shifts 4, 8 and 12; priors as A; no data | first | 1,000 | 0.0029, 0.0068 | 0.0019 | Passed |
| D: shifts 5 and 10; fossil sampling shared; sigma ~ Exp(10), no drift | first | 1,000 | 0.0002 (extinction, oldest interval), 0.18 | 0.0026 | Failed |
| D, new seeds | first | 907 (stopped) | 0.084, 0.12 | 0.0026 | Passed |
| A, new seeds | final | 1,000 | 0.051, 0.015 | 0.0022 | Passed |
| B, new seeds | final | 1,000 | 0.063, 0.12 | 0.0022 | Passed |
| C, new seeds | final | 1,000 | 0.0044, 0.056 | 0.0019 | Passed |
| **Repeat**, D, new seeds | final | 2,000 | 0.15, 0.091 | 0.0026 | Passed |

In run D one quantity fell below the threshold, with no shape in its ranks. A repeat with new seeds found nothing in 907 replicates; it was stopped when the moves were changed for the mixing problem below. All four settings were then rerun with the final moves and new seeds, with 2,000 replicates for D, decided before seeing any result. All passed; the quantity that had failed has p 0.69. The diffusion parameters themselves were uniform in every run (final moves: p 0.035 to 0.98).

**Mixing.** With the first moves, sigma could stay near zero for a long stretch of a run (in one of the 60 fits below, for about a fifth of it). Two moves were added: they change sigma or the drift and rebuild the rates so that the standardized steps stay the same. On the 60 fits, the smallest effective sample size over 9 quantities (451 samples each) went from a median of 197 to 270 and from a worst case of 8 to 37; the lowest values left are root ages, not diffusion parameters.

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
- **Dates do not change.** Mean age error is 0.042 to 0.052 of the root age and 93 to 95% of the 95% intervals hold the true age, for all three fits.
- **Rate levels.** Every fit underestimates the rates in this study, extinction most. On constant-rate trees the constant-rate fit gives speciation 0.065 and extinction 0.023 on average, against a true 0.10 and 0.06 (as in test 4b); the diffusion fit gives 0.057 and 0.014. The 95% interval of an interval's rate holds the truth in 0.61 to 0.79 of cases for speciation and 0.50 to 0.82 for extinction with diffusion; with independent intervals it does in 0.91 to 1.00, but those intervals are close to the prior (95% widths of 2.7 to 4.7 log units, against 1.1 to 1.4 for speciation with diffusion). Simulation-based calibration, where the true values come from the prior, is the test of calibration; this study uses one fixed set of true values.
- **Sigma.** The median estimate of sigma was 0.043 to 0.072 for speciation and 0.058 to 0.066 for extinction, in every scenario, including constant rates: on trees of this size sigma stays near what the prior allows, and it is highest with the sharp shift.

![Rate diffusion through time, recovery](validation/rate_diffusion_recovery.png)

Mean over the trees of the posterior median rate in each 10-Myr interval. Black: the true rate. Orange: independent intervals. Blue: diffusion through time. Grey dashes: constant rates. Green: Tapestree on fFBD's dated trees, on three data sets of each of two scenarios (below).

**Model choice by marginal likelihood.** The three rate models were compared on each of the 60 trees by stepping-stone sampling with the powers on the FBD density (`--ss 100 --ss-power fbd --ss-gens 500000`), with two seeds; the model with the highest mean of the two seeds is picked. Per-tree values: `validation/rate_diffusion_model_choice.tsv`.

| True scenario | Constant picked | Independent intervals picked | Diffusion picked | Median log Bayes factor, diffusion against independent | Diffusion against constant | Both seeds pick the same model |
|---|---|---|---|---|---|---|
| Constant rates | 12 | 1 | 2 | +3.5 | -0.7 | 11 of 15 |
| Speciation falls | 1 | 0 | 14 | +4.5 | +1.5 | 9 of 15 |
| Extinction rises | 8 | 2 | 5 | +2.8 | -0.7 | 8 of 15 |
| One sharp shift | 2 | 5 | 8 | +1.7 | +11.9 | 14 of 15 |

- **Diffusion against independent intervals.** Diffusion had the higher marginal likelihood on 52 of 60 trees. Independent intervals won mainly with one sharp shift on large trees (4 of the 5 trees above 360 living species), where a jump is not a gradual change.
- **Diffusion against constant rates.** Constant rates were picked on 12 of 15 constant-rate trees, by a small margin (median 0.7 log units): with sigma near zero, diffusion is nearly the constant model. Diffusion was picked on 14 of 15 trees where speciation falls.
- **Noise.** The two seeds picked the same model on 42 of 60 trees. The largest difference between seeds had a median of 1.3 log units on the 35 trees of up to 150 living species (largest 5.7), and of 7.9 on the 25 larger trees (largest 67). 100 powers are too few for trees of several hundred species (README, Choosing the rate model), so the picks on the large trees are weak evidence.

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

**Limits of test 8a.** The shift times are fixed; diffusion with estimated shift times is not implemented. All lineages share the rates at any one time. The recovery study has 15 trees per scenario and one fixed set of true values per scenario. Tapestree was run far shorter than in its paper and was not validated here.

### 8b. The trees of Quintero et al. (2025) (speciation trends mostly agree; extinction trends do not)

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
- **Extinction.** fFBD's change excludes zero in 7 groups, all rises, and the paper's change is positive in all 7. In the other 14 groups fFBD's 95% interval is 1.3 to 5.2 log units wide and its median does not follow the paper. The paper has extinction rising in 18 of the 21 groups. This matches test 8a, where true rises in extinction were not detected.
- **Rate levels.** fFBD's present-day rates rank the groups as the paper's do (0.86) but are higher, most in groups with many fossils and few living species (tuataras, elephants, crocodiles, horses). The paper's model also takes extra fossil occurrences per geological epoch, which fFBD did not get, and it has one fossil sampling rate per epoch where fFBD has one per interval.
- **First tree only.** With the first tree of each group alone the result is the same: 14 and 12 of 21, correlations 0.64 and 0.14.

![Change in fFBD against change in the paper](validation/rate_diffusion_vs_paper.png)

Each point is a group. Horizontal: the change in the paper. Vertical: the change in fFBD, with its 95% interval. Filled points: fFBD's interval excludes zero.

![Speciation through time, fFBD and the paper](validation/rate_diffusion_vs_paper_speciation.png)

![Extinction through time, fFBD and the paper](validation/rate_diffusion_vs_paper_extinction.png)

Rates through time in each group. Line and band: fFBD's median and 95% interval in each of the 10 intervals, all trees pooled; the time axis uses the mean root age of the trees. Circles: the paper's average over lineages, read by eye at three times.

**Limits of this test.**

- **Read by eye.** The paper's values come from its figures, at three times, and are approximate. Its own program was not rerun at full length here (5.5 million iterations per tree in the paper).
- **Not the truth.** The paper's rates are estimates. This test shows agreement between two methods on the same trees, not which is right.
- **Different models.** Per-lineage rates, fossil sampling per geological epoch and extra fossil occurrences in the paper; clade-wide rates per interval and fossil sampling per interval in fFBD.
- **Fixed trees.** fFBD did not date these trees; the test is of the rate model only.
