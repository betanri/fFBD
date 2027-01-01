# Validation of fFBD: details

This file holds the settings and numbers behind the [README Validation section](README.md#validation-how-ffbd-was-tested), which gives the plain-language questions, the approach and the references. Tests are numbered the same way in both. "RevBayes" means RevBayes 1.3.2 and "MrBayes" means MrBayes 3.2.7. Result files and figures are in `validation/` and the scripts are in `scripts/`. What rate diffusion says about the rise and fall of clades (trends in speciation, extinction and diversity on the dated tree) is a comparative analysis, not dating, and is tested in [RISE_AND_FALL.md](RISE_AND_FALL.md).

**Modes.** In tests 1 to 9 "fFBD" means **clade dating (CD-fFBD)**, unless a check names tip dating: every fossil is assigned to a clade by its taxonomy, and the program samples where in that clade it attaches. Test 10 is **tip dating (TD-fFBD)**: a matrix of morphological characters places the fossils. **Node calibration**, which many papers call node dating, is what the other methods do: only the oldest fossil of each node is kept, as a minimum age for that node.

**Data labels.** fFBD's data are a phylogram estimated from the DNA: branch lengths of the fixed living-species tree, in substitutions per site, with standard errors from bootstrapping the alignment. The dating works from these numbers, not from the alignment's sites.

- **No data**: fossils and priors only.
- **Phylogram**: branch lengths and standard errors, estimated from DNA or simulated.
- **DNA**: the full alignment, analyzed by RevBayes or MrBayes as the reference, while fFBD gets a phylogram estimated from the same DNA.

**Data sets.**

- **Bears**: 8 living and 14 fossil bears, the RevBayes FBD tutorial data (after Heath et al. 2014).
- **Published data sets**: alignments, trees and fossils of published FBD analyses, listed under [test 4a](#4a-ffbd-against-full-dna-fbd-on-published-data-sets). A result is reported only when the DNA chains of a run agree.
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
    - [2f. Time-scale moves (passed)](#2f-time-scale-moves-passed)
    - [2g. Node-pair move (passed)](#2g-node-pair-move-passed)
- [3. Independent program agrees](#3-independent-program-agrees)
    - [3a. fFBD, MrBayes and RevBayes on the same prior](#3a-ffbd-mrbayes-and-revbayes-on-the-same-prior)
    - [3b. fFBD and RevBayes with one age per fossil](#3b-ffbd-and-revbayes-with-one-age-per-fossil)
    - [3c. Tests 3a and 3b again, with the time-scale moves](#3c-tests-3a-and-3b-again-with-the-time-scale-moves)
- [4. Shortcut = DNA](#4-shortcut--dna)
    - [4a. fFBD against full-DNA FBD on published data sets](#4a-ffbd-against-full-dna-fbd-on-published-data-sets)
    - [4b. Simulation study at realistic size](#4b-simulation-study-at-realistic-size)
    - [4c. fFBD against the published ages](#4c-ffbd-against-the-published-ages)
- [5. fFBD against phylogram-based node calibration](#5-ffbd-against-phylogram-based-node-calibration)
    - [5a. Ten node calibrations per tree](#5a-ten-node-calibrations-per-tree)
    - [5b. Simulated fossil records](#5b-simulated-fossil-records)
    - [5c. The same nodes: error against fossils per node](#5c-the-same-nodes-error-against-fossils-per-node)
    - [5d. Clock models: no method was told the true rate model](#5d-clock-models-no-method-was-told-the-true-rate-model)
    - [5e. fFBD run checks](#5e-ffbd-run-checks)
    - [5f. Node-calibration failures and how they were repaired](#5f-node-calibration-failures-and-how-they-were-repaired)
    - [5g. Harder rate models](#5g-harder-rate-models)
    - [5h. Poor fossils: minimum ages much younger than their nodes](#5h-poor-fossils-minimum-ages-much-younger-than-their-nodes)
    - [Tests 5c, 5g and 5h in one figure](#tests-5c-5g-and-5h-in-one-figure)
    - [Limits of test 5](#limits-of-test-5)
- [6. fFBD against Bayesian node calibration from the DNA](#6-ffbd-against-bayesian-node-calibration-from-the-dna)
    - [6a. Simulated DNA: MCMCtree and MrBayes from the alignment, fFBD from the phylogram](#6a-simulated-dna-mcmctree-and-mrbayes-from-the-alignment-ffbd-from-the-phylogram)
    - [Test 6a in one figure](#test-6a-in-one-figure)
    - [Test 6a by node age](#test-6a-by-node-age)
    - [Limits of test 6](#limits-of-test-6)
    - [6b. UFBD (all 80 data sets)](#6b-ufbd-all-80-data-sets)
- [7. What matters more than the shortcut](#7-what-matters-more-than-the-shortcut)
    - [7a. 1,000 genes in fFBD against 23 genes in full-DNA FBD, with known true ages](#7a-1000-genes-in-ffbd-against-23-genes-in-full-dna-fbd-with-known-true-ages)
    - [7b. The same data under another clock](#7b-the-same-data-under-another-clock)
    - [7c. Clock models by marginal likelihood](#7c-clock-models-by-marginal-likelihood)
    - [7d. Sampling fraction](#7d-sampling-fraction)
    - [7e. Few against many genes, with known true ages](#7e-few-against-many-genes-with-known-true-ages)
    - [7f. Partitioned branch lengths, with known true ages](#7f-partitioned-branch-lengths-with-known-true-ages)
- [8. Large trees](#8-large-trees)
    - [8a. Convergence (passed)](#8a-convergence-passed)
    - [8b. Crown, stem and daughter-stem rules (passed)](#8b-crown-stem-and-daughter-stem-rules-passed)
    - [8c. Speed](#8c-speed)
    - [8d. Automatic starting tree (passed)](#8d-automatic-starting-tree-passed)
    - [8e. Clades of fossils only (passed)](#8e-clades-of-fossils-only-passed)
    - [8f. Few, wide calibrations: chains that stay at their start (`--timescale-move`)](#8f-few-wide-calibrations-chains-that-stay-at-their-start---timescale-move)
- [9. Rate diffusion: dates and fossil placement](#9-rate-diffusion-dates-and-fossil-placement)
    - [9a. Calibration and code checks (passed)](#9a-calibration-and-code-checks-passed)
    - [9b. Dates and fossil placement on 60 simulated trees (no change)](#9b-dates-and-fossil-placement-on-60-simulated-trees-no-change)
    - [9c. Choosing diffusion by marginal likelihood](#9c-choosing-diffusion-by-marginal-likelihood)
- [10. Tip dating against full total-evidence FBD](#10-tip-dating-against-full-total-evidence-fbd)
    - [10.0. The default: fossils move on the fixed tree of living species](#100-the-default-fossils-move-on-the-fixed-tree-of-living-species)
    - [10a. Bears: fFBD against RevBayes on the same matrix and model](#10a-bears-ffbd-against-revbayes-on-the-same-matrix-and-model)
    - [10b. Simulated data sets with known true ages (placed fossils)](#10b-simulated-data-sets-with-known-true-ages-placed-fossils)
    - [10c. Tetraodontiformes: published data against published ages](#10c-tetraodontiformes-published-data-against-published-ages)
    - [10d. The same matrix, reduced, against RevBayes](#10d-the-same-matrix-reduced-against-revbayes)
    - [10e. Acanthuriformes: published data on a DNA-only tree, against the published MrBayes analysis](#10e-acanthuriformes-published-data-on-a-dna-only-tree-against-the-published-mrbayes-analysis)
    - [10f. TD-fFBD against RevBayes on the same inputs: ages and fossil placements (December 2026)](#10f-td-ffbd-against-revbayes-on-the-same-inputs-ages-and-fossil-placements-december-2026)
    - [10g. Deep root attraction: a character rate that changes through time](#10g-deep-root-attraction-a-character-rate-that-changes-through-time)
    - [Test 10 in one figure](#test-10-in-one-figure)
    - [Limits of test 10](#limits-of-test-10)

## Summary

| Question | # | Test | Data | Result |
|---|---|---|---|---|
| 1. Right probabilities | 1 | Every probability term against RevBayes, on fixed trees | Phylogram | Passed: difference at most 2e-9 |
| | 1b | Rate shifts (skyline FBD): density against RevBayes; simulation-based calibration | No data and phylogram | Passed: difference at most 8e-12 |
| | 1c | Estimated shift times: exact numerical integration; fixed shifts against RevBayes | No data | Passed: marginal likelihood within 0.01 of exact |
| 2. Finds the known truth | 2a | Simulation-based calibration, small trees | No data and simulated phylogram | Passed |
| | 2b | Simulation-based calibration, 2 to 8,056 living species | Simulated phylogram | Passed |
| | 2c | Exact 3-species prior | No data | Passed |
| | 2d | Estimated shift times: simulation-based calibration; number of shifts by marginal likelihood | No data and simulated phylogram | Passed; 0 or 1 shift recovered on 30 and 27 of 30 trees |
| | 2e | Heated chains (Metropolis-coupled MCMC): simulation-based calibration; heated against plain chains | Simulated phylogram | Passed on a larger repeat; no difference from plain chains |
| | 2f | Time-scale moves (`--timescale-move`, off by default): default output unchanged; simulation-based calibration, every clock; exact 3-species prior | No data and simulated phylogram | Passed; default runs byte-identical to a build without the moves |
| | 2g | Node-pair move (`--pair-move`, off by default): default output unchanged; cache check after every proposal; same posterior with and without the move | No data and simulated DNA + morphology | Passed; node ages within 2.4% of their 95% interval width |
| 3. Independent program agrees | 3a | fFBD, MrBayes and RevBayes on the same fixed-rate prior | No data | Bears: fFBD matches MrBayes once MrBayes's move `ExtSprClock` is off; RevBayes and default MrBayes are biased. Vipers: MrBayes's two runs disagree with each other, so no verdict |
| | 3b | fFBD and RevBayes with one age per fossil | No data | fFBD matches the exact answer in 7 small cases; RevBayes does too, but only without its move `mvNNI`. Vipers: fFBD and RevBayes agree (node ages RMS z 1.01; 23.09 sampled ancestors in both). Cetaceans with one fossil per age (54 fossils): agree (node ages RMS z 0.96; fossil placements 0.006 apart; 40.19 and 40.20 sampled ancestors) |
| | 3c | Tests 3a and 3b again with `--timescale-move`, every clock | No data | Passed on the 7 exact cases (140 quantities, largest z 2.9) and on the vipers and cetaceans (largest z 3.8 of 5,070 quantities) |
| 4. Shortcut = DNA | 4a | fFBD against RevBayes full-DNA FBD on published data sets | DNA vs phylogram | Bears and vipers (one model, 13 partitions): median node within 2.1% of full-DNA FBD, every fFBD median inside the DNA 95% interval; cetaceans against the published BEAST2 ages |
| | 4b | Simulation study, 100 trees of 30 to 120 tips | Phylogram from simulated DNA | Near 95% coverage |
| | 4c | fFBD against the published ages of the same data sets | Phylogram | Vipers: median node 8.5% younger than published; cetaceans in 4a |
| 5. Better than phylogram-based node calibration | 5a | fFBD and 7 node-calibration methods, 10 calibrations per tree | Simulated phylogram | fFBD lowest mean error (0.031 and 0.042, against 0.040 and 0.060) |
| | 5b | The same, with simulated fossil records: sparse or dense fossils, 100, 50 or 25% of the species | Simulated phylogram | fFBD lowest in every set; best in 24 to 39 of 40 data sets |
| | 5c | The six sets of 5b scored on the same nodes | Simulated phylogram | More fossils cut fFBD's error by a third to a half and do not help node calibration; fFBD's lead is 1.5 to 3.5 times |
| | 5d | Clock chosen by fFBD against the simulated rate model | Simulated phylogram | Autocorrelated clock chosen in 111 of 120 autocorrelated data sets |
| | 5e | fFBD interval coverage and run time | Simulated phylogram | 95% intervals hold the true age at 87 to 91% of nodes |
| | 5f | Node-calibration failures and repairs | Simulated phylogram | treePL repaired in 130 of 480 data sets, chronos in 17, MD-Cat in 18 |
| | 5g | The fossil records of 5b on 11 harder rate models | Simulated phylogram, 4 models from simulated DNA | fFBD lowest: 0.061 and 0.037, against 0.085 and 0.070 for MD-Cat |
| | 5h | Poor fossils: the 10 minimum ages of 5a moved to 30 to 60% of the true age | Simulated phylogram | Root interval as in 5a: fFBD lowest at every level (0.025 to 0.029, against 0.035 to 0.037). Root minimum made poor too: fFBD lowest only at 60% |
| 6. Better than node calibration from the DNA | 6a | MCMCtree and MrBayes from the alignment against fFBD from the phylogram | Simulated DNA | fFBD lowest: 0.032 and 0.022, against 0.036 and 0.030 for the best MCMCtree or MrBayes setting (node minimums of at least 1 Ma) |
| | 6b | UFBD against fFBD on the same data | Simulated DNA | All 80 data sets: fFBD lowest. With UFBD's fossil rule, 3.69 and 4.25 Myr against 4.36 and 5.43 for UFBD's lognormal clock (its better one on average); with its own rule, 2.23 and 3.47 |
| 7. What matters more | 7a | fFBD on 1,000 genes against full-DNA FBD on 23 genes, known true ages | Simulated DNA vs phylograms | 26 trees: RevBayes on 23 genes 0.21 Myr more accurate than fFBD on 1,000 genes (se 0.13); a tie on the 18 trees where its chains agree (-0.06 Myr, se 0.05); exact branch lengths do no better |
| | 7b | The same data under another clock | Phylogram | The clock can move the root by up to 30 Myr (vipers); on the cetaceans relaxed clocks agree, a strict clock is 11 Myr older |
| | 7c | Clock models by marginal likelihood (`ffbd --ss`): checks of the code; fit on real data | Phylogram | Checks passed; on the bears three clocks tie; vipers: autocorrelated; cetaceans: gamma and exponential tie |
| | 7d | Sampling fraction (rho) | Phylogram | Vipers: at most 4.5% younger at rho 1 |
| | 7e | Few against many genes, known true ages | Phylograms from simulated DNA | 1,000 genes more accurate than 23 (63% of nodes closer); the gain nearly vanishes with partitioned branch lengths |
| | 7f | Partitioned branch lengths, known true ages | Phylograms from simulated DNA | One model makes young nodes too old; gene x codon (or ModelFinder) partitions remove most of it |
| 8. Large trees | 8a | Convergence on simulated trees of 1,153 and 2,478 living species | Simulated phylogram | Passed: two chains from different starts agree (0.8% at the median) |
| | 8b | Crown, stem and daughter-stem rules | Phylogram | Passed |
| | 8c | Speed on the same trees | Simulated phylogram | 7.0 and 6.8 million proposals per second on a laptop core; 2 to 8 times faster than UFBD per data set with a quarter of the cores; on the same nodes, 12 to 48 times faster per run, 3 to 19 times scaled to UFBD's convergence rule |
| | 8d | Automatic starting tree | Simulated phylogram | Passed: valid on both trees; same answer as from the true tree |
| | 8e | Clades of fossils only (`regraft_clade`) | No data and simulated phylogram | Passed: simulation-based calibration in 3 settings; the clade moves between branches; same answer from different starts |
| | 8f | 150 species, few wide calibrations, chains started young and old | Simulated phylogram | Without `--timescale-move` chains stay at their start; with it they agree (root ESS 623 to 642) |
| 9. Rate diffusion: dates and placement | 9a | Calibration: simulation-based calibration in 4 settings; code checks | No data and simulated phylogram | Passed |
| | 9b | Dates and fossil placement under constant rates, independent intervals and diffusion, 60 simulated trees | Simulated phylogram | Same age error, coverage and placement accuracy for the three rate models |
| | 9c | Choosing diffusion by marginal likelihood, 60 simulated trees | Simulated phylogram | Diffusion picked on 14 of 15 trees where speciation falls; constant rates on 12 of 15 constant-rate trees |
| 10. Tip dating (TD-fFBD) | 10a | Bears: TD-fFBD against RevBayes total-evidence FBD, same combined matrix and model | DNA + morphology vs two phylograms | Fossils fixed at their placements in the combined ML tree (RevBayes moves them): living-clade ages 0.57 Ma from RevBayes on average; 7 of 7 RevBayes medians inside TD-fFBD's 95% HPD |
| | 10.0 | 10 simulated data sets, known true ages, fossils moving; checks against exact values | Simulated DNA + morphology | TD-fFBD 96.8% coverage, mean error 0.92 Ma; RevBayes 97.1%, 0.92 Ma; medians 0.06 Ma apart; same most probable fossil placement for 144 of 147 fossils |
| | 10b | The same sets, fossils placed at their true placements | Simulated DNA + morphology vs two phylograms | 91% coverage with the profile curves, 97.5% with the exact likelihood |
| | 10c | Tetraodontiformes (Bannikov et al. 2017 matrix) against the published ages of Troyer et al. 2022 | Published DNA + morphology | Default: 19 of 37 fossils in Troyer's most probable placement; intervals overlap for 70 of 88 clades, crown 95 Ma against 104. Fossils held at the published placements: 81 of 88 clades, crown 101 Ma. |
| | 10d | The same matrix, reduced, against RevBayes total-evidence FBD | DNA + morphology | Same best placement for 34 of 37 fossils; ages 1.20 Ma apart (tied fossil ages; repeated in 10f) |
| | 10e | Acanthuriformes (Santaquiteria et al. 2026) against the published MrBayes analysis | Published DNA + morphology | 28 of 32 fossils in MrBayes's most probable placement; intervals overlap for all 79 clades, 1.0 Ma younger on average |
| | 10f | TD-fFBD against RevBayes on the same inputs, ages and fossil placements, rising difficulty | Simulated and published | Clade ages 0.12 Ma apart and same best placement for 95% of fossils on 112 simulated sets (0.07 Ma and 98% where RevBayes converged); equal accuracy against the truth, ages and fossil placements |
| | 10g | Deep root attraction: early burst of character change, one mean rate against `--morph-time`, 12 trees x 4 rate histories | Simulated DNA + morphology | Mean absolute root error 15-21% with one mean rate, 6-7% with one shift; true fossil placement 0.77-0.80 and 0.79-0.80 |

## 1. Right probabilities

### Test 1. Probabilities on fixed trees (passed)

*Data: phylogram.* For fixed trees and parameter values, every term was compared with RevBayes: FBD density, root prior, rate priors, data terms and fossil windows (`scripts/density_check.py`; `validation/density_check_bears.txt`). With rate shifts, test 1b compares the FBD density on 740 more states.

| Data set | States compared | Largest difference in the total |
|---|---|---|
| Bears | 17 of 18 | 2.0e-9 |

RevBayes refused to build one bear state, because its origin was below a fossil's window maximum. That is a check at model construction, not a difference in density.

**Soft-bound root prior.** fFBD weights the two tails of the soft-bound root prior by 1 - p. RevBayes 1.3.2 `SoftBoundUniformNormalDistribution` weights them by 1 - p/2; that density does not integrate to 1: for p = 0.95 it puts 36% of the prior outside the bounds after normalizing, instead of 5%. So fFBD's root prior differs from RevBayes by the constant ln((1 - p)/(1 - p/2)) whenever the root lies outside the bounds; it is identical inside the bounds and for normal and uniform priors. Checks:
- The density integrates to 1.00003 on a 0.001 Myr grid, with 0.0500 of its mass outside the bounds (p = 0.95, sd 2.5, bounds 420.7-444.9).
- On a run with soft bounds 30-40 Ma, sd 2 and p 0.9 (example tree, no data, FBD density off), the odds of a root above 40 Ma against inside are 5.54 times lower than with tails weighted by 1 - p/2; 1 - p/2 over 1 - p predicts 5.50.
- `make test` passes.

### Test 1b. Rate shifts, skyline FBD (passed)

*Data: no data and phylogram.* With `rate_shifts`, lambda, mu and psi are piecewise-constant between fixed times (README, The skyline model). Results: `validation/skyline_checks.txt`; scripts `sky_density_check.py`, `sbc_sky.py`.

| Check | Result |
|---|---|
| No shifts: same output as the constant-rate model | 18 of 18 `.log`/`.trees` files byte-identical (examples and bears, six option sets, 3 million proposals); `make test` passes |
| FBD density against RevBayes 1.3.2 `dnBDSTP(timeline=...)` | 740 states, 1 to 3 shifts, both conditionings, 7 to 152 tips: largest difference 7.8e-12 |
| Equal rates in every interval | equals the constant-rate density |
| Cache check (`--check-every-step`) | no error in 135 runs on the examples and 15 on a simulated tree of 1,153 living species, all five clocks |
| Prior recovery | with the FBD density switched off, every interval's rates recover Exp(10) (KS tests, smallest p 0.021 of 26) |
| Simulation-based calibration, 2 shifts | ranks uniform in 4 settings, 1,600 replicates (smallest p 0.0045, Bonferroni threshold 0.0029) |
| Speed, 1,153 species (simulated tree of test 8a) | 0.14 s per million proposals without shifts; 0.20 with 2 shifts, 0.23 with 3 |

Differences from RevBayes that remain, and why:
- RevBayes adds a constant from an approximation of ln N! (-4.7e-8 at 7 tips); it was removed before comparing.
- When a node or fossil age equals a shift time exactly, RevBayes can differ slightly; an independent 50-digit evaluation agrees with fFBD there.

### Test 1c. Estimated shift times and the FBD-power stepping-stone (passed)

*Data: no data.* With `--rate-shifts free:K` or `lo:hi` windows the shift times are parameters (README, The skyline model); `--ss-power fbd` puts the stepping-stone powers on the FBD density to compare rate models. Results: `validation/skyline_estimated_checks.txt`; scripts `est_grid_check.py`, `est_rb_check.py`.

| Check | Result |
|---|---|
| Without the option: same output as a build without it | 24 run settings (3 examples; default, burn-in, no data, gam, acln, control, fixed shifts) byte-identical, plus checkpoint and stepping-stone files; 120 `ffbd_sim` runs identical |
| Cache check (`--check-every-step`) | no error in 60 runs: 3 examples, 5 clocks, `free:1`, `free:2`, windows, windows with a fixed time |
| Restart from a checkpoint | byte-identical to an uninterrupted run |
| Prior recovery | with the FBD density switched off, shift times follow their prior (order statistics of uniforms; KS p 0.07 to 0.74) and rates Exp(10) |
| Exact integration, one time | bears tree and rates fixed, one time in a 3-10 Ma window: posterior against a 1,400-cell grid, KS p 0.74; marginal likelihood -186.577 and -186.572 against exact -186.576 |
| Exact integration, two free times | `free:2` on [0, 33.9]: marginal likelihood -188.950 and -188.942 against -188.944 on a 0.01 Myr grid (5.7 million cells); posterior against the grid, KS p 0.37 (first time) and 0.06 (second) |
| Moves `shift_data`, `shift_relocate` | cache check in 105 runs; prior recovered by each move alone (KS p 0.17 to 0.95); one time: KS p 0.43, marginal likelihood within 0.004 of exact; two times: within 0.01, posterior against the grid KS p 0.32 and 0.25 (20,000 samples); runs without estimated shifts byte-identical to a build without these moves |
| Fixed shifts against RevBayes | bears tree fixed, rates free: posterior means of all 9 rates agree (within 1.9 Monte Carlo standard errors); marginal likelihood -201.050 / -201.035 against RevBayes -201.048 / -201.092 |

Notes:
- The FBD density jumps where a shift time crosses a node or fossil age, because the event then falls in the other interval, so the grid has to be fine: on a 0.1 Myr grid the two-time posterior seemed off (KS p < 0.001); on the 0.01 Myr grid it agrees. The grid is computed with the test option `--eval-shifts FILE`, which prints the FBD density of the start tree and rates for each line of shift times.
- The grid KS test interpolates the grid CDF inside each 0.01 Myr cell.
- RevBayes 1.3.2 cannot check estimated shift times. With a stochastic timeline (`t ~ dnUniform(...)`, `timeline := v(t, ...)`), dnBDSTP gives the right value after `setValue`, but during MCMC it is not recomputed when the time moves: the likelihood stays at its start value in every sample, so the time samples its prior (KS p 8e-112 against the exact posterior). Exact integration replaces RevBayes for these checks.

## 2. Finds the known truth

### 2a. Simulation-based calibration, small trees (passed)

*Data: no data, and simulated phylograms.* Data sets were simulated exactly from the model with known true values, using `ffbd_sim` (separate code from the sampler; `scripts/sbc.py`). If the sampler is correct, the rank of each true value among the posterior samples is uniform. There were 500 replicates per setting. 13 parameters (14 with origin conditioning) were tested by chi-square and Kolmogorov-Smirnov tests, with a Bonferroni threshold of 0.0038 (0.0036).

| Setting | Smallest p-value | Result |
|---|---|---|
| Root-conditioned, with data | 0.014 | Passed |
| Root-conditioned, no data | 0.050 | Passed |
| Origin-conditioned, with data | 0.014 | Passed |

A run restarted from a checkpoint gives byte-identical output.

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

**Simulation-based calibration.** `ffbd_sim` draws the shift times from their prior inside its rejection loop, jointly with the rates (`sbc_sky.py --shifts free:K:lo:hi` or windows). 1,000 replicates per setting, 17 to 21 quantities including the shift times, chi-square and KS tests; Bonferroni threshold 0.05 divided by the number of quantities (0.0024 to 0.0029). The two tables below use the move `shift_time` only; the results with all three shift-time moves, the default, follow them.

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

**With all three shift-time moves** (`shift_time`, `shift_data`, `shift_relocate`, the default; README, The skyline model) all six SBC settings were run with 1,000 more replicates each: smallest p-values 0.010 to 0.069 (chi-square or KS), shift times p 0.015 to 0.98; all passed. The recovery study was run on 90 more trees: no shift picked on 30 of 30, one shift on 27 of 30 (two on 3) with the true time inside the 95% interval on 26 of 30, and for two true shifts one 15, none 11, two 4. Details: `validation/shift_moves_heated_checks.txt`. The four misses of the shift time all fell on the older side (lower bounds 51 to 55 Ma); this study simulates with fixed parameters and a tree-size filter, so unlike SBC it does not have to give exactly 95%.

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

### 2f. Time-scale moves (passed)

*Data: no data, and simulated phylograms.* `--timescale-move` adds two moves that change the time scale of the tree (README, Time-scale moves). They are **off by default**. They change how the chain moves, not the density it samples, so test 1 (probabilities on fixed trees) does not apply to them and still holds. Results: `validation/timescale_default_unchanged.txt`, `timescale_sbc.txt`, `timescale_analytic_check.txt`.

**Why they are needed.** When few, wide calibrations hold the time scale, the posterior is long and thin along one direction: all node ages larger by a factor c and all rates smaller by c leave every rate x time, and so the phylogram terms, unchanged. Moves that change one node or one rate at a time cannot follow that direction, and chains stay near their starting ages (test 8f).

**The moves.** Each draws u ~ Uniform(0, 1) and c = exp(w (u - 1/2)), w tuned during burn-in (target acceptance 0.3).

- `timescale_tree` (weight 5) changes the unit of time of the whole model:
    - every free node age a -> c a: each internal node except the parent of a sampled ancestor (which sits at the fossil's age), and the origin in origin conditioning;
    - every branch rate r -> r / c (all K branches) and the mean rate m -> m / c;
    - speciation, extinction and fossil sampling -> / c, in the constant-rate model only (not with rate shifts, whose times are fixed in Ma, and not with `--fix-fbd`);
    - the clock hyperparameter where the clock prior contains time: `igr` variance v -> c v, `acln` sigma -> sigma / sqrt(c), so that v / t and sigma^2 t keep their values. `exp`, `ln` and `gam` have no time in their rate prior and keep theirs.
    - Fossil ages, sampled-ancestor nodes and living tips (age 0) do not change. The move is off with `--fix-fbd`, which fixes the root.
- `timescale_clade` (weight 5) does the same inside one clade. It picks a node v of the living-species tree at random (not the root, under root conditioning). Every free node age at or below v -> c a, and the rate of every branch of the living-species tree inside the clade -> r / c. The branch above v keeps its rate x time: r -> r t_old / t_new, as in `node_slide_coupled`. The mean rate, the hyperparameter and the FBD rates do not change.
- Both reject the proposal if a node would fall below one of its children (so a fossil age is never crossed), if a node bound, the root (origin) prior support or the rate support [1e-100, 1e100] would be left. Every density is then recomputed in full.

**Hastings ratio.** For a fixed c the map x -> x' multiplies each changed variable by a power of c, and the reverse move is the same map with 1/c, which has the same proposal density because log c is symmetric about 0. The pair (x, log c) -> (x', -log c) is an involution, so the acceptance probability is min(1, [p(x') / p(x)] |J|), with J the Jacobian determinant of x -> x'. Each new value is the old one times a factor, so J is the product of the factors:

- `timescale_tree`: ln |J| = (n_A - K - 1 - n_F + h) ln c, where n_A is the number of node ages scaled (plus the origin), K + 1 the branch rates and the mean rate, n_F = 3 when speciation, extinction and fossil sampling are scaled (0 otherwise), and h = +1 for `igr`, -1/2 for `acln`, 0 for the other clocks.
- `timescale_clade`: ln |J| = (n_A - k) ln c + ln(t_old / t_new), where k is the number of branches inside the clade. The new rate of the branch above v also depends on the new age of v, but only through a factor that does not depend on the rate itself. Ordered with the ages first, the Jacobian matrix is block triangular, so its determinant is the product of the diagonal: c for each age, 1/c for each inner rate, t_old / t_new for the rate above v.

The validity checks are the same for x and x', so the move is reversible on the support. The tuning of w stops at the end of burn-in.

**Default output unchanged.** `scripts/default_unchanged.sh` ran a build without the time-scale moves and this build without the flag, with the same seeds: every clock, four example inputs, control mode, no data, `--fix-fbd`, estimated shift times, rate diffusion, heated chains, stepping-stone, and checkpoint and resume. Log, tree, stepping-stone and printed output were byte-identical in all 17 cases. So every other result in this file holds for a default run.

**Code checks.** Cache check after every proposal with the flag on: 4 example inputs (root and origin conditioning) x 5 clocks, control mode, `--fix-fbd`, no data, estimated shift times and heated chains; restart from a checkpoint byte-identical (`tests/run_tests.sh`, part 8).

**Exact 3-species prior (as test 2c).** The root is fixed here, so only `timescale_clade` runs (37.5% of its proposals accepted, 115 million proposals):

| Quantity | MCMC with the moves | Exact | z |
|---|---|---|---|
| Sampled-ancestor probability | 0.6901 | 0.6889 | +1.0 |
| Mean fossil age | 4.917 | 4.914 | +0.9 |
| Mean age of node n1 | 7.468 | 7.472 | -0.3 |
| Fossil on the stem of A + B | 0.4126 | 0.4117 | +0.8 |

**Simulation-based calibration (as test 2a).** `scripts/sbc.py --ffbd-extra "--clock C --timescale-move"`, 500 replicates per setting, 1 million proposals each, 14 quantities, Bonferroni threshold 0.0036:

| Setting | Smallest p, chi-square | Smallest p, KS | Result |
|---|---|---|---|
| No data, `exp` | 0.22 | 0.001 (fossil 3) | Passed (chi-square); fossil 3 as without the moves, below |
| No data, `ln` | 0.005 (node n1) | 0.039 | Passed |
| No data, `gam` | 0.057 | 0.001 (fossil 3) | Passed (chi-square); fossil 3, below |
| No data, `igr` | 0.021 | 0.028 | Passed |
| No data, `acln` | 0.031 | 0.005 (fossil 3) | Passed |
| No data, `acln`, origin conditioning | 0.025 | 0.032 | Passed |
| Simulated phylogram, `exp` | 0.041 | 0.030 | Passed |

**Fossil 3.** In three settings the KS test put the age of fossil 3 (window 8 to 18) at or below the threshold. Its ranks lean low (mean rank 0.457 on a 0 to 1 scale, instead of about 0.5). To check whether the moves cause this, the first setting was rerun on the same 500 simulated data sets (same seed) without the moves, and with each move alone:

| Run on the same 500 data sets | KS p, fossil 3 | Mean rank, fossil 3 | Largest shift of any quantity's mean rank against the run without the moves |
|---|---|---|---|
| Without the moves (default) | 0.004 | 0.460 | |
| Both moves | 0.001 | 0.457 | 1.6 standard errors (fossil 3, -0.003) |
| `timescale_tree` only | 0.001 | 0.459 | 1.8 standard errors (sampled ancestors) |
| `timescale_clade` only | 0.001 | 0.458 | 1.3 standard errors |

The default sampler gives the same lean on these data sets, and the moves shift no quantity's mean rank by more than 1.8 standard errors. So the lean does not come from the time-scale moves. The same quantity was also the lowest KS value in earlier tests (0.014 in test 2a with data, 0.007 in test 8e). It is left as an open check of the default sampler and of `ffbd_sim`.

### 2g. Node-pair move (passed)

*Data: no data, and simulated DNA and morphology (`examples/sim_tipdate_pieces.txt`).* `--pair-move` adds the move `node_pair_coupled` (README, Node-pair move). It is **off by default**, and it changes how the chain moves, not the density it samples, so test 1 does not apply to it and still holds. Results: `validation/pair_default_unchanged.txt`, `validation/pair_move_checks.txt`.

**The move.** Pick a node v of the living-species tree at random; p is its parent in that tree, and neither may be the root or the parent of a sampled ancestor. Draw u ~ Uniform(0, 1) and c = exp(w (u - 1/2)), w tuned during burn-in (target acceptance 0.3). Both ages a -> c a. For each living-species branch b at v or p (at most five), r_b -> r_b t_old / t_new, so that r_b t_b, and with it the phylogram term, stays the same. Fossil attachment points between v and p keep their ages. The proposal is rejected if v would fall below one of its children or rise above its parent in the full tree, if p would fall below one of its children or rise above its own parent, or if a node bound or the rate support [1e-100, 1e100] would be left. Weight: half the number of living-species internal nodes.

**Hastings ratio.** As for the time-scale moves (test 2f): the pair (x, log c) -> (x', -log c) is an involution, and each new value is the old one times a factor. With the ages first, the Jacobian matrix is block triangular, so ln |J| = 2 ln c + sum over the changed branches of ln(t_old / t_new). The validity checks are the same for x and x', so the move is reversible on the support.

**Default output unchanged.** `scripts/default_unchanged.sh` ran fFBD main and this build without the flag with the same seeds, in the 19 settings of test 2f plus checkpoint and resume: every output was byte-identical.

**Code checks.** Cache check after every proposal with the flag on: the bears data under every DNA clock, tip dating with moving fossils, one DNA rate per piece, `--morph-time shift`, heated chains; the move is accepted; restart from a checkpoint byte-identical (`tests/run_tests.sh`, part 11).

**Same posterior with and without the move.** `examples/sim_tipdate_pieces.txt` (24 living species, 15 fossils, tip dating, 4 heated copies), gamma clock, four chains of 2e7 proposals each way:

| Data | Node ages compared | Largest difference of the median, as a share of the 95% interval width | Mean difference |
|---|---|---|---|
| Simulated DNA and morphology | 23 | 0.015 | 0.005 |
| No data | 23 | 0.024 | 0.007 |

Root age, speciation, extinction and fossil sampling agree to the second decimal in both. The same data with one internal branch set to 2e-6 substitutions per site also gave the same ages of the two nodes at its ends with and without the move.

**Limits.** The simulation-based calibration of tests 2a and 2f uses trees of four living species, on which every pair of nodes includes the root, so the move is never proposed there; it is checked here by the cache check and the comparison above instead. In the short-branch example the posterior still kept the two nodes about 0.17 Ma apart, so both samplers mixed well; the example does not measure how much the move speeds up mixing.

## 3. Independent program agrees

### 3a. fFBD, MrBayes and RevBayes on the same prior

*Data: no data.* With every rate and the root age fixed and no sequence data, three programs given the same model must give the same node ages and the same number of sampled ancestors. Each program gets:

- the same fixed tree of living species (in MrBayes, one partial constraint per living-species node, with fossils free);
- the same clade constraints;
- uniform fossil age windows (MrBayes `calibrate`);
- the same **fixed** speciation, extinction, fossil sampling and root age.

**Bears (done, 12 December 2026).** 8 living bears and 14 fossils with the windows of the RevBayes FBD tutorial; speciation 0.1, extinction 0.05, fossil sampling 0.05, rho 1, root fixed at 45 Ma. MrBayes has no origin, so all three programs condition on the root, and two constraints (the panda side and the rest of the bears) keep every fossil below the root. Two chains per program; smallest node-age ESS 37,886. Each cell gives the root mean square of z over the quantities, then the largest |z|; with the same model the first should be near 1 and the second below about 3.

| Comparison | 6 node ages | 14 fossil ages | Sampled ancestors (number and each fossil) |
|---|---|---|---|
| fFBD vs MrBayes, `ExtSprClock` off | 1.71 (2.75) | 1.05 (1.77) | 0.94 (1.85) |
| fFBD vs MrBayes, default moves | 91.2 (106.9) | 76.5 (156.8) | 16.2 (32.2) |
| fFBD vs RevBayes 1.3.2 | 45.4 (100.2) | 7.3 (19.6) | 30.9 (94.4) |

The crown age of the bears (living ingroup) was 23.37 Ma in fFBD, 23.38 in MrBayes with `ExtSprClock` off, 20.96 in MrBayes with its default moves and 26.35 in RevBayes. In each program the two chains agree (|z| < 3), so these are biases, not poor mixing. Full table: `validation/test3a_bears.txt`.

**Which program is right: small cases with an exact answer.** Four cases of test 3b, with five living species and four or six fossils, each with one age or with a window. The exact answer comes from independent weighted draws of whole trees (`scripts/revbayes_moves/exact.cpp`; `scripts/test3/exact_win.cpp` for windows).

- fFBD matches it with windows: node ages RMS z 1.01 and 0.21, fossil ages 0.99 and 0.84 (`validation/test3a_windows_four.txt`, `..._six.txt`).
- MrBayes 3.2.7 with its default moves does not, even with one age per fossil: in case four, node AB 5.04 Ma against an exact 6.20 (z -71). With the move `ExtSprClock` switched off (`propset ExtSprClock(Tau,V)$prob=0`) it matches in all four cases, RMS z 0.81 to 1.07 (`validation/test3a_mrbayes_exact_cases.txt`). Without fossils the default moves are close to exact, so the fault needs fossils.
- RevBayes 1.3.2 with windows does not: in case `four_win`, node AB 7.23 Ma against 6.13, and 3.03 sampled ancestors against 2.70 (z 216). This is the move `mvCollapseExpandFossilBranch` (below).

So fFBD and MrBayes, written independently, give the same answer once MrBayes's `ExtSprClock` is off, and both match the exact answer. Every MrBayes run with fossils in this project uses `ExtSprClock` off, or is labelled as default MrBayes. Neither fault has yet been confirmed with the MrBayes or RevBayes developers.

**Published data sets.** The vipers (98 living species, 28 fossils with their published ranges) in the three programs, with speciation 0.095, extinction 0.011 and fossil sampling 0.02 (near the fFBD estimates), rho 0.81 and the root fixed at 60 Ma, the start of the fFBD input. MrBayes runs with `ExtSprClock` off. The cetaceans (448 fossils) are conditioned on the origin, which MrBayes 3.2.7 does not have, so they enter test 3b only. Inputs: `scripts/test3/build_set.py`.

| Data set | Node ages, fFBD vs MrBayes (`ExtSprClock` off) | Node ages, fFBD vs RevBayes | Mean sampled ancestors, fFBD / MrBayes / RevBayes |
|---|---|---|---|
| Bears | RMS z 1.71 | RMS z 45.4 | 10.20 / 10.19 / 10.60 |
| Vipers | RMS z 2.46 (largest 5.72); MrBayes's two runs disagree on 18 of 97 node ages, so no verdict | Not compared: two fossil ranges reach 0 Ma, and RevBayes keeps those fossils at age 0 | 22.96 / 22.93 / - |

**What is known so far.** With estimated rates and a phylogram, RevBayes 1.3.2 and fFBD do not give the same ages on the bears: the node-age medians differ by 9.0% at the median and 12.6% at most, against 1.2% between two RevBayes chains (`validation/bears_ffbd_vs_revbayes.txt`). Both programs assign the same probability to the same tree (test 1), so the difference comes from how one of them moves through trees.

**Explanation.** One cause is the RevBayes move `mvCollapseExpandFossilBranch` (`CollapseExpandFossilBranchProposal.cpp`, v1.3.2):

- When the move adds a sampled ancestor's branch, it draws the new age from above the maximum of the fossil's age window.
- The reverse move can start from attachments inside the window, and the forward move cannot reach those.
- So the move is not reversible for fossils with age ranges.

Two results support this:

1. The probabilities are identical (test 1).
2. fFBD recovers the truth in simulation (tests 2a to 2c).

Test 3a confirmed the first cause on the bears and on small cases with an exact answer. Test 3b shows whether RevBayes agrees once every fossil has one age. The full-DNA RevBayes runs of tests 4a and 7a give each fossil one age, which makes the move exact, and leave out `mvNNI`.

A second cause is the move `mvNNI`, which was also used in those runs (test 3b).

This has not yet been confirmed with the RevBayes developers. `ffbd --rb-sa-move` imitates that proposal, for testing only.

**BEAST2.** The sampled-ancestor package of BEAST2 (Gavryushkina et al. 2014) was not used. Its clade constraints count fossils as clade members, so it cannot hold the living-species tree fixed while fossils move within their clades.

### 3b. fFBD and RevBayes with one age per fossil

*Data: no data.* With one age per fossil, `mvCollapseExpandFossilBranch` is reversible, so the two programs should agree. (Removing the move is not an option: without it the sampled ancestors never change, see test 4a.)

**Small cases with an exact answer (passed by fFBD).** Seven cases have five living species, 1 to 6 fossils, and fixed rates and root age. The exact answer comes from independent weighted draws of whole trees (`scripts/revbayes_moves/exact.cpp`), with no MCMC and no code shared with either program. Each case gives four quantities: three node ages and the number of sampled ancestors.

| Program and moves | Cases | Largest z score against the exact answer | Node ABC, four fossils (exact 12.95 Ma) |
|---|---|---|---|
| fFBD | all 7 | 2.5 (28 comparisons) | 12.97 |
| RevBayes 1.3.2, without `mvNNI` | four and six fossils | 2.8 (24 comparisons) | 12.95 to 12.97 |
| RevBayes 1.3.2, every move | 1 or 2 fossils | 1.9 | - |
| RevBayes 1.3.2, with `mvNNI` | four and six fossils | 8.0: nodes AB and ABC too old in every run | 13.10 to 13.29 |

Full table: `validation/revbayes_moves_exact.txt`. To repeat it: `scripts/revbayes_moves/run.sh`.

**Explanation.** `mvNNI` swaps two subtrees and rescales their ages with `TreeUtilities::rescaleSubtree` (RevBayes 1.3.2). That function skips the parent of a sampled ancestor and every node below it, but the Hastings ratio of the move counts all the nodes of the subtree. It is the same fault as in `mvUpDownScale` on a tree (test 4a). It has no effect without sampled ancestors, and none could be seen with one or two fossils. `mvNarrow` and `mvFNPR`, which do not change ages, pass. This has not yet been confirmed with the RevBayes developers.

**Published data sets.** The vipers and the cetaceans, with every fossil at the midpoint of its range in both programs (and in MrBayes, with `ExtSprClock` off, for the vipers), and without `mvNNI` in RevBayes. Fixed rates as in test 3a; cetaceans: speciation 0.20, extinction 0.15, fossil sampling 0.26, rho 1, origin fixed at 61.33 Ma. Scoring: `scripts/test3/compare.py`.

- **Vipers: fFBD and RevBayes agree.** Node ages RMS z 1.01 (largest 3.28) over 97 nodes, a mean difference of +0.13%; fossil ages 1.03, sampled ancestors 0.97; 23.09 sampled ancestors in fFBD, RevBayes and MrBayes; crown Viperidae 40.87, 40.93 and 40.90 Ma. Both programs' chains agree (RevBayes ESS at least 3,956). MrBayes's two runs disagree on 11 of 97 node ages, so the fFBD-MrBayes comparison (RMS z 2.10) gives no verdict (`validation/test3b_vipers.txt`).
- **Cetaceans, one fossil per age: fFBD and RevBayes agree.** With all 448 fossils RevBayes takes about 55 s per generation, and 433 of the fossils share an age with another fossil, which distorts RevBayes (test 10f). The set is therefore pruned to one fossil per distinct age, chosen at random (54 fossils; `scripts/test3/prune_set.py`, seed 1; `validation/test3b_cetaceans_kept_fossils.tsv`), with the 48 clade constraints that keep at least two taxa, and one starting tree for both programs. RevBayes then takes 0.28 s per generation: 2 chains of 100,000 generations, 8 h each on one laptop core, smallest pooled ESS of a node age 1,103. Node ages RMS z 0.96 (largest 2.57) over 86 nodes; fossil ages 1.07 (largest 2.72) over 54 fossils; 40.19 sampled ancestors in fFBD and 40.20 in RevBayes; the probability that a fossil is a sampled ancestor RMS z 1.20 over the 45 fossils where it varies (largest difference 0.024). Fossil placements (the branch of the living tree each fossil joins): RMS z 0.81 over 125 placements, total variation distance per fossil 0.006 on average (largest 0.040), less than between the two RevBayes chains (0.016) (`scripts/test3/place_compare.py`; `validation/test3b_cetaceans.txt`).

### 3c. Tests 3a and 3b again, with the time-scale moves

*Data: no data.* Tests 3a and 3b repeated in fFBD with `--timescale-move` (test 2f) and each of the five clocks. With no data the clock cannot change the node ages, so every run must give the ages of tests 3a and 3b.

**Small cases (passed, 12 December 2026).** The 7 exact cases of test 3b (1 to 6 fossils) in fast mode with `--no-data`, `--fix-fbd` and `--timescale-move both`, under exp, ln, gam, igr and acln, 1e8 proposals each. Of 140 quantities (three node ages and the number of sampled ancestors, per case and clock), the root mean square of z against the exact answer was 0.95 and the largest |z| 2.9. Full table: `validation/test3c_exact_cases.txt`.

**Published data sets (passed).** The vipers of tests 3a and 3b and the cetaceans of test 3b, one chain per clock, compared with the fFBD chains of tests 3a and 3b. Every clock agrees: vipers with ranges RMS z 1.02 (largest 3.38; 3 of 760 quantities above 3), vipers with one age per fossil 0.91 (2.79; 0 of 685), cetaceans 0.80 (3.80; 6 of 3,625); sampled ancestors on the cetaceans 262.85 to 262.91 against 262.89 (`validation/test3c_published_sets.txt`).

## 4. Shortcut = DNA

### 4a. fFBD against full-DNA FBD on published data sets

*Data: DNA (RevBayes) against a phylogram from the same DNA (fFBD).*

- **Data.** Published FBD analyses whose fossils are placed by taxonomic constraints, with no morphological matrix. The alignments, trees and fossils are the authors' own.
- **Model.** For each data set, RevBayes 1.3.2 analyzes the alignment under the FBD process and fFBD analyzes the phylogram estimated from that same alignment (ML branch lengths on the fixed tree, 100 bootstrap standard errors).
- **Shared settings.** The same fixed tree of living species, fossils, age windows, clade constraints, sampling fraction, root or origin prior, rate priors and exponential clock. The only intended difference is the branch-length shortcut.
- **RevBayes script.** `scripts/dna_fbd.Rev`, run by `scripts/dna_fbd.sh`. It keeps `mvCollapseExpandFossilBranch`, which is exact when every fossil has one age, adds a local node-age move (`mvNodeTimeSlideBeta`), and samples branch lengths (rate x time) instead of rates: the same model with the exponential clock, with far better mixing.
- **Fossil ages.** One age per fossil in both programs, the midpoint of its range, because the RevBayes move that changes sampled ancestors is not reversible with age ranges (test 3a).
- **Moves.** Three choices are needed for RevBayes 1.3.2 to sample the right ages:
    - *`mvCollapseExpandFossilBranch` stays.* Without it the same fossils stay sampled ancestors for the whole run (9 of 19 in one simulated tree, against a mean of 13.6 in fFBD on the same data).
    - *No `mvUpDownScale` on the tree.* It skips the parent of every sampled ancestor and all nodes below it (`TreeUtilities::rescaleSubtree`), but its Hastings ratio counts all interior nodes, so it samples wrong ages.
    - *No `mvNNI`.* It has the same fault (test 3b): with it, the RevBayes ages of the 26 trees below, without DNA, are 5.7% older than those of fFBD on average.
    - *Check of the script (passed).* RevBayes and fFBD ran on the exact branch lengths of the 26 trees of test 7a, without DNA. Both give the same node ages: over 951 nodes the mean difference is -0.01%, the median absolute difference 0.9%, and the z scores have a root mean square of 1.04 (1 is expected from Monte Carlo error alone). The numbers of sampled ancestors also agree (root mean square 1.02 over 26 trees). Full table: `validation/revbayes_no_dna_check.txt`.
- **Substitution model.** The same on both sides. Coding genes are partitioned by gene and codon position, then merged by ModelFinder; each subset has its own GTR+G4 model and rate multiplier. The vipers are also run with one model for all sites, to see what the partition changes.
- **Scoring.** Two to four chains per program. Node-age medians and 95% intervals are compared node by node, next to the difference between the two DNA chains (`scripts/compare_dna_ffbd.py`). A DNA run counts only when its chains agree.

| Data set | Reference | Living species | Fossils | Sequence data | Full-DNA FBD | fFBD | Median difference | Chain noise |
|---|---|---|---|---|---|---|---|---|
| Bears | Heath et al. 2014 | 8 | 14 | cytochrome b | done | done | +2.1% (7 of 7 nodes inside the DNA 95% HPD) | 1.1% |
| Vipers, one model | Šmíd & Tolley 2019 | 98 | 28 | 13 markers, 10,418 sites | done (4 chains, 48 h each) | done | +1.3% (97 of 97) | 2.8% |
| Vipers, partitioned | the same | 98 | 28 | the same, 13 merged subsets | done (3 chains, 48 h each) | done | +0.1% (97 of 97) | 2.3% |
| Cetaceans | Barido-Sottani et al. 2019 | 87 | 448 occurrences | 15 genes, 16,175 sites | published BEAST2 ages (the reference) | done, strict clock | crown only, see below | not given |
| Pines | Saladin et al. 2017 | 115 | 14 or 21 | 8 plastid genes, 5,866 sites | not run | not run | | |
| New World monkeys | Silvestro et al. 2019 | 87 | 34 | 55 genes, 36,065 sites | not run | not run | | |
| Pufferfishes and allies | Arcila et al. 2015 | 95 | 36 | 16 loci | not run | not run | | |
| Ants | Economo et al. 2018 | 512 to 679 | about 510 | 11 nuclear loci | not run | not run | | |

Counts for the data sets not run are from the papers.

![fFBD against full-DNA FBD on published data](validation/ffbd_vs_dna_fbd_published.png)

*Test 4a, bears and vipers.* Node-age medians of fFBD (vertical) against full-DNA FBD in RevBayes (horizontal), with 95% HPD intervals; dashed line: equal ages. Both programs got the same tree, fossils, fossil ages, constraints, sampling fraction, priors and exponential clock. 25% burn-in per chain, chains pooled. "Median difference" is the median over nodes of (fFBD - DNA) / DNA; "chain noise" is the median difference between the DNA chains. Vipers with one model: 4 DNA chains, each stopped at the 48-hour limit of the cluster after 50,000 to 69,000 generations (RevBayes 1.3.2 cannot restart these runs from a checkpoint). Vipers partitioned: 3 DNA chains, each stopped at the 48-hour limit after 30,700 to 42,700 generations; they agree (largest spread of the chain means 0.25 posterior standard deviations), but the effective sample size is low (smallest per chain and node 23, median 112). Root ages: bears 20.2 Ma in both; vipers 42.1 (DNA) and 41.2 (fFBD); vipers partitioned 45.9 and 45.6. Node table: `validation/ffbd_vs_dna_fbd_published.tsv`.

**What partitioning changes (vipers).** Both programs change the ages in the same way when the alignment goes from one partition (one model for all sites) to 13 partitions by gene and codon position: the correlation of the changes over the 97 nodes is 0.98. Data: `validation/ffbd_vs_dna_fbd_published.tsv`.

| Node age (one partition) | Nodes | Median change, full-DNA FBD | Median change, fFBD |
|---|---|---|---|
| under 5 Ma | 33 | -16% | -19% |
| 5 to 10 Ma | 26 | -6% | -7% |
| over 10 Ma | 38 | +1% | +2% |

The true ages are not known, so this shows what partitioning changes, not which ages are right.

![Change in viper node ages from 1 to 13 partitions, in full-DNA FBD and in fFBD](validation/ffbd_vs_dna_partition_effect.png)

*Left and middle:* node ages of full-DNA FBD ("full-sequence FBD") against fFBD on the bears and on the vipers with 13 partitions. *Right:* change in each viper node age from 1 to 13 partitions; color is the node age.

**UFBD on the same data (14 December 2026).** UFBD 0.1.7 (full sequence likelihood) got the same tree, alignment, fossils, fossil ages, constraints, origin prior and sampling fraction, and the same prior on the mean rate as RevBayes and fFBD (exponential, mean 0.1). UFBD has no exponential clock, so it ran with its two relaxed clocks (ucln, gbm); 4 chains each, stopped by its own rule (R-hat 1.01, ESS 400), 10 to 13 minutes per run on the bears, 13.5 hours on the vipers. Bears and vipers (one model, ucln clock) met UFBD's stopping rule. Vipers gbm, vipers partitioned (both clocks) and cetaceans (both clocks) stopped at the cluster's 47.5-hour limit without meeting it (largest R-hat 1.02 to 1.82, smallest ESS 6 to 254, mostly in substitution parameters); their ages are not used.

| Bears, node age (Ma) | Full-DNA FBD | fFBD | UFBD ucln | UFBD gbm |
|---|---|---|---|---|
| Root | 20.2 | 20.2 | 26.1 | 24.4 |
| Tremarctos + Ursinae | 10.8 | 10.6 | 17.3 | 17.9 |
| Ursinae | 5.1 | 5.2 | 7.8 | 9.2 |
| *U. arctos* + *U. maritimus* | 0.95 | 0.99 | 1.22 | 2.14 |
| Median node vs full-DNA FBD | | +2.1% | +60% | +98% |
| Medians inside the DNA 95% HPD | | 7 of 7 | 5 of 7 | 3 of 7 |

UFBD dates the bears much older: it estimates a slower mean rate (0.012 against 0.019 substitutions per site per Myr). Because the clocks differ, this mixes the effect of the program with that of the clock model; fFBD and RevBayes share the clock and agree. Full table: `validation/ufbd_bears_published.tsv`.

Vipers, one model, UFBD ucln: median node +40% against full-DNA FBD (fFBD +1.3%), 63 of 97 medians inside the DNA 95% HPD (fFBD 97 of 97), root 60.4 Ma against 42.1 (DNA) and 41.2 (fFBD). Table: `validation/ufbd_vipers_published.tsv`.

**Cetaceans: fFBD against the published full-DNA dates (11 December 2026).** Barido-Sottani et al. (2019) dated 87 living species with 448 fossils in BEAST2: full DNA, a strict clock, and the tree of living species estimated under clade constraints. They did it three times, with three ways to enter the fossil ages. Their text gives one age per analysis, that of crown Cetacea, without its interval. fFBD got the same 448 fossils, fossil ages and constraints, and a strict clock (`--clock ln --hyper-rate 100000 --init-hyper 0.001`, which makes all branch rates equal). Two chains per run; they agree within 0.6 Myr.

| Fossil ages | BEAST2, full DNA (published) | fFBD, phylogram (95% interval) |
|---|---|---|
| Anywhere in the range of each fossil | 44 | 44.4 (41.7 to 47.3) |
| One age per fossil, random in its range | 50 | 50.3 (47.2 to 54.0) |
| One age per fossil, middle of its range | 61 | **90.9 (84.4 to 98.3)** |

- **Two of three agree within 0.5 Myr.** The first is the analysis the authors recommend.
- **The third does not, and one fossil drives it.** A *Stenella* fossil has a range of 2.6 to 23 Ma. Its middle, 12.8 Ma, makes one young split among the dolphins at least that old (its age was 4.0 Ma with random ages, 12.9 Ma here), and a strict clock then stretches the whole tree. With that fossil alone moved to its random age (3.9 Ma), fFBD gives 61.7 (57.5 to 66.8).
- **Full table:** `validation/cetaceans_published.txt`.
- **Likely reason for the difference, not tested:** BEAST2 could rearrange the living species to relieve this conflict, while fFBD keeps its tree fixed. The normal approximation of the branch lengths may also be poor so far from the data.
- **The clock matters more than the program.** With a relaxed clock (lognormal or exponential), fFBD gives 33 Ma for the same node and the first kind of fossil ages.
- **Not identical:** fFBD's tree of living species was estimated with IQ-TREE under the same constraints, and the priors on the FBD rates differ.

The published BEAST2 ages are the reference for this data set: RevBayes with 448 fossils cannot finish a run in the cluster's 48-hour limit.

### 4b. Simulation study at realistic size

*Data: simulated phylograms, exact and estimated from simulated DNA.* After Heath et al. (2014), `scripts/sim_study.py simulate`:

- **Trees.** FBD trees grow forward from a known root (100 Ma; speciation 0.10, extinction 0.06, fossil sampling 0.01, extant sampling 0.5). Trees are kept at 30 to 120 living tips with at least 5 fossils.
- **Fossils.** Each fossil gets an age window of 2 to 8 Myr containing its true age, and a clade constraint that is true on the true tree.
- **Rates.** Branch rates are drawn from an exponential with mean 0.004.

Every tree has two versions:

- **exact**: branch lengths drawn from the fFBD likelihood itself. This tests the sampler.
- **dna**: 2,000 sites simulated with AliSim (GTR+G4), then ML branch lengths and 100 bootstrap standard errors on the true topology, exactly as for real data (`scripts/fish_fast.py`). This tests the shortcut.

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

### 4c. fFBD against the published ages

*Data: phylogram (fFBD) against the dated trees of the original papers.* The data sets of test 4a, scored with `scripts/compare_published.py`. This is not a like-for-like test: the original analyses used other programs (mostly BEAST2), clocks and priors. It shows how far fFBD's dates are from those in the literature.

**Vipers.** With the best-fitting clock (autocorrelated lognormal, test 7c), the median node is 8.5% younger than in the published BEAST2 tree; 65 of 97 fFBD medians fall inside the published 95% interval, and all 97 intervals overlap. Root 50.4 (37.6-66.8) Ma against 57.5 (49.4-66.4). The other clocks are in test 7b.

**Cetaceans.** Test 4a (`validation/cetaceans_published.txt`). Numbers: `validation/clock_rho_published.txt`.

## 5. fFBD against phylogram-based node calibration

*Data: simulated phylograms, with known true ages.* fFBD (fast mode, phylogram input) was compared with 7 node-calibration methods that date a phylogram. Bayesian node calibration from the DNA (MCMCtree, MrBayes) is test 6. Every method got the same phylogram of the living species, on the true topology, and the same fossil information. Result tables: `validation/ffbd_vs_node_dating_*.csv` (listed at the end of this section).

**Methods and settings.**

| Method | Version | Settings |
|---|---|---|
| fFBD | commit ac4403e (20 Nov 2026) | The clock was chosen by stepping-stone marginal likelihood among `exp`, `ln`, `gam`, `igr` and `acln` (2 seeds each). Then 2 chains of 500 million proposals were run with the best clock. If the root-age ESS was under 200 in either chain, both were rerun with 2 billion. Branch-length standard errors used the SE rule, sqrt(b / 1000) with a floor of 1 / 1000. Ages are posterior means. |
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
- **Rate model.** No method was told the true rate model (test 5d).

### 5a. Ten node calibrations per tree

Each tree had 10 calibrations: a root interval, 2 other intervals and 7 minimum ages. The minima were 60 to 98% of the true age. For fFBD, each calibration became one fossil with its age at the minimum, placed in the calibrated crown. The two intervals also became hard node calibrations, and the root interval became a uniform root prior. This gave fFBD the same information as node calibration.

| Sim | fFBD error | Best other method | fFBD best in (of 40) |
|---|---|---|---|
| main | 0.031 | MD-Cat 0.040 | 20 |
| early burst | 0.042 | MD-Cat 0.060 | 27 |

fFBD had the lowest mean error, but its lead was small. MD-Cat was slightly better for the punctuated rate model in both families (0.027 against 0.029, and 0.032 against 0.034) and for the discrete rate model in sim main (0.036 against 0.043).

### 5b. Simulated fossil records

The fossil rules follow test 4b.

- **Fossils.** A Poisson process along every branch of the full tree, on living and extinct lineages. Two rates were used: **sparse**, 0.01 per lineage per Myr, and **dense**, 0.05.
- **Age window.** Each fossil's window is 2 to 8 Myr wide (uniform) and holds the true age.
- **Placement.** Each fossil is placed on the living clade where its lineage joins the tree. With probability 0.25 it goes on the parent clade instead, and with probability 0.25 on the grandparent clade, as when the morphology places a fossil less exactly.
- **fFBD input.** Every fossil with its age window, the clade constraints and the root prior.
- **Node-calibration input.** Each fossil gives a minimum age (the lower end of its window) to its node. Each node keeps only its oldest minimum. The root keeps its interval, and there are no other maximum ages.
- **Fewer species.** 50% or 25% of the living species were kept at random, with the same fossils. The 25% set is inside the 50% set, and both sides of the root are always kept. Fossil placement and node minima were then recomputed on the kept species, and fFBD got rho equal to the kept share.

All 8 methods gave a tree for 80 of 80 data sets in every set (after the repairs of test 5f). Mean error on all nodes of each set's tree:

| Fossils | Species kept | Fossils per tree | Sim main: fFBD | Sim main: best other | fFBD best in | Early burst: fFBD | Early burst: best other | fFBD best in |
|---|---|---|---|---|---|---|---|---|
| sparse | 100% | 30 / 51 | 0.035 | 0.058 (RelTime, MD-Cat) | 26 | 0.038 | 0.059 (MD-Cat) | 30 |
| sparse | 50% | 30 / 51 | 0.040 | 0.067 (RelTime) | 26 | 0.045 | 0.071 (MD-Cat) | 30 |
| sparse | 25% | 30 / 51 | 0.048 | 0.074 (RelTime) | 24 | 0.048 | 0.087 (RelTime) | 33 |
| dense | 100% | 158 / 258 | 0.021 | 0.056 (MD-Cat) | 38 | 0.028 | 0.058 (MD-Cat) | 37 |
| dense | 50% | 158 / 258 | 0.024 | 0.072 (MD-Cat) | 37 | 0.032 | 0.079 (MD-Cat) | 38 |
| dense | 25% | 158 / 258 | 0.027 | 0.082 (RelTime) | 39 | 0.034 | 0.097 (MD-Cat) | 38 |

"Fossils per tree" gives the mean for sim main / early burst. "fFBD best in" counts data sets out of 40. treePL and the 4 chronos models were always further behind, at 0.09 to 0.19.

These numbers use a different set of nodes at each species level, because a pruned tree keeps mostly the deeper nodes. Test 5c compares the levels on the same nodes.

### 5c. The same nodes: error against fossils per node

All 6 sets were scored on the same nodes: the internal nodes of the 25%-species tree, with the root (22 to 29 per tree). "Fossils per node" is the number of fossils divided by the number of internal nodes of the set's tree (the figure calls a node an MRCA). "Fossils used" is the share of the fossils that node calibration keeps: calibrated nodes divided by fossils.

| Sim | Fossils | Species kept | Fossils per node | Fossils used (node calibration) | fFBD error | Best other method | Other / fFBD | fFBD best in (of 40) |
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
- **Why errors rise with fewer species in test 5b.** The pruned trees keep mostly deeper nodes, which have larger errors. On the same nodes the rise goes away.

The figure is the top row of [Tests 5c, 5g and 5h in one figure](#tests-5c-5g-and-5h-in-one-figure).

### 5d. Clock models: no method was told the true rate model

- **fFBD** chose the clock for each data set by stepping-stone marginal likelihood among its 5 clocks, then ran the chains with the winner.
- **chronos**: all 4 models were run and scored as 4 separate methods. None was picked as "the" chronos result.
- **RelTime, treePL, MD-Cat**: each has its own fixed way to handle rate variation, so there was no model to choose. treePL chose only its smoothing value, by cross-validation.

Clock that fFBD chose, over the 480 data sets of test 5b (120 per simulated rate model):

| Simulated rate model | Clock fFBD chose |
|---|---|
| acln (autocorrelated lognormal) | `acln` 111, `ln` 9 |
| ucln (uncorrelated lognormal) | `ln` 65, `gam` 51, `exp` 3, `acln` 1 |
| discrete (3 rates) | `gam` 73, `exp` 38, `ln` 9 |
| punct (burst at each speciation) | `ln` 81, `acln` 29, `igr` 10 |

fFBD's choice followed the simulated model. It has no discrete or punctuated clock, so for those two it mostly picked an uncorrelated clock. In test 5a the pattern was the same (acln: `acln` 20 of 20; ucln: `ln` 13, `gam` 7; discrete: `gam` 14, `exp` 4, `ln` 2; punct: `ln` 17, `acln` 3).

### 5e. fFBD run checks

| Set | 95% interval holds the true age (share of nodes) | Root in the 95% interval (of 40): main / early burst |
|---|---|---|
| 5a | 0.90 / 0.89 | 39 / 31 |
| 5b sparse, 100% / 50% / 25% species | 0.87 to 0.91 | 40, 40, 40 / 32, 37, 37 |
| 5b dense, 100% / 50% / 25% species | 0.87 to 0.90 | 39, 39, 40 / 31, 33, 35 |

- **Intervals.** The 95% intervals held the true age at 87 to 91% of nodes, a little below 95%.
- **Root.** The root interval missed more often on early-burst trees: 31 to 37 of 40 held the true root.
- **Chain length.** The longer chains (2 billion proposals) were needed in 26 of 80 data sets of test 5a and 80 of 480 of test 5b. After them the root-age ESS was still under 200 in 13 and 36 data sets, mostly early-burst ones. These were kept; their mean error is close to that of the others (0.040 against 0.036 in 5a, 0.032 against 0.035 in 5b).
- **Run time** per data set, with the clock choice and both chains, averaged 6 to 13 min in the sets of test 5b and 16 min in test 5a; the longest took 66 min. The runs were on a laptop, 3 data sets at a time, with other jobs running.

### 5f. Node-calibration failures and how they were repaired

So that all 8 methods could be compared on every data set, failed node-calibration runs were repaired. Counts are out of the 480 data sets of test 5b:

- **treePL** stopped with "problem initializing" in 130 data sets. These had crossed nested minima: a node with an older minimum than its ancestor. treePL was rerun with each node's bounds rewritten to the bounds that the nesting implies, which allow the same ages.
- **chronos** gave no valid tree for 21 model fits in 17 data sets, mostly the clock model. These were refitted with guards against invalid values; 3 of them needed a small fix of slightly negative branches (0.01 to 0.12 Myr). Two of the 17 data sets had fits that hung for hours and were stopped after 60 min.
- **MD-Cat** gave no tree in 18 data sets. A rerun worked in 10 (8 of them with another seed), and the ECOS solver was needed in 8.

fFBD needed no repair.

### 5g. Harder rate models

**Question.** Does fFBD keep its lead when the substitution rate varies much more than in tests 5a to 5c?

**Data.**

- **Trees and fossils.** Trees 1 to 5 of sim main, with the same fossil records as test 5b (sparse and dense; all species kept).
- **11 rate models**, each applied to the 5 trees (55 data sets per fossil density):
    - **uncorrelated lognormal rates**, sd of log rate 1.0 and 1.5 (test 5 used 0.5);
    - **strongly autocorrelated rates:** the log rate of each branch is that of its parent branch plus a normal step with sd 1.0 or 1.5, whatever the branch length;
    - **strong rate classes:** each branch has rate exp(-2h), 1 or exp(2h) with probabilities 0.25, 0.5 and 0.25, for h = 1.0 (rates 0.14 to 7.4) and 1.5 (0.05 to 20);
    - **clade clocks:** a near-clock background (sd 0.2) with 4 clades whose rate is 5 to 10 times faster or slower, one of them inside a burst of speciation;
    - **phylograms estimated from simulated DNA:** 1,000 sites simulated with AliSim (GTR+G) in one or two blocks, each block with its own uncorrelated lognormal rates (sd 0.5 or 1.0); branch lengths estimated with IQ-TREE (one GTR+G4 model) on the true topology. Two blocks with different rates is heterotachy that a single model cannot fit.
- **Methods and settings** as in tests 5a to 5f, with the same repairs.

**Result.** Mean error on all nodes, over the data sets where every method gave a tree:

| Fossils | Data sets compared | fFBD | Best other method | Other / fFBD | fFBD best in |
|---|---|---|---|---|---|
| sparse | 52 of 55 | 0.061 | MD-Cat 0.085 | 1.4x | 38 of 52 |
| dense | 44 of 55 | 0.037 | MD-Cat 0.070 | 1.9x | 42 of 44 |

- **fFBD stayed the most accurate.** Its error rose with the harder rates (0.061 against 0.035 in test 5b with sparse fossils), and so did that of every other method.
- **By rate model** (4 or 5 data sets each, so differences are rough), fFBD had a lower mean error than every other method in 10 of the 11 models with sparse fossils. The exception was strongly autocorrelated rates with steps of sd 1.0 (fFBD 0.083, RelTime 0.070). With clade clocks the two were about equal (0.058 and 0.060).
- **Intervals.** fFBD's 95% interval held the true age at 87% (sparse) and 90% (dense) of nodes.
- **Run checks.** 18 fFBD runs had a root-age ESS under 200 after 2 billion proposals (16 with the `acln` clock). They were rerun with 80 billion proposals and all 18 then passed.

### 5h. Poor fossils: minimum ages much younger than their nodes

**Question.** In tests 5a to 5g the fossils are fairly close to their nodes. Real fossils are often much younger than the node they calibrate. Does fFBD keep its lead then?

**Data.** The 40 data sets of test 5a (sim main, 10 calibrations per tree). Every minimum age was moved down to 60%, 45% or 30% of the true node age, or to a random share between 30% and 60%. (In test 5a the minima were 60 to 98% of the true age.) The node-calibration methods were rerun with the moved minima. fFBD got each calibration as one fossil at its minimum, as in test 5a.

The root was treated in two ways:

- **Root interval as in test 5a:** only the other 9 calibrations are poor; the root keeps its interval (for example 89 to 116 Ma for a true root of 100).
- **Root minimum poor too:** the root's minimum is moved down like the others (for example 30 to 116 Ma at the 30% level).

**Result.** Mean error on all nodes (data sets compared: 23 to 31 of 40 per level):

| Fossil age / true node age | Root as in 5a: fFBD | Best other | fFBD best in | Root minimum poor: fFBD | Best other |
|---|---|---|---|---|---|
| 0.6 | **0.025** | RelTime 0.037 | 19 of 23 | **0.035** | RelTime 0.039 |
| 0.45 | **0.028** | RelTime 0.035 | 16 of 27 | 0.067 | **RelTime 0.042** |
| 0.3 | **0.029** | RelTime 0.035 | 15 of 26 | 0.110 | **RelTime 0.059** |
| 0.3 to 0.6 | **0.028** | RelTime 0.035 | 18 of 28 | 0.058 | **RelTime 0.040** |

- **With a well-constrained root interval, poor fossils hardly hurt fFBD.** Its error stayed at 0.025 to 0.029 at every level, the lowest of all methods, and it was barely biased (mean signed error -0.009 to 0.003). Its 95% interval held the true age at 89 to 92% of nodes.
- **When the root's minimum is poor too, fFBD becomes too young.** fFBD follows the fossils down: at the 30% level its root was about half the true age, and its error (0.110) was among the highest. The node-calibration methods placed the root near the root maximum, which was close to the truth, so they suffered less.
- **So fFBD needs a well-constrained root interval** (or old fossils near the root) when the fossils are poor. The node-calibration methods lean on the root maximum instead.
- **Run checks.** With the root as in 5a, 24 of 160 fFBD runs (all `acln`) had a root-age ESS under 200 at first; rerun with 80 billion proposals, all passed. With the poor root, 13 of 160 (all `acln`) were still under 200 after 80 billion; they are kept. The data sets where every fFBD run passed give the same means. chronos relaxed gave a tree in too few data sets to be compared.

### Tests 5c, 5g and 5h in one figure

![fFBD against phylogram-based node calibration: tests 5c, 5g and 5h](validation/ffbd_vs_node_dating_extended.png)

*Tests 5c, 5g and 5h.* Each point is the mean error of one method (lower is better). **Top row (a, b), test 5c:** the horizontal axis is the number of fossils per node of the tree. Each line joins 100%, 50% and 25% of the species kept (left to right) with the same fossils; each point is the mean of 40 data sets (10 trees x 4 rate models), scored on the same nodes (those of the 25%-species tree, 22 to 29 per tree). In each panel the lines on the left have sparse fossils and those on the right dense fossils. fFBD (blue) drops from sparse to dense; the node-calibration methods do not. **Bottom row (c to e), tests 5g and 5h:** all species kept, error on all nodes. Each point is the mean over the data sets where every method shown has a result (counts in `ffbd_vs_node_dating_extended.csv`). *(c) 5g:* 11 harder rate models on 5 trees; the line joins sparse to dense fossils. *(d, e) 5h:* every minimum age moved to the share of the true node age on the horizontal axis (10 per tree); the root interval kept as in test 5a (d) or its minimum moved down too (e). The mixed set (0.3 to 0.6) is in the csv but not drawn. With the root minimum poor too, 13 fFBD runs (all `acln`) stayed under the convergence check after 80 billion proposals and are included (8 of them in the data sets compared). fFBD used, for each data set, the clock that fit best by marginal likelihood among its 5 clocks (best-fit clock). **UFBD** (orange, dashed; test 6b's program, run here on the same phylograms with a diagonal Hessian) is drawn in (a) to (c) with both of its clocks, on the data sets where both clocks finished (578 of 588; 5g: 52 of 55 sparse, 48 of 55 dense). UFBD had about 1.5 to 3 times fFBD's error in every panel. UFBD was not run on 5h.

### Limits of test 5

- **The simulations match fFBD's model.** The fossil process in the simulations is the same kind of process that fFBD assumes.
- **The SE rule matches the data.** fFBD's rule for branch-length standard errors matches how the phylograms were made (Poisson noise at 1000 sites).
- **True topology.** All methods used the true topology.
- **Minimum ages only.** Node calibration got minimum ages (plus the root interval), as is common practice. Maximum ages from expert judgment were not tested.
- **Poor fossils need a well-constrained root.** Test 5h shows that when the root's own minimum is far too young, fFBD is too young too.
- **Scripts.** The simulation and scoring scripts belong to a separate simulation pipeline and are not in this repository; the result tables are.

Result files (in `validation/`):

| File | Contents |
|---|---|
| `ffbd_vs_node_dating_by_set.csv` | Tests 5a and 5b: mean error, rank and number of data sets won, per method, set and rate model |
| `ffbd_vs_node_dating_same_nodes.csv` | Test 5c: the table above for all 8 methods |
| `ffbd_vs_node_dating_same_nodes_per_dataset.csv` | Test 5c: one row per data set, set and method |
| `ffbd_vs_node_dating_ffbd_runs.csv` | Tests 5d and 5e: for each fFBD run, the clock chosen, chain length, root ESS, error and interval coverage |
| `ffbd_vs_node_dating_extended.csv` | Tests 5g and 5h: mean error per method and set, the data sets compared, and fFBD runs under the check |
| `ffbd_vs_node_dating_extended_per_dataset.csv` | Tests 5g and 5h: one row per data set and method (error, signed error, root error, 95% interval coverage and width, run check) |
| `ffbd_vs_node_dating_extended.png` | The figure of tests 5c (top row), 5g and 5h (bottom row) |

## 6. fFBD against Bayesian node calibration from the DNA

*Data: simulated alignments, with known true ages.* fFBD (fast mode) got the phylogram estimated from each alignment; MCMCtree and MrBayes got the alignment itself. The trees, rate models and fossil records are those of test 5b (sim main, all species kept). Result tables: `validation/ffbd_vs_dna_node_dating*.csv` (listed at the end of this section).

### 6a. Simulated DNA: MCMCtree and MrBayes from the alignment, fFBD from the phylogram

> **Node priors in MCMCtree and MrBayes.** Both prior settings scale with the node's minimum age. In 72 of the 80 data sets some node's oldest fossil has an age window that reaches the present, so its minimum is about 0.01 Ma, and such a minimum pulls the node to about 0 (MrBayes then dates those nodes 9 to 19 Myr too young). Minimums below 1 Ma are therefore not used in either program. Every MrBayes run reached its 50 million generations; runs stopped by the cluster's 36-hour limit were continued from their checkpoints.

**Question.** The methods of test 5 date a phylogram. The usual alternative is Bayesian node calibration from the DNA itself, which models the substitution process and the rates jointly. Is fFBD, from a phylogram, as accurate as that?

**Data.** The 40 data sets of sim main (10 trees x 4 rate models), with the fossil records of test 5b, sparse and dense, all species kept.

- **Alignments.** 1,000 sites simulated with AliSim along each data set's noise-free phylogram (rate x time), under GTR+G.
- **Same data for every method.** MCMCtree and MrBayes get the alignment and the true topology. fFBD and the 7 phylogram methods get the phylogram that IQ-TREE estimates from that alignment on the true topology (GTR+G4).
- **Fossils.** fFBD gets every fossil. MCMCtree, MrBayes and the 7 other methods get one minimum age per node (its oldest fossil) and the root interval, as in test 5b.
- **fFBD clock.** fFBD chose its clock for each data set by stepping-stone marginal likelihood among its 5 clocks (best-fit clock), as in test 5. Out of 40 data sets, sparse fossils: lognormal 13, autocorrelated lognormal 11, gamma 10, exponential 6; dense: lognormal 14, autocorrelated lognormal 10, gamma 10, exponential 5, IGR 1.

**MCMCtree settings** (PAML 4.10.10): approximate likelihood (in.BV from baseml), GTR+G4. Two clocks: independent rates and correlated rates. Each minimum age needs a prior for how far above the minimum the node may be; two were run: **loose** (the PAML default, a Cauchy tail with c = 1) and **tight** (c = 0.1). Two chains per run. Agreement check on every node age: R-hat at most 1.05 and effective sample size at least 200. Runs that failed were rerun 4 times longer.

**MrBayes settings** (3.2.7): GTR+G4, the IGR clock, the same two prior settings for how far a node may sit above its minimum (loose and tight), 2 runs of 1 chain each, BEAGLE off. Same agreement check as MCMCtree. A likelihood check was added: no sample may have a log-likelihood more than 20 above the maximum likelihood of the alignment (from IQ-TREE); every run passed it. Each run had 50 million generations. BEAST2 was not run; it is the same kind of method as MrBayes here.

**Result.** Mean error on all nodes (a share of the root age; the root itself is left out), with the share of nodes whose true age is inside the 95% interval in brackets:

| Fossils | Data sets compared | fFBD (best-fit clock) | MCMCtree ind., loose | MCMCtree corr., tight | MCMCtree ind., tight | MCMCtree corr., loose | MrBayes loose | RelTime | MD-Cat |
|---|---|---|---|---|---|---|---|---|---|
| sparse | 29 of 40 | **0.032** (0.86) | 0.041 (0.83) | 0.036 (0.69) | 0.040 (0.66) | 0.045 (0.85) | 0.039 (0.74) | 0.051 | 0.054 |
| dense | 34 of 40 | **0.022** (0.89) | 0.046 (0.80) | 0.030 (0.67) | 0.032 (0.67) | 0.049 (0.79) | 0.031 (0.78) | 0.067 | 0.052 |

The data sets compared are those where every method shown has a passed run. RelTime and MD-Cat give no intervals here. The other phylogram-based methods were further behind (treePL and chronos, by node age below). MrBayes with the tight prior is in the MrBayes table below.

- **fFBD had the lowest error with both fossil densities.** With sparse fossils its lead is small: 0.032 against 0.036 for the best MCMCtree setting (correlated rates, tight prior), and fFBD was the most accurate method in only 8 of 29 data sets. With dense fossils it is 1.4 times less than the best other method (0.022 against 0.030 for MCMCtree with correlated rates and the tight prior, and 0.031 for MrBayes loose), and fFBD was best in 30 of 34.
- **MCMCtree and MrBayes (loose prior) are the closest competitors.** MrBayes loose is about as accurate as the best MCMCtree setting.
- **Interval coverage.** fFBD's 95% intervals held the true age at 86 and 89% of nodes. That is the highest of all methods with both fossil densities; the closest was MCMCtree with the loose prior (83 to 85% with sparse fossils). Tight node priors gave intervals that held the true age at only 66 to 69% of nodes, MrBayes loose 74 to 78%.
- **Run checks.** All fFBD runs passed. MCMCtree passed 285 of 288 runs (one failed per setting except independent rates with the loose prior). MrBayes passed 62 of 72 runs with the loose prior and 46 of 72 with the tight prior. The runs that failed did so on effective sample size or R-hat, not on the likelihood check.

**MrBayes against fFBD and MCMCtree**, on the data sets where fFBD, MrBayes with that prior and all 4 MCMCtree settings have a passed run:

| MrBayes prior | Fossils | Data sets | fFBD (best-fit clock) | MrBayes | MCMCtree corr., tight | MCMCtree ind., tight | MCMCtree ind., loose | MCMCtree corr., loose |
|---|---|---|---|---|---|---|---|---|
| loose | sparse | 29 | **0.032** (0.86) | 0.039 (0.74) | 0.036 (0.69) | 0.040 (0.66) | 0.041 (0.83) | 0.045 (0.85) |
| loose | dense | 37 | **0.022** (0.89) | 0.031 (0.78) | 0.030 (0.67) | 0.033 (0.68) | 0.046 (0.80) | 0.049 (0.79) |
| tight | sparse | 16 | **0.032** (0.87) | 0.062 (0.55) | 0.037 (0.69) | 0.041 (0.65) | 0.040 (0.86) | 0.050 (0.81) |
| tight | dense | 37 | **0.022** (0.89) | 0.049 (0.46) | 0.030 (0.67) | 0.032 (0.68) | 0.046 (0.80) | 0.050 (0.78) |

On every data set where both fFBD and MrBayes passed, fFBD was more accurate than MrBayes in 21 of 33 (loose, sparse), 33 of 37 (loose, dense), 15 of 17 (tight, sparse) and 37 of 37 (tight, dense). The tight prior still gives MrBayes intervals that hold the true age at only 46 to 55% of nodes.

**Robustness: every finished run, failed ones included.** The data sets where a run failed might be the harder ones, so every finished MrBayes and MCMCtree run was also scored.

| MrBayes prior | Fossils | Data sets | fFBD (best-fit clock) | MrBayes | fFBD more accurate than MrBayes in |
|---|---|---|---|---|---|
| loose | sparse | 40 | **0.035** (0.87) | 0.042 (0.75) | 25 of 40 |
| loose | dense | 40 | **0.022** (0.89) | 0.032 (0.78) | 36 of 40 |
| tight | sparse | 40 | **0.035** (0.87) | 0.063 (0.56) | 38 of 40 |
| tight | dense | 40 | **0.022** (0.89) | 0.050 (0.46) | 40 of 40 |

fFBD still had the lowest error of all Bayesian methods in every row (MCMCtree, on the same data sets, 0.030 to 0.060). Tables: `validation/ffbd_vs_dna_node_dating_rerun.txt`; one row per data set and method: `validation/ffbd_vs_dna_node_dating_rerun_per_dataset.csv`.

### Test 6a in one figure

![fFBD against Bayesian node calibration from the DNA](validation/ffbd_vs_dna_node_dating.png)

*Test 6a.* **Left:** mean error on all nodes (lower is better) for every method, with sparse and dense fossil records; the horizontal axis is the number of fossils per node of the tree (MRCA). Each point is the mean over the data sets where every method has a passed result (counts at the top). MCMCtree (purple) and MrBayes (teal) ran on the alignment; fFBD (blue) and the phylogram-based methods ran on the phylogram that IQ-TREE estimated from it. UFBD (orange, test 6b) and fFBD with UFBD's fossil rule (blue, dashed) are drawn too. **Right:** the share of nodes whose true age lies inside the 95% interval, for the methods that give intervals; the dashed line is the 95% target. MrBayes with the tight prior is not drawn: too few of its runs passed. fFBD used, for each data set, the clock that fit best by marginal likelihood among its 5 clocks (best-fit clock).

**Figures.** The three test 6a figures (this one, the one below and `ffbd_vs_dna_true_vs_estimated.png`) use MCMCtree and MrBayes with no node minimum below 1 Ma and add UFBD from test 6b. Data sets compared: 19 sparse and 20 dense, those where every method drawn has a passed result (`validation/ffbd_vs_dna_node_dating_with_ufbd.csv`). fFBD is the most accurate method with both fossil densities (0.030 and 0.022, against 0.037 and 0.030 for the best MCMCtree setting and 0.038 and 0.031 for MrBayes loose).

### Test 6a by node age

Mean error in Myr, with the median error as a percentage of the true age in brackets (root at 100 Ma; the root itself is left out). Data sets where every method shown has a passed run: 26 with sparse and 20 with dense fossils. Nodes per column: 498, 389, 606, 780, 333, 34 (sparse) and 395, 283, 486, 586, 246, 37 (dense); nodes of the same tree under different rate models are not independent. fFBD has the lowest error at nodes older than 10 Ma with both fossil densities, and older than 5 Ma with dense fossils. At the youngest nodes MCMCtree with tight priors is as good or slightly better.

| Fossils | Method | 0-5 Ma | 5-10 | 10-20 | 20-40 | 40-60 | 60-100 |
|---|---|---|---|---|---|---|---|
| sparse | **fFBD** | 1.4 (47%) | 2.2 (25%) | 2.8 (15%) | 4.0 (12%) | 4.6 (8%) | 5.1 (6%) |
| sparse | MCMCtree corr., tight | 1.2 (41%) | 2.3 (23%) | 3.1 (18%) | 4.6 (13%) | 7.5 (14%) | 9.6 (11%) |
| sparse | MCMCtree ind., tight | 1.1 (39%) | 1.9 (21%) | 3.3 (20%) | 5.4 (17%) | 8.4 (13%) | 13.4 (18%) |
| sparse | MCMCtree ind., loose | 1.6 (55%) | 2.5 (26%) | 3.1 (16%) | 4.9 (11%) | 8.9 (10%) | 7.6 (7%) |
| sparse | MCMCtree corr., loose | 1.9 (65%) | 3.4 (31%) | 4.3 (21%) | 5.6 (16%) | 7.3 (12%) | 6.5 (6%) |
| sparse | MrBayes loose | 1.7 (73%) | 1.8 (20%) | 3.0 (17%) | 5.1 (14%) | 7.8 (13%) | 11.6 (13%) |
| sparse | MD-Cat | 1.5 (51%) | 2.7 (29%) | 4.5 (23%) | 6.6 (18%) | 14.1 (22%) | 8.1 (6%) |
| sparse | RelTime | 1.4 (54%) | 2.7 (27%) | 4.2 (22%) | 6.6 (18%) | 12.4 (17%) | 6.5 (7%) |
| sparse | treePL | 2.9 (88%) | 5.4 (50%) | 10.3 (40%) | 13.4 (29%) | 27.2 (56%) | 11.3 (13%) |
| sparse | chronos clock | 1.8 (64%) | 3.6 (42%) | 6.1 (31%) | 9.3 (25%) | 21.3 (35%) | 11.5 (13%) |
| dense | **fFBD** | 1.2 (41%) | 1.8 (21%) | 2.1 (11%) | 2.7 (7%) | 2.7 (4%) | 3.6 (4%) |
| dense | MCMCtree corr., tight | 1.2 (39%) | 2.3 (25%) | 3.0 (19%) | 4.3 (12%) | 3.2 (5%) | 5.7 (6%) |
| dense | MCMCtree ind., tight | 1.0 (35%) | 2.0 (22%) | 3.4 (22%) | 5.0 (14%) | 3.7 (5%) | 6.1 (7%) |
| dense | MCMCtree ind., loose | 1.5 (54%) | 2.5 (26%) | 3.3 (18%) | 5.3 (14%) | 10.9 (19%) | 10.5 (12%) |
| dense | MCMCtree corr., loose | 2.0 (58%) | 3.1 (30%) | 4.0 (19%) | 5.7 (15%) | 11.0 (22%) | 10.0 (11%) |
| dense | MrBayes loose | 1.7 (77%) | 2.1 (22%) | 3.0 (16%) | 4.1 (10%) | 3.6 (5%) | 5.5 (5%) |
| dense | MD-Cat | 1.5 (50%) | 3.1 (32%) | 4.5 (23%) | 7.6 (19%) | 13.5 (22%) | 9.6 (9%) |
| dense | RelTime | 1.7 (59%) | 3.4 (36%) | 5.3 (26%) | 9.5 (20%) | 17.9 (34%) | 11.1 (13%) |
| dense | treePL | 4.0 (108%) | 8.1 (66%) | 13.5 (70%) | 19.4 (57%) | 39.8 (77%) | 19.1 (21%) |
| dense | chronos clock | 2.3 (64%) | 3.9 (44%) | 7.0 (37%) | 11.9 (32%) | 23.8 (54%) | 13.9 (15%) |

The table file `validation/ffbd_vs_dna_error_by_age.csv`, made with every minimum including those below 1 Ma, also has the mean signed error and the interval coverage. Figures: [README, question 6](README.md#6-is-ffbd-as-accurate-as-bayesian-node-calibration-from-the-dna-ffbd-from-the-phylogram-against-mcmctree-and-mrbayes-from-the-alignment).

### Limits of test 6

- **Not every run converged.** The tables use only runs that passed the agreement check (MrBayes failed it on 36 of 144 runs, MCMCtree on 3 of 288), so 29 and 34 of the 40 data sets have a result from every method in the main table. Scoring the failed runs too does not change the answer (robustness table above).
- **Same limits as test 5:** the fossils follow fFBD's own model, node calibration got minimum ages only (plus the root interval), and all methods used the true topology.
- **One kind of sequence data.** One alignment of 1,000 sites per data set, simulated under GTR+G, the model that MCMCtree and IQ-TREE fit. Real genes are more varied (test 7e).
- **Approximate likelihood.** MCMCtree used its approximate likelihood (in.BV), as is usual for large trees.
- **Scripts.** As for test 5, the simulation and scoring scripts belong to a separate simulation pipeline; the result tables are here.

Result files (in `validation/`):

| File | Contents |
|---|---|
| `ffbd_vs_dna_node_dating_rerun.txt`, `ffbd_vs_dna_node_dating_rerun_per_dataset.csv` | Test 6a, no minimum below 1 Ma in MCMCtree and MrBayes: the tables above, and one row per data set and method (error, coverage, run passed) |
| `ffbd_vs_dna_node_dating.csv` | Test 6a with every minimum, including those below 1 Ma: mean error and 95% interval coverage per method and fossil density, the data sets compared, and fFBD runs under the check |
| `ffbd_vs_dna_node_dating_per_dataset.csv` | Test 6a with every minimum, including those below 1 Ma: one row per data set and method, passed runs only (error, signed error, root error, 95% interval coverage and width, run check) |
| `ffbd_vs_dna_node_dating_mrbayes.csv` | Test 6a with every minimum, including those below 1 Ma: MrBayes against fFBD and MCMCtree, per MrBayes prior, on the data sets where every one of them passed (runs: passed the check) and with every run scored (runs: all) |
| `ffbd_vs_dna_node_dating.png` | The figure of test 6a |
| `ffbd_vs_dna_true_vs_estimated.png` | Test 6a: estimated against true age of every node, per method (sparse fossils) |
| `ffbd_vs_dna_error_by_age.png`, `ffbd_vs_dna_error_by_age.csv` | Test 6a: error, relative error and interval coverage by node age |

### 6b. UFBD (all 80 data sets)

*Data: simulated alignments, with known true ages.* UFBD 0.1.7 (Lim et al. 2026) dates a fixed tree under the FBD process with the fossil placements integrated out. It is run on the 80 data sets of test 6a.

- **Not the same:** an fFBD clade constraint also keeps every other fossil out of the clade, a UFBD clade does not. With dense fossils this gives fFBD extra information on more than half of the fossils in the data set checked (82 of 138). fFBD was therefore also run with UFBD's rule (a test build, 4 chains); only that comparison is like for like.
- **Same as fFBD:** the tree, every fossil with its age window and its clade (fossils attach anywhere in the total group of their clade), the uniform root prior, Exp(10) priors on the three rates, and all species sampled.
- **Sequence data:** the branch lengths and Hessian matrix (baseml, GTR+G4) that MCMCtree got in test 6a.
- **Clocks:** both of UFBD's, uncorrelated lognormal and autocorrelated, with the clock priors of the MCMCtree runs. UFBD does not compare clocks, so both are reported.
- **Runs:** 4 chains, stopped by UFBD's own rule (R-hat at most 1.01, bulk and tail effective sample size at least 400).
- **Large tree:** the tree of test 8a with 1,153 living species and 599 fossils, with the branch lengths and errors that fFBD got (a diagonal Hessian), for speed.

Result (14 December 2026: all 80 data sets; on the large tree UFBD had not met its stopping rule after 142.5 hours, about 6 days (R-hat 1.08, ESS 54); speed: test 8c). Mean error of node ages in Myr, mean over 40 (dense) and 40 (sparse) data sets:

| Method | Dense fossils | Sparse fossils | 95% coverage (dense, sparse) |
|---|---|---|---|
| UFBD, autocorrelated clock | 4.63 | 5.67 | 73%, 78% |
| UFBD, lognormal clock | 4.36 | 5.43 | 74%, 76% |
| fFBD with UFBD's fossil rule | 3.69 | 4.25 | 78%, 84% |
| fFBD | 2.23 | 3.47 | 89%, 87% |

- **Like for like, fFBD is more accurate.** With UFBD's fossil rule, fFBD had the lower error in 33 of 40 and 31 of 40 data sets against UFBD's lognormal clock, and in 37 of 40 and 33 of 40 against its autocorrelated clock. UFBD's ages were too old on average (by 3.6 to 5.0 Myr, against 3.1 and 3.4 for fFBD with the same rule).
- **Most of the gap is the clock choice.** UFBD does not compare clocks. Taking its better clock for each data set after seeing the true ages leaves fFBD ahead by only 0.16 and 0.13 Myr.
- **fFBD's own rule adds a lot.** Keeping other fossils out of a clade cut the error by a further 1.46 and 0.78 Myr. This is real information when the clade assignments are right.
- **Mixing.** The four chains of fFBD with UFBD's rule agree less well than fFBD's normal runs (largest spread of the chain means at any node: median 0.26 posterior standard deviations, worst 1.15; 49 of 80 data sets under 0.3).

Numbers: [`validation/ufbd_vs_ffbd.txt`](validation/ufbd_vs_ffbd.txt).

## 7. What matters more than the shortcut

### 7a. 1,000 genes in fFBD against 23 genes in full-DNA FBD, with known true ages

*Data: simulated DNA. Full-DNA FBD reads the alignment; fFBD reads a phylogram estimated from it.* Test 7e compares two phylograms. This test asks the question a user faces: is it better to date with full-DNA FBD on the few genes it can afford, or with fFBD on a genome-scale phylogram?

- **Trees.** The 26 of the 100 simulated trees of test 4b that have 45 living species or fewer (30 to 45). They were chosen by size, before any result, so that RevBayes can converge.
- **Genes.** Simulated as in test 7e: 1,000 genes (about 500,000 sites), of which 23 (about 18,000 sites) form the small set.
- **Same model on both sides.** The same fixed true tree, fossils, constraints, exponential clock and uniform root prior of 90 to 110 Ma (the true root is 100 Ma). Every fossil has its true age in both programs, so that RevBayes samples the sampled ancestors correctly (test 4a).

| Arm | Program | Data | Substitution model | Standard errors |
|---|---|---|---|---|
| 1 | RevBayes, full DNA | 23 genes | one GTR+G4 | |
| 2 | RevBayes, full DNA | 23 genes | by gene | |
| 3 | fFBD | 23 genes | one GTR+G4 | bootstrap |
| 4 | fFBD | 23 genes | by gene | bootstrap |
| 5 | fFBD | 1,000 genes | one GTR+G4 | bootstrap and SE rule |
| 6 | fFBD | 1,000 genes | by gene | bootstrap and SE rule |
| 7 | fFBD | exact branch lengths | | |

- **Main comparison, fixed in advance:** arm 6 against arm 2, best practice on both sides, as the mean absolute error of the node ages, paired by tree.
- **Other comparisons:** 5 against 1 (one model on both sides), 6 against 1, and 3 against 1 and 4 against 2 (the shortcut alone).
- **Bootstrap errors with one model per gene.** On the first tree (45 species), one nearly invariant gene got a relative rate of 258 (true value 0.1), and the total tree length varied by 40% among the bootstrap replicates of the 23 genes and by 12% for the 1,000 genes. The total length sets only the mean clock rate, but it made the branch errors about 7 and 11 times too large. All bootstrap arms therefore use `fish_fast.py table --same-length`, which scales each replicate to the length of the ML tree; the plain errors are also run, to show the difference. This was decided from the branch errors, before any dates of this test were seen.
- The simulated genes have no codon structure, so one model per gene is the true scheme here.

**Runs.** All 26 trees. RevBayes: 4 chains per tree and model; chains 1 and 2 stopped at the cluster's 48-hour limit, chains 3 and 4 ran to 30,000 generations or to the limit (one stopped at generation 16,740 and is used as it stands); the shortest chain of a tree has 5,850 to 23,830 generations. RevBayes 1.3.2 cannot continue these runs from a checkpoint. fFBD: 2 chains per arm, under a minute each. Arms 3 to 6: `scripts/ffbd_arms_pt.sh`; scoring: `scripts/score_7a.py`.

| Arm | Mean error (Myr) | Signed | 95% coverage |
|---|---|---|---|
| 1 RevBayes, 23 genes, one model | 4.74 | +2.82 | 96% |
| 2 RevBayes, 23 genes, by gene | 4.50 | +2.21 | 92% |
| 3 fFBD, 23 genes, one model | 4.95 | +2.90 | 96% |
| 4 fFBD, 23 genes, by gene | 4.71 | +2.33 | 97% |
| 5 fFBD, 1,000 genes, one model | 4.80 | +2.60 | 97% |
| 6 fFBD, 1,000 genes, by gene | 4.71 | +2.35 | 96% |
| 7 fFBD, exact branch lengths | 4.74 | +2.26 | 96% |

- **Main comparison (arm 6 against arm 2).** Over all 26 trees RevBayes by gene is 0.21 Myr more accurate (se 0.13); fFBD is lower on 13 of 26. On the 18 trees where the RevBayes chains agree (in both DNA arms, every node within 1 posterior standard deviation), the two tie: -0.06 Myr (se 0.05), fFBD lower on 11 of 18.
- **Other comparisons.** Arm 5 against arm 1 +0.06 Myr (se 0.12); arm 6 against arm 1 -0.03 (se 0.13); the shortcut alone, arm 3 against arm 1 +0.21 (se 0.12) and arm 4 against arm 2 +0.21 (se 0.13).
- **The clock sets most of the error here, not the data.** All arms are within 0.45 Myr, and exact branch lengths (4.74) do no better than the phylograms. Under the exponential clock every branch has its own rate, so more sequence cannot pin down the ages.
- **Cost.** fFBD needs under a minute per chain. RevBayes chains ran up to 48 hours and still disagreed by more than 1 standard deviation at some node on 8 of 26 trees (up to 4.4); fFBD chains at most 0.7.

Numbers: [`validation/t7a_summary.txt`](validation/t7a_summary.txt); per tree `validation/t7a_trees.tsv`, per node `validation/t7a_nodes.tsv`.

### 7b. The same data under another clock

*Data: phylogram.* Two programs can share every setting and still differ if their clocks differ: MrBayes, for example, has no clock with one exponential rate per branch and uses IGR. The bears, vipers and cetaceans of test 4a were dated under each of the five fFBD clocks, two chains each (vipers and cetaceans 4 x 10^9 proposals with `--timescale-move`; bears 2 x 10^8). MrBayes's IGR clock is one of the five fFBD clocks, and test 4a already compares fFBD with full-DNA FBD.

| Data set | Fossils | Exponential | Lognormal | Gamma | IGR | Autocorrelated |
|---|---|---|---|---|---|---|
| Vipers, root (published 57.5) | 28 | 41.8 | 66.4 | 60.9 | 70.5 | **50.4** |
| Vipers, medians inside published 95% interval (of 97) | | 31 | 88 | 93 | 81 | 65 |
| Cetaceans, crown Neoceti | 448 | 33.1 | 33.3 | **33.1** | 33.2 | 32.7 |
| Cetaceans, origin | | 49.5 | 49.6 | 49.6 | 49.7 | 50.0 |
| Cetaceans, crown Neoceti with a strict clock | | 44.4 (published 44) | | | | |
| Bears, crown | 14 | 19.9 | 20.7 | 20.2 | 20.7 | 20.2 |
| Bears, *U. americanus*-*U. thibetanus* | | 2.08 | 2.97 | 2.51 | 3.01 | 3.03 |

Bold: best-fitting clock (test 7c; on the bears three clocks tie). Ages in Ma, posterior medians; the two chains agree within 0.8 to 4.4% at every node.

**Answer.** The clock can move the dates a lot. On the vipers it moved the root by almost 30 Myr, and the best-fitting clock was not the one that best matched the published tree. On the cetaceans, with hundreds of fossils, the five relaxed clocks agree (crown and origin within 0.6 Myr), but a strict clock (lognormal with its spread near 0, the setting of the published analysis) makes crown Neoceti 11 Myr older, 44.4 against 33.1 Ma. On the bears the crown hardly moved but young nodes changed by up to 46%. So choose the clock by fit (test 7c), above all when fossils are few. Numbers: `validation/clock_rho_published.txt`.

### 7c. Clock models by marginal likelihood

The clock is chosen by marginal likelihood, estimated by stepping-stone sampling (Xie et al. 2011), with path sampling reported alongside.

| Clock | Rate prior | Hyperprior |
|---|---|---|
| Exponential | rate ~ Exponential(mean m) | |
| Lognormal | lognormal, mean m, log-scale sd sigma | sigma ~ Exp(3) (mean 0.33) |
| Gamma | Gamma(shape k, mean m) | k ~ Exp(1) |
| IGR | Gamma(shape t/v, mean m), t = branch duration | v ~ Exp(10) |
| Autocorrelated lognormal | log rate ~ Normal(log parent rate - s^2 t/2, s^2 t); root branches centered on m | s ~ Exp(10) |

All clocks use m ~ Exp(10).

**Checks of the code** (`validation/clock_checks.txt`).

1. **Regression.** With the exponential clock, the lognormal input and the no-data mode, the program gives byte-identical log and tree files to the program without the gamma, IGR and autocorrelated clocks.
2. **Caches.** With a full recompute after every proposal (`--check-every-step`), there is no error for any clock, on the small example (300,000 proposals) and on a simulated tree of 1,153 living species (10,000 proposals).
3. **Densities.** The clock prior matches `scipy.stats` (`scripts/clock_density_check.py`). The largest difference is 7e-15 to 9e-9.
4. **Prior recovery.** With no data, the hyperparameter of each clock follows its exponential prior (Kolmogorov-Smirnov p 0.38 to 0.97). The mean rate follows Exp(10) (p 0.69 to 0.98), and every branch rate averages 0.097 to 0.104 (expected 0.1).
5. **Stepping-stone against brute force.** On the small example, the marginal likelihood was also estimated as the mean likelihood over 500,000 prior draws:

| Clock | Stepping-stone | Brute force |
|---|---|---|
| Exponential | 7.387 | 7.393 +- 0.013 |
| IGR | 7.286 | 7.291 +- 0.010 |
| Autocorrelated lognormal | 7.468 | 7.466 +- 0.009 |

Path sampling comes out about 0.1 lower, a known discretization bias with few powers, so stepping-stone is the main estimate.

**Fit on real data.** On the bears, IGR, autocorrelated lognormal and lognormal tie (within 0.5 log units over three seeds) and beat gamma by about 2.5 and exponential by about 3.5 log units. Those gaps are small, so cytochrome b alone hardly separates the clocks. Published data sets of test 4a (two seeds each, `validation/clock_rho_published.txt`): on the vipers the autocorrelated clock wins clearly (624.3, against 612.1 for lognormal, 607.0 IGR, 600.1 gamma, 535.6 exponential); on the cetaceans gamma (619.5) and exponential (619.3) tie and beat autocorrelated (611.6), lognormal (609.8) and IGR (601.1).

**Fit on simulated data.** Test 5d: the autocorrelated clock was chosen in 111 of 120 data sets simulated with autocorrelated rates, and an uncorrelated clock in 239 of 240 simulated with uncorrelated or discrete rates.

### 7d. Sampling fraction

*Data: phylogram.* fFBD fixes rho, the fraction of living species in the tree. The vipers (rho 0.81) were dated again at rho 0.9 and 1, with the autocorrelated clock and two chains each (chains agree within 1%).

| rho | Node medians against rho 0.81 | Root (95% HPD), Ma | Medians inside published 95% interval |
|---|---|---|---|
| 0.81 | - | 50.4 (37.6-66.8) | 65 of 97 |
| 0.9 | -1.4% (-2.2 to -0.5%) | 50.1 (37.7-66.4) | 62 of 97 |
| 1.0 | -3.2% (-4.5 to -1.3%) | 49.5 (37.6-64.7) | 55 of 97 |

**Answer.** A higher rho makes every node slightly younger, by at most 4.5% at rho 1. Plausible errors in rho hardly change the ages. Numbers: `validation/clock_rho_published.txt`.

### 7e. Few against many genes, with known true ages

*Data: phylograms estimated from simulated DNA.* More genes change the branch lengths, and so the ages. On real clades nobody knows which answer is right, so this test uses the 100 true trees of test 4b (`scripts/sim_genes.py`).

**Genes.** A multi-gene data set is simulated on each tree, gene by gene:

- **Nuclear genes.** Each has its own rate multiplier (Gamma, shape 2, mean 1), its own GTR rates and base frequencies, and its own rate-variation shape (alpha uniform 0.3 to 1.5). Lengths are 500 to 1,000 sites for 21 exon-like genes, and 300 to 700 sites for the rest.
- **Mitochondrial-like genes.** Each evolves at 10 times the rate, with AT-rich composition and alpha 0.3, so they saturate on deep branches.

**Two gene sets.** The small set is part of the large one:

- **few**: 21 nuclear plus 2 mitochondrial-like genes (about 18,000 sites).
- **many**: 1,000 genes (about 500,000 sites).

**Analysis.** Each set is analyzed as real data often are: concatenated under one GTR+G4 model, with ML branch lengths on the true topology. The arms are:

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
- **The SE rule and bootstrap SEs give the same result** with 23 genes (coverage 0.894 and 0.895, median error 3.55 Myr). The 1,000-gene arm was run with the SE rule only.
- **Partitioned branch lengths leave little for more genes to add.** On trees 51 to 100 (3,393 nodes), with one model per gene, the median error is 3.35 Myr with 23 genes and 3.31 Myr with 1,000, and coverage 0.910 and 0.909. Partitioning the 23 genes helped more (from 3.61 to 3.35 Myr) than adding 977 genes did (test 7f; `validation/young_fix_50reps.txt`).
- **What this test does not show.** Both arms are phylograms. Whether 1,000 genes in fFBD beat 23 genes in full-DNA FBD is test 7a.
- **Caveat.** The simulated genes evolve under models the analysis can fit, so model misspecification on real genes could make the gain smaller or larger.

### 7f. Partitioned branch lengths, with known true ages

*Data: phylograms from simulated DNA, trees 51 to 100 of test 7e (3,393 nodes).* On these 50 trees, nodes under 5 Ma came out +93% too old with 23 genes, against +60% with perfect branch lengths. The extra bias comes from the branch lengths, not from fFBD. One GTR+G4 model for genes that evolve at different rates makes short branches too long relative to long ones: on edges touching nodes under 5 Ma, +25% with 23 genes, +13% with 1,000 genes and +1% with perfect branch lengths. Those inflated short branches push young nodes older.

**Part 1: genes differ in rate (the data of test 7e).** Arms, all with the SE rule unless stated:

- **one model**: concatenated, one GTR+G4 (test 7e).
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

Scoring: `scripts/young_fix_summary.py` (`validation/young_fix_50reps.txt`) and `scripts/codon_test_summary.py` (`validation/codon_test_50reps.txt`), as in test 7e.

## 8. Large trees

### 8a. Convergence (passed)

*Data: simulated phylograms.* Two trees were simulated with the model of test 4b (`scripts/sim_study.py`) and an older root, to reach 1,153 living species with 599 fossils (root 177 Ma) and 2,478 living species with 1,170 fossils (root 194 Ma). Each tree has two chains of 10 billion proposals after 1 billion of burn-in, one from the true tree and one from the automatic starting tree (test 8d), with the exponential clock. Results: `validation/large_trees.txt`.

| Living species | Fossils | Nodes | Smallest node-age ESS of either chain | Node-age medians, chain 1 vs chain 2: median, 95% of nodes within, largest | Root (Ma), chain 1 / chain 2 |
|---|---|---|---|---|---|
| 1,153 | 599 | 1,152 | 1,193 | 0.76%, 4.1%, 13.2% | 172.9 / 172.5 |
| 2,478 | 1,170 | 2,477 | 1,034 | 0.80%, 4.0%, 14.1% | 185.4 / 185.8 |

- Each chain took about half an hour on one laptop core.
- The speciation, extinction, fossil sampling and clock rates have effective sample sizes above 1,200 and agree between chains to within 0.5%.
- The 95% intervals held the true age at 91.1 and 93.3% of nodes, and held the true root age on both trees (177 and 194 Ma).
- Agreement between the chains shows convergence, not accuracy. Against the truth, the mean error was 4.3 and 4.1 Myr. It is largest for old nodes in Myr and for young nodes relative to their age:

| Node age (Ma) | Mean error, Myr: 1,153 / 2,478 species | Mean signed error, Myr | Median error, % of the true age | True age in the 95% interval |
|---|---|---|---|---|
| 0-2 | 1.25 / 1.08 | +1.08 / +0.89 | 108 / 77 | 88 / 90% |
| 2-5 | 2.35 / 2.33 | +1.87 / +1.66 | 56 / 52 | 91 / 92% |
| 5-10 | 3.19 / 3.21 | +2.08 / +1.72 | 35 / 37 | 92 / 94% |
| 10-20 | 4.24 / 4.29 | +1.86 / +1.65 | 24 / 25 | 95 / 94% |
| 20-40 | 5.33 / 5.45 | +1.91 / +1.03 | 16 / 16 | 92 / 95% |
| 40-80 | 6.59 / 5.85 | +2.75 / +1.30 | 10 / 9 | 91 / 93% |
| >80 | 10.47 / 5.80 | +6.11 / +2.16 | 10 / 5 | 73 / 92% |

![Large simulated trees](validation/large_trees.png)

*Test 8a.* Left: two chains with different starts. Middle: fFBD ages against the true ages, with 95% intervals. Right: median error relative to the true age. Drawn with `scripts/plot_large_trees.py`.

### 8b. Crown, stem and daughter-stem rules (passed)

*Data: phylogram (small example, bears).* The rules restrict where a fossil may attach: only below the crown node (crown), never below it (stem), or below it but in neither of its two daughter crowns (daughter stem). They add no density term. Proposals that would break a rule are rejected, which leaves the target distribution as the unconstrained one restricted to the allowed states. Three checks:

1. **Exact conditioning test.**
    - **Setup.** On the small example (`examples/example_crown_stem.txt`), a run with a crown rule (FOSSIL_1) and a stem rule (FOSSIL_3) was compared with unconstrained runs, keeping only the samples where both rules held. There were 11 seeds per side and 100,001 samples each.
    - **Result.** The rules held in every sample of the constrained runs, and all quantities agreed within 1.4 standard errors (`validation/crown_stem_test_11seeds.txt`).
    - **Further checks.** A crown-only test with 2 seeds also agreed. `--check` runs, which validate the full state after every proposal, raised no error.
2. **Regression.** With no crown or stem rules, log and tree files are byte-identical to those of a build without the rules on the bears, with and without the phylogram.
3. **Daughter-stem rule, exact conditioning test.**
    - **Setup.** On the bears example (`examples/bears_daughter_stem.txt`), *Ursus abstrusus* was given the daughter stem of the node of *Ursus* + *Helarctos* (daughters: the *Helarctos* group and *U. arctos* + *U. maritimus*), and *U. spelaeus* the daughter stem of *U. arctos* + *U. maritimus* (daughters: the two living species). Runs with both rules were compared with runs without them, keeping only the samples where both held (`scripts/rule_filter_check.py`). There were 11 seeds per side, 50 million proposals and 10,000 samples each.
    - **Result.** The rules held in all 110,000 samples with the rule (9,521 of 110,000 unconstrained samples met them). All 20 logged quantities agreed within 1.7 standard errors. Both daughters were used: *U. abstrusus* sat on the *Helarctos*-group stem in 27% of samples and on the *arctos* + *maritimus* stem in 73% (`validation/daughter_stem_test_11seeds.txt`).
    - **Further checks.** An initial tree that breaks the rule is refused by ffbd and by the converter, and `--auto-start` builds a valid start. `--check-every-step` runs, which validate the full state (rules included) after every proposal, raised no error. With no daughter-stem rule, output is byte-identical to that of a build without the rule (15 settings).

### 8c. Speed

On one core of a laptop (Apple M3 Max, also running other jobs), the simulated trees of test 8a took 0.142 seconds per million proposals at 1,153 living species and 0.148 at 2,478: about 7.0 and 6.8 million proposals per second (100 million proposals, best of 3 runs, exponential clock, a tree printed every 5 million proposals). Each proposal recomputes only the terms it changes, so doubling the tree added 4% to the time. The other clocks took 0.156 (lognormal), 0.203 (gamma), 0.242 (autocorrelated lognormal) and 0.261 seconds (IGR) at 1,153 species.

**Choosing the clock on the large trees.** One stepping-stone run (`--ss 64`: 65 powers of 250 million proposals each, after a
burn-in of 1 billion; exponential clock) took 2.3 h on the tree of 1,153 living species and 2.5 h on the tree of 2,478, and
3.4 h with the lognormal clock on the tree of 2,478. Each run used one core of a cluster node (Intel Xeon E5-2650/2670 v3, about
2.5 million proposals per second, 2.9 times slower than the laptop core above). On the tree of 2,478 the exponential clock, the clock of
the simulation, fits better than the lognormal by 93 log units. On the tree of 1,153 two seeds differ by 10.5 log units: more than the
1 unit asked for in README, [Choosing the model](README.md#choosing-the-model), but far less than the difference between the clocks.
The settings of tests 5 and 6 (33 powers of 4 million proposals, about 1 minute per run here) pick the same clock (exponential, by 119
log units) but give marginal likelihoods 200 (1,153 species) and 440 log units (2,478) lower than the long runs: on trees of
thousands of species they are too short to estimate the marginal likelihood itself. Path sampling is not usable on these trees
(the mean log likelihood at the power 0 is about -5e9), so stepping-stone is the estimate. Values: `validation/large_tree_ss_timing.tsv`.

Writing trees to disk costs time, and more on larger trees. With a tree every 10,000 proposals, the default of `--tree-print`, the same runs took 0.198 and 0.265 seconds. On large trees, print trees rarely.

**Against UFBD (15 December 2026).** The U in UFBD stands for *unresolved* FBD, not for speed. Run times of the runs already done (`validation/ufbd_vs_ffbd_speed.txt`). UFBD ran on cluster nodes with 4 chains on 4 cores, stopped by its own rule (R-hat at most 1.01, ESS at least 400). fFBD ran on one laptop core, and its time includes the choice among 5 clocks (10 stepping-stone runs) and 2 chains of 500 million proposals.

| Data sets | UFBD lognormal, median | UFBD autocorrelated, median | fFBD, median | UFBD / fFBD |
|---|---|---|---|---|
| Test 6b, 80 simulated (DNA) | 46 min (longest 19 h) | 2.5 h (longest 36 h) | 20 min (longest 76 min) | 2.4 and 7.7 |
| Tests 5c and 5g, 588 simulated phylograms | 17 min (longest 7.8 h) | 51 min (longest 46 h) | 7 min (longest 76 min) | 2.4 and 7.2 |
| Bears | 10 min | 13 min | 5 to 6 min per chain of 2 billion proposals | about 2 |
| Vipers, one model | 13.5 h | not converged after 47.5 h | 5 to 6 min per chain | over 100 |
| Vipers, 13 partitions; cetaceans | not converged after 47.5 h (R-hat 1.10 and 1.82) | not converged after 47.5 h (R-hat 1.05 and 1.76) | 5 to 6 min per chain | |
| Large tree, 1,153 living species | not converged after 142.5 h, about 6 days (R-hat 1.08, ESS 54) | | about 30 min per chain (test 8a) | |

**Same hardware (15 December 2026).** fFBD was rerun on the same cluster nodes and data sets as UFBD, with 4 chains on 4 cores and the clocks closest to UFBD's (lognormal `ln` against UFBD's ucln; autocorrelated `acln` against gbm). Each fFBD chain ran a fixed 500 million proposals (simulations) or 2 billion (published data sets). Its node ages were then checked against UFBD's own stopping rule (R-hat at most 1.01, ESS at least 400). Results: `validation/ufbd_vs_ffbd_speed_same_hw.txt`, one row per run in `validation/ufbd_vs_ffbd_speed_same_hw_runs.tsv`, script `scripts/ufbd_speed_same_hw.py`.

| Test 6b data sets, clock | UFBD, median | fFBD, median | UFBD / fFBD | fFBD meets UFBD's rule | Scaled to ESS 400: UFBD / fFBD |
|---|---|---|---|---|---|
| 40 sparse, lognormal | 40 min | 3.7 min | 11.7 | 15 of 40 | 6.8 (fFBD faster in 39 of 40) |
| 40 sparse, autocorrelated | 124 min | 4.9 min | 22.9 | 1 of 40 | 3.1 (34 of 40) |
| 40 dense, lognormal | 61 min | 2.9 min | 21.7 | 22 of 40 | 15.5 (40 of 40) |
| 40 dense, autocorrelated | 163 min | 3.6 min | 47.7 | 2 of 40 | 19.3 (40 of 40) |

- **Per run, fFBD was 12 to 48 times faster** (medians), and faster in all 160 runs.
- **But at 500 million proposals it often had not converged by UFBD's strict rule,** above all with the autocorrelated clock (median smallest ESS 59 and 161; median largest R-hat 1.11 and 1.03). So the raw ratios flatter fFBD.
- **Scaled to the length needed for ESS 400,** assuming ESS grows in proportion to chain length, fFBD was still a median 3 to 19 times faster, and faster in 153 of 160 runs. This scaling cannot fix chains that disagree (largest R-hat up to 3.5 with the autocorrelated clock), so those runs need longer chains, not just more samples.
- **Published data sets:**
  - Bears: both programs took 10 to 13 minutes. fFBD's 4 chains of 2 billion proposals were far longer than needed (ESS above 6,700).
  - Vipers, one model: UFBD 13.5 h (lognormal); fFBD 17 and 24 min, converged.
  - Vipers, 13 partitions: fFBD 16 and 22 min, converged.
  - Cetaceans: fFBD lognormal 12.5 min, converged; fFBD autocorrelated did not converge (R-hat 1.55, ESS 23).
  - UFBD on the partitioned vipers and the cetaceans, and its autocorrelated vipers run, stopped at the 47.5-hour limit without meeting its stopping rule.

### 8d. Automatic starting tree (passed)

*Data: phylogram.* Without an `initial.nwk`, or with `--auto-start`, `scripts/ffbd_convert.py` builds the starting tree from the tree of living species, the fossil windows and the clade constraints:

- **Fossils.** Each fossil goes on the stem of the smallest constraint containing it, at its minimum age. Fossils on one stem are stacked from the smallest constraint up.
- **Crown-rule and daughter-stem fossils** go on the stem of the crown node's first child (a daughter crown node), which meets both rules.
- **Node ages** start at the mean path height of the tree's branch lengths, scaled to the initial root age. They are then pushed up 0.01 Myr above any child or fossil, and to the minimum of any node calibration.

The converter then runs the same checks as on a supplied tree. If the tree cannot be built, it stops with a message, for example when a constraint's living species are not a clade of the tree.

Tests, on the two simulated trees of test 8a (`validation/large_trees.txt`):

1. **Validity.** The automatic trees pass every check: 599 and 1,170 fossils, 458 and 860 clade constraints. A per-step consistency check (`--check-every-step`, 6,000 proposals) raised no error.
2. **Same answer.** One chain started from the true tree and one from the automatic tree. Node-age medians agree to 0.76 and 0.80% at the median, and the root ages to 0.5 and 0.4 Myr (test 8a).

### 8e. Clades of fossils only (passed)

*Data: no data and simulated phylograms.* A clade constraint may hold fossils only (README, Clades of fossils). The move `regraft_clade` moves such a clade as a whole to another branch of its parent constraint. Results: `validation/fossil_clade_checks.txt`.

- **Why the move is needed.** Without it the fossils stay together, but the clade never leaves its starting branch.
- **Cache check** after every proposal: no error with every clock (5), with estimated shift times (`free:2`), and with heated chains (heat on FBD or on FBD and data). Restart from a checkpoint byte-identical.
- **Start does not matter.** On `examples/example_fossil_clade.txt` (FOSSIL_1 and FOSSIL_3 form a clade inside the clade of A and B), two runs started with the fossil clade on the stem of A and B and two started with it on branch A (20 million proposals each) agree: stem of A and B 0.905 to 0.911, branch A 0.043 to 0.050, branch B 0.044 to 0.047; root age 19.14 to 19.23.
- **Simulation-based calibration.** `ffbd_sim` with `FFBD_SIM_FOSSIL_CLADE=1` keeps only trees in which FOSSIL_1 and FOSSIL_3 form a clade of their own (`sbc.py --fossil-clade`). SBC starts each chain at the true tree, so it tests that the moves are correct, not that they mix; the two tests above cover mixing.

| Setting | Replicates | Smallest p (chi-square, KS) | Result |
|---|---|---|---|
| Root conditioning, with data | 500 | 0.020, 0.036 | Passed |
| Root conditioning, no data | 1,000 | 0.025, 0.007 | Passed |
| Origin conditioning, with data | 500 | 0.018, 0.053 | Passed |

14 quantities each; Bonferroni threshold 0.0036.

- **No fossil clade: same output as without the option.** 24 settings without estimated shifts, and 14 settings with estimated shifts, heated chains or stepping-stone, are byte-identical to a build without fossil clades. `ffbd_sim` without the option writes the same files.
- **Automatic starting tree.** `ffbd_convert.py` builds each fossil-only clade (nested ones kept as clades) and hangs it, as one unit, on the stem of the smallest constraint with living species that holds it.

### 8f. Few, wide calibrations: chains that stay at their start (`--timescale-move`)

*Data: simulated phylogram.* In the comparison of dating methods on 150-species simulated trees with 3 to 8 wide calibrations, fFBD chains stayed near their starting ages for 2 billion proposals. Two chains from the same start agreed, so the two-seed check did not show it; the root-age ESS (about 8) did. Results: `validation/timescale_mixing.txt`.

**Test.** One such data set (Local bursts, 150 living species, `acln` clock, true root age 29.9 time units). Root prior uniform 23.9 to 89.7, and 7 more node brackets, each given as one fossil at its minimum plus hard node bounds (maximum up to 3.75 times the minimum). The inputs differ only in the starting tree: the same relative ages scaled to a root of 27 (low start) or 85 (high start). Two seeds per start with `--timescale-move`, 2 billion proposals each; the same inputs without it for contrast.

| Run | Start | Proposals | Root age, mean (95% interval) | Root-age ESS |
|---|---|---|---|---|
| Without the moves | 27 | 2 billion | 30.0 (28.0 to 32.2) | 40 |
| Without the moves | 85 | 2 billion | 85.4 (76.8 to 89.6) | 7 |
| `--timescale-move`, seed 1 | 27 | 2 billion | 75.4 (61.4 to 88.3) | 642 |
| `--timescale-move`, seed 2 | 27 | 2 billion | 75.5 (59.8 to 87.9) | 633 |
| `--timescale-move`, seed 1 | 85 | 2 billion | 75.5 (60.6 to 88.4) | 623 |
| `--timescale-move`, seed 2 | 85 | 2 billion | 75.5 (61.1 to 87.9) | 637 |
| No phylogram (`--no-data`), without the moves | 27 and 85 | 200 million | 73.5 and 73.9 (51 to 89) | 720 and 731 |

- **Without the moves the chains stay where they start.** Node ages of the low-start and high-start chains differ by 84% at the median.
- **With the moves all four chains agree.** Node ages from the two starts differ by 0.13% at the median (largest 0.64%), and every root-age ESS is above 600. The moves were accepted 27% (`timescale_tree`) and 28% (`timescale_clade`) of the time. The run took about 20% longer per proposal (122 against 100 seconds for 200 million).
- **The answer is far from the truth, and that is the model, not the sampler.** The posterior root (75.5) is two and a half times the true age (29.9). Without the phylogram the root is 73.5 to 73.9, and the default moves mix well there (ESS above 700). So the phylogram says almost nothing about the time scale of this tree: it fixes rate x time, and the fossils, bounds and priors decide the ages. They favour old ages here. The chains without the moves that started at 27 looked accurate only because they started near the true age.
- **Questions 5 and 6 are not affected in the same way.** 16 of their data sets (93 to 117 living species, 16 to 202 fossils, root prior 22% to 69% wider than its minimum) were rerun with the moves, 8 of them from starting trees near the young or old end of the root prior. Every chain passed the ESS check after 500 million proposals (root-age ESS 1,165 or more). In the 14 data sets whose chains in tests 5 and 6 had mixed (root-age ESS 250 or more), the dates match the ones reported there: median node-age difference 0.13% to 1.18%, root within 0.6%. That is the size of the difference between the two chains of a data set in tests 5 and 6 (0.1% to 1.7%). Two data sets of question 5 differ more, and both had chains in test 5 that mixed badly (root-age ESS 14 to 172): their root moved by 1.5% and 0.5% and the median node by 2.9% and 1.0%; the chains with the moves are better mixed (ESS 1,297 to 1,522). Four of the 16 data sets had needed 80 billion proposals without the moves. Details are in the separate simulation pipeline of tests 5 and 6 (not in this repository).

## 9. Rate diffusion: dates and fossil placement

Rate diffusion (`--rate-diffusion`) is a rate model for the tree prior. These tests check that it is sampled correctly, what it does to the dates and the fossil placements, and when marginal likelihood picks it. Its use for testing the rise and fall of clades, with its own tests (trends in simulated trees, the trees of Quintero et al. 2025), is on a separate page: [RISE_AND_FALL.md](RISE_AND_FALL.md).

### 9a. Calibration and code checks (passed)

*Data: no data and simulated phylograms.* `--rate-diffusion` links the skyline intervals: the log of speciation and of extinction takes a random step from one interval to the next, with an estimated spread (sigma) and drift (README, Rate diffusion through time). Results: `validation/rate_diffusion_checks.txt`.

**Code checks.** Without `--rate-diffusion`, the log and tree files are byte-identical to a build without the diffusion model in 32 settings (4 examples; default, no data, fixed shifts, `free:2` with 3 heated copies; gamma and exponential clocks). Cache check after every proposal: 10 runs (5 option sets, 2 clocks) and a run resumed from a checkpoint, no error. With the FBD density and the data off, the chain returns the priors: sigma mean 0.250 and sd 0.250 (prior 0.25 for both), drift sd 0.0500 (prior 0.05), variance of the standardized steps 0.98 to 1.02, oldest interval mean 0.099 (prior 0.1).

**Simulation-based calibration.** `ffbd_sim` draws sigma, the drift, the rate of the oldest interval and every step from their priors, then the tree and the phylogram (`sbc_sky.py --diffusion R,S`). 19 to 26 quantities, including the 2 or 4 diffusion parameters; chi-square and KS tests; Bonferroni threshold 0.05 divided by the number of quantities. Every run is listed:

| Run | `diffusion_hyper` | Replicates | Smallest p (chi-square, KS) | Threshold | Result |
|---|---|---|---|---|---|
| A: shifts 5 and 10; sigma ~ Exp(10), drift ~ Normal(0, 0.05) | rates fixed | 1,000 | 0.046, 0.013 | 0.0022 | Passed |
| B: shifts 5 and 10; sigma ~ Exp(3), drift ~ Normal(0, 0.1) | rates fixed | 1,000 | 0.0059, 0.012 | 0.0022 | Passed |
| C: shifts 4, 8 and 12; priors as A; no data | rates fixed | 1,000 | 0.0029, 0.0068 | 0.0019 | Passed |
| D: shifts 5 and 10; fossil sampling shared; sigma ~ Exp(10), no drift | rates fixed | 1,000 | 0.0002 (extinction, oldest interval), 0.18 | 0.0026 | Failed |
| D, new seeds | rates fixed | 907 (stopped) | 0.084, 0.12 | 0.0026 | Passed |
| A, new seeds | both | 1,000 | 0.051, 0.015 | 0.0022 | Passed |
| B, new seeds | both | 1,000 | 0.063, 0.12 | 0.0022 | Passed |
| C, new seeds | both | 1,000 | 0.0044, 0.056 | 0.0019 | Passed |
| **Repeat**, D, new seeds | both | 2,000 | 0.15, 0.091 | 0.0026 | Passed |

"Rates fixed": the move `diffusion_hyper` changes sigma or the drift with the rates of the intervals held fixed. "Both": it also changes them with the standardized steps held fixed and the rates rebuilt (the sampler as it is; see Mixing, below). In run D one quantity fell below the threshold, with no shape in its ranks. A repeat with new seeds found nothing in 907 replicates (stopped early). All four settings were also run with both ways and new seeds, with 2,000 replicates for D, decided before seeing any result. All passed; the quantity that had failed has p 0.69. The diffusion parameters themselves were uniform in every run (both ways: p 0.035 to 0.98).

**Mixing.** With the rates held fixed, a change of sigma or the drift is rarely accepted when sigma is small, so sigma can stay near zero for a long stretch of a run (in one of the 60 fits below, for about a fifth of it). Holding the standardized steps fixed instead moves sigma and the rates together. With both ways, on the 60 fits, the smallest effective sample size over 9 quantities (451 samples each) has a median of 270 (197 with the rates held fixed only) and a worst case of 37 (8); the lowest values left are root ages, not diffusion parameters.

### 9b. Dates and fossil placement on 60 simulated trees (no change)

**Design.** `scripts/diffusion_study.py` simulated 60 trees forward, 15 per scenario, with rates that change in 10 intervals of 10 Myr (root 100 Ma, fossil sampling 0.01, half of the living species sampled): 11 to 836 living species (median 122) and 9 to 752 fossils (median 93). No tree-size filter was used. Each tree was fitted three ways on the same 9 shift times, 40 million proposals each: constant rates, independent intervals, and diffusion.

Results: `validation/rate_diffusion_checks.txt` (dates) and `validation/rate_diffusion_placement.txt` (fossil placement, `scripts/diffusion_placement.py`).

**Dates.** Age error = mean |posterior median - true age| over the nodes, as a share of the root age (100 Myr); coverage = share of nodes whose 95% interval holds the true age.

| Scenario | Age error: constant, independent, diffusion | Coverage: constant, independent, diffusion | 95% width (Myr): constant, independent, diffusion |
|---|---|---|---|
| Constant rates | 0.043, 0.043, 0.043 | 0.93, 0.95, 0.95 | 23.1, 22.3, 23.2 |
| Speciation falls | 0.049, 0.052, 0.050 | 0.95, 0.94, 0.94 | 23.8, 24.3, 24.6 |
| Extinction rises | 0.044, 0.047, 0.045 | 0.94, 0.94, 0.94 | 22.1, 22.9, 22.8 |
| One sharp shift | 0.050, 0.051, 0.051 | 0.93, 0.94, 0.93 | 23.9, 24.1, 24.6 |

**How much the dates move between rate models.** Difference between the posterior median ages of the diffusion fit and the constant-rate fit, node by node, as a share of the root age:

| Scenario | Nodes | Median absolute difference | 95th percentile | Mean (diffusion older if positive) |
|---|---|---|---|---|
| Constant rates | 1,545 | 0.003 | 0.019 | -0.003 |
| Speciation falls | 2,716 | 0.011 | 0.044 | +0.011 |
| Extinction rises | 1,891 | 0.005 | 0.026 | +0.004 |
| One sharp shift | 3,837 | 0.011 | 0.056 | +0.008 |

**Fossil placement.** The placement of a fossil is the set of living species of the smallest clade that holds it and at least one living species. It is correct in a posterior tree when that set is the same as in the true tree. 8,161 fossils in the 60 trees; the first 20% of the tree samples dropped.

| Fit | Mean posterior probability of the true placement | Most probable placement is the true one |
|---|---|---|
| Constant rates | 0.581 | 0.647 |
| Independent intervals | 0.584 | 0.657 |
| Diffusion | 0.579 | 0.649 |

Per tree, the mean probability of the true placement under diffusion minus that under constant rates ranged from -0.034 to +0.032 (mean -0.002).

- **Dates.** The three rate models give the same age error and coverage in every scenario. Where speciation truly changed, the diffusion fit moved node ages by about 1% of the root age, mostly older; the age error did not change.
- **Fossil placement.** The same under the three rate models.
- Diffusion does not make dates or placements better in these simulations: the fossils and branch lengths, not the rate model, drive them. What it adds for dating is a rate model that can follow changing rates with few parameters, chosen by fit (9c).

### 9c. Choosing diffusion by marginal likelihood

The three rate models were compared on each of the 60 trees by stepping-stone sampling with the powers on the FBD density (`--ss 100 --ss-power fbd --ss-gens 500000`), with two seeds; the model with the highest mean of the two seeds is picked. Per-tree values: `validation/rate_diffusion_model_choice.tsv`.

| True scenario | Constant picked | Independent intervals picked | Diffusion picked | Median log Bayes factor, diffusion against independent | Diffusion against constant | Both seeds pick the same model |
|---|---|---|---|---|---|---|
| Constant rates | 12 | 1 | 2 | +3.5 | -0.7 | 11 of 15 |
| Speciation falls | 1 | 0 | 14 | +4.5 | +1.5 | 9 of 15 |
| Extinction rises | 8 | 2 | 5 | +2.8 | -0.7 | 8 of 15 |
| One sharp shift | 2 | 5 | 8 | +1.7 | +11.9 | 14 of 15 |

- **Diffusion against independent intervals.** Diffusion had the higher marginal likelihood on 52 of 60 trees. Independent intervals won mainly with one sharp shift on large trees (4 of the 5 trees above 360 living species), where a jump is not a gradual change.
- **Diffusion against constant rates.** Constant rates were picked on 12 of 15 constant-rate trees, by a small margin (median 0.7 log units): with sigma near zero, diffusion is nearly the constant model. Diffusion was picked on 14 of 15 trees where speciation falls.
- **Noise.** The two seeds picked the same model on 42 of 60 trees. The largest difference between seeds had a median of 1.3 log units on the 35 trees of up to 150 living species (largest 5.7), and of 7.9 on the 25 larger trees (largest 67). 100 powers are too few for trees of several hundred species (README, Choosing the rate model), so the picks on the large trees are weak evidence.

**Limits of test 9.** The shift times are fixed; diffusion with estimated shift times is not implemented. All lineages share the rates at any one time. 15 trees per scenario, with one set of true values per scenario. The rate changes simulated here are moderate; larger changes may move dates more.

## 10. Tip dating against full total-evidence FBD

*TD-fFBD: tip dating in fFBD (fossils with morphological characters dated as tips).*

*Data (default): the tree of the living species from genomic data (a phylogram with bootstrap errors,
fixed) and a morphological matrix; not a total-evidence matrix. TD-fFBD reads the characters (exact Mk likelihood) and moves the
fossils on the fixed tree. The reference, RevBayes total-evidence FBD, gets the alignment and the matrix, with the same fixed
tree of living species.* Design and options: [TIP_DATING.md](TIP_DATING.md).

### 10.0. The default: fossils move on the fixed tree of living species

**The morphology likelihood.** At the same tree and parameters TD-fFBD's log-likelihood of the characters equals RevBayes'
(`dnPhyloCTMC`, Mk + G4, `coding="variable"`): bears -458.20063 in both; the reduced Tetraodontiformes matrix of 10d (9 states,
ambiguous cells) -3844.9258 and -3844.926. A run that recomputes everything after every step (`--check-every-step`) agrees with
the cached values for all 9 combinations of DNA and morphology clocks, with heated chains and after a resume (`tests/run_tests.sh`).

**Exact check of moving fossils** (`validation/tipdate_free_exact/`). A tree of 4 living species and one fossil with
characters, fixed living topology; the posterior probability of each placement of the fossil (each branch, as a tip or a sampled
ancestor) by numerical integration over all ages and branch lengths, against TD-fFBD's MCMC (2e7 steps). Two fossil ages: every
placement within 1.4 standard errors of the exact value (for example sampled ancestor on branch D: 0.602 exact, 0.603 TD-fFBD; on the
AB branch at a second age: 0.631 and 0.632).

**Relaxed morphological clock with moving fossils.** With `--morph-clock igr` or `ln`, each node of the full tree that is not a
branch of the morphology tree keeps a rate, so that a fossil move can make it a branch; its prior term is part of the clock
prior. These rates are drawn from their prior (Gibbs move `morph_aux_rates`, and redrawn in the moves of the clock mean and
variance), and `morph_sigma_rates` changes the variance and all branch rates together, each keeping its placement in the clock
distribution. Checks: with no data, on Acanthuriformes (82 living species, 32 fossils), the variance follows its prior,
Exponential(10), mean 0.1: 0.094 and 0.118 (two chains of 4e7 steps); the lognormal clock, prior mean 0.33: 0.29 and 0.31; on a
tree of 4 living species and 2 fossils: 0.100 and 0.101. The full recompute after every step agrees (relaxed clocks, moving and
placed fossils); resuming from a checkpoint works; `tests/run_tests.sh` passes.

**Simulations with a relaxed morphological clock** (`validation/tipdate_sim_relaxed_morph_clock.tsv`; TD-fFBD 2 chains per
set, 4 in one set, of 1e8 to 4e8 steps; every clade age has ESS 236 or more and the chains' fossil placements differ by at most 0.09;
against the true ages and fossil placements and against RevBayes). (a) The 10 strict-clock sets below with `--morph-clock igr`, 278
clades: coverage 97.5%, mean error 0.92 Ma, probability of the true fossil placement 0.67; RevBayes (strict clock): 97.1%, 0.92 Ma,
0.67; same most probable placement as RevBayes for 145 of 147 fossils, medians 0.08 Ma apart on average; clock variance 0.04 to 0.13
over the 20 chains. (b) 10 sets simulated with a lognormal morphological clock (`scripts/sim_te.py --morph-sigma 0.5`, seeds
301-310), `--morph-clock ln`, 262 clades: coverage 95.8%, mean error 0.94 Ma, probability of the true fossil placement 0.67; RevBayes
with the same clock (`te_fbd.sh` with `MCLOCK=ln`): 97.3%, 0.93 Ma, 0.67; same most probable placement for 137 of 143 fossils,
medians 0.07 Ma apart; sigma 0.12 to 0.77 (true 0.5, median 0.44). (c) The sets of (b) with the characters of only a quarter
of the living species kept, as in real data (`scripts/tipdate_subset_morph.py`): clock sigma 0.11 to 0.76 over the 20 chains
(true 0.5; median 0.31, under the Exponential(3) prior with few branches carrying characters); coverage 98.1%, mean error 1.25
Ma, mean bias -0.12 Ma, probability of the true fossil placement 0.44; RevBayes: 98.5%, 1.27 Ma, -0.18 Ma, 0.47; same most
probable placement for 124 of 143 fossils, medians 0.19 Ma apart. All 10 crowns fall inside the 95% interval in every part,
for both programs. The ESS and chain checks above are TD-fFBD's. RevBayes reaches an ESS of 200 for every clade age in 7 of the 10
sets of (a), 2 of (b) and 2 of (c) (lowest 50, 96 and 34), and the fossil placements of its chains differ by up to 0.59, 0.54 and
0.89, so the comparison with RevBayes is weakest in (c). On the sets where RevBayes reaches 200: (a) medians 0.09 Ma apart, same
most probable placement for 97 of 98 fossils; (b) 0.08 Ma, 21 of 22; (c) 0.18 Ma, 27 of 29 (each set: `validation/tipdate_sim_convergence.tsv`).

**Groups of fossils.** Fossils with shared characters can form a group that moves only by breaking up, which their characters
resist, so moves of one fossil at a time can leave it in place. TD-fFBD also moves a whole clade of fossils
(`regraft_fossil_clade`), and `scripts/tipdate_chain_check.py` compares the fossil placements of the chains (it flags any
fossil whose placements differ by more than 0.2 between chains). Checks of this move: on a tree of 4 living species and 2 fossils
(`validation/tipdate_fossil_clade_check.tsv`), long runs with and without it give the same posterior (probability that the two
fossils form a clade 0.096 and 0.096 with characters, 0.020 and 0.020 without; total variation distance between the two
topology distributions 0.011 and 0.012, as between two chains of the same run, 0.012 to 0.021;
`validation/tipdate_free_exact/fossil_clade_check.py`); the full recompute after every
step agrees with the cached values; `tests/run_tests.sh` passes. On the simulations below the chains agree on every fossil placement
in all 10 sets.

**10 simulated data sets** (the sets of 10b). Both programs get the true tree of the living species, fixed, as a genomic tree
would be, and move the fossils; TD-fFBD 2 chains of 1e8 steps, RevBayes 2 to 4 chains.
Scored on the 278 clades of living species (`validation/tipdate_sim_free_clade_ages.tsv`, `validation/tipdate_sim_free_fossils.tsv`):

| | Coverage of 95% HPD | Mean error | Crown: in HPD | Crown: bias | HPD width |
|---|---|---|---|---|---|
| TD-fFBD, fossils move (default) | 96.8% | 0.92 Ma | 10 of 10 | -0.8 Ma | 4.8 Ma |
| RevBayes total-evidence FBD | 97.1% | 0.92 Ma | 10 of 10 | -0.9 Ma | 4.8 Ma |
| TD-fFBD, fossils placed, exact likelihood | 97.5% | 0.74 Ma | 10 of 10 | -0.2 Ma | 4.1 Ma |
| TD-fFBD, fossils placed, profile curves | 91.4% | 0.97 Ma | 9 of 10 | +1.4 Ma | 4.1 Ma |

The placed rows get the true fossil placements, which no real analysis has; they show the cost of not knowing them. The TD-fFBD and
RevBayes medians are 0.06 Ma apart on average (median 0.03 Ma), and every RevBayes median is inside TD-fFBD's 95% interval. Over the
147 fossils, the probability of the true placement (the branch of the living tree the fossil attaches to) is 0.68 in TD-fFBD and 0.67 in RevBayes,
the same placement is the most probable for 144 of 147, and the probability of being a sampled ancestor differs by less than 0.01 on average.
In every set the pooled effective sample size of every clade age in TD-fFBD is at least 252, and the placement probabilities of its two chains
differ by at most 0.09 (total variation). RevBayes reaches 200 for every clade age in 7 of the 10 sets (lowest 50), and the placement
probabilities of its chains differ by up to 0.59. On those 7 sets alone the medians are 0.06 Ma apart, the same placement is the most
probable for 95 of 98 fossils, and the probability of the true placement is 0.66 in both (each set:
`validation/tipdate_sim_convergence.tsv`).

**Bears** (software check only: their only DNA is cytb, one mitochondrial gene, so their tree of living species is not a
genomic tree). RevBayes with the same fixed
tree of living species and the Ursinae constraint (`rb_bb` columns of `validation/tipdate_bears_ages.tsv`): the 7 clades of living
bears are 0.20 Ma apart on average, at most 0.66 Ma, and every RevBayes median is inside TD-fFBD's interval. The probability that each fossil sits where the combined tree puts it differs by 0.01 on average (at most 0.05; the 12 fossils with characters), and the probability that it is a sampled ancestor by 0.01 (at most 0.05; all 14 fossils) (`validation/tipdate_bears_free_fossils.tsv`). TD-fFBD 2 chains of 1e8 steps.

Tests 10a and 10b below use the placed-fossil option (`--fossils placed`).

### 10a. Bears: fFBD against RevBayes on the same matrix and model

Data: RevBayes total-evidence tutorial data: cytb of 8 living and 2 ancient-DNA bears, 62 binary characters of 18 taxa,
14 fossils, 2 of them without characters. Same model in both programs: origin ~ Uniform(37, 55), speciation, extinction and
fossilization ~ Exponential(10), rho = 1, cytb by codon position (GTR+G4 each) under an exponential relaxed clock, Mk+G4 on
the variable characters under a strict clock with rate ~ Exponential(1), one age per fossil (the midpoint of its range,
test 3b). The topology is the maximum-likelihood tree of the combined matrix (IQ-TREE, with the tutorial's Ursinae
constraint), rooted on Zaragocyon.

- TD-fFBD: 2 chains of 1e8 proposals, 19 s each (`examples/bears_tipdate_input.txt`, `--clock exp --morph-clock strict`).
- RevBayes 1.3.2 (`scripts/te_fbd.Rev`): 2 chains with the topology estimated within the constraint, and 2 with the topology
  of the living species fixed; 200,000 generations each, about 2.5 h per chain; ESS above 600 for every logged parameter;
  the 4 chains agree.

Results (`validation/tipdate_bears_ages.tsv`, `validation/tipdate_bears_fossils.tsv`, figure
`validation/tipdate_bears_ffbd_vs_revbayes.png`):

- Median ages of the 7 clades of living bears: on average 0.57 Ma from RevBayes (topology estimated), at most 1.95 Ma
  (the giant panda split: TD-fFBD 15.8 Ma, 95% HPD 13.0-19.9; RevBayes 17.7, 11.6-33.8). Every RevBayes median is inside TD-fFBD's
  95% interval. The intervals are about as wide (median width ratio 1.14), except at the giant panda split, where TD-fFBD's is
  narrower.
- Age of the whole tree, fossils included: 35.6 Ma in TD-fFBD, 35.55 in RevBayes.
- DNA clock rate: 0.0273 in TD-fFBD, 0.0277 in RevBayes.
- Fixing the topology of the living species in RevBayes changes nothing (the two RevBayes settings agree to 0.2 Ma).

What does not match:

- **The morphological clock rate.** TD-fFBD estimates 0.003 changes per character per My, RevBayes 0.038. Ten edges of the
  morphology phylogram have a maximum-likelihood length of 0 and a bootstrap error at the floor (1/62), which makes them
  look far more certain than they are: the exact likelihood of the Tremarctos edge falls by only 4 log units between length
  0 and RevBayes' 0.34, where the Normal term falls by about 220. The low rate is offset by the times, so the ages still agree.
  The exact morphology likelihood curves (`--morph-likelihood profile`, TIP_DATING.md)
  give a rate of 0.022 and ages 0.70 Ma from RevBayes on average (6 of 7 RevBayes medians inside the intervals), with
  intervals 25% narrower; on the simulations (10b) they do better than the Normal term.
- **Sampled ancestors.** TD-fFBD keeps the fossils where the combined analysis put them, while RevBayes moves them, and several
  fossils that RevBayes often makes sampled ancestors sit elsewhere in its trees (for example Ursavus brevirhinus: a sampled
  ancestor in 85% of RevBayes' trees, but at TD-fFBD's position in only 25%). Fossils that stay put agree: Arctodus and Ursus
  spelaeus (ancient DNA) are never sampled ancestors in either program (with the zero-length rule of TIP_DATING.md).

### 10b. Simulated data sets with known true ages (placed fossils)

Scripts and results: `scripts/sim_te.py`, `validation/tipdate_sim_ffbd_vs_truth.tsv`, `validation/tipdate_sim_clade_ages.tsv`. 10 data sets simulated under the
model of `scripts/te_fbd.Rev`: FBD with origin 40 Ma, speciation 0.16, extinction 0.08, fossilization 0.04, every living species
sampled (22 to 39 living species, 8 to 22 fossils with one age each, 4 to 17 of them sampled ancestors); 1,500 bp of one gene,
GTR+G4 per codon position, exponential relaxed clock with mean rate 0.01; 80 variable binary characters for every taxon, Mk+G4,
strict clock with rate 0.05. TD-fFBD and RevBayes get the true topology (fixed fossil positions in TD-fFBD; in RevBayes the topology of
the living species is fixed and the fossils are placed by the MCMC). Scored on the 278 clades of living species against the
true ages:

| | Coverage of 95% HPD | Mean error | Crown of the living species: in HPD | Crown: bias |
|---|---|---|---|---|
| TD-fFBD, Normal morphology terms | 92% | 1.24 Ma | 6 of 10 | +4.1 Ma |
| TD-fFBD, exact morphology likelihood curves | 91% | 0.97 Ma | 9 of 10 | +1.4 Ma |

With the curves, TD-fFBD called 84% of the true sampled ancestors and 90% of the true fossil tips right (posterior above or below
0.5). Each TD-fFBD run took about a minute. The same sets with the default (fossils move) and against RevBayes are in 10.0 (278
clades).

### 10c. Tetraodontiformes: published data against published ages

Data: Bannikov et al. 2017, J. Syst. Palaeontol. 15: 129-146, doi:10.1080/14772019.2016.1149115: 96 living species, 37 fossils, 12,936 bp of exons and 1,712 bp of 16S, 210 characters.
Compared with the published ages of Troyer et al. (2022), with Plectocretacicus (their 500 posterior trees). Not like for like:
Troyer et al. used a larger matrix.

**Clocks and rate model**, chosen by marginal likelihood (stepping-stone, two seeds each; higher is better): autocorrelated lognormal
DNA clock, lognormal morphological clock and a character rate with a trend through time (-3327.6; same clocks with one mean rate
-3341.8; next DNA clock, gamma, -3335.4), and speciation, extinction and fossil-sampling rates that change at 5.333, 23.03, 33.9, 56 and 66 Ma:

| Rates through time | log marginal likelihood (two seeds) |
|---|---|
| **shifts at 5.333, 23.03, 33.9, 56 and 66 Ma** | **-1395.3, -1397.2** |
| one free shift | -1400.6, -1407.5 |
| two free shifts, speciation and extinction only | -1409.9, -1417.7 |
| one free shift, speciation and extinction only | -1422.2, -1435.2 |
| constant | -1428.8, -1434.2 |

Models with two or more free shifts of all three rates have higher values (-1361 with two, up to -1291 with five), but they are left out: the
fossils have point ages, many of them the same, and two shifts close in around a shared age, so the value keeps rising with every shift added (README, [The skyline model](README.md#the-skyline-model-rate-changes-through-time)).

**Default (fossils move)**, on a tree of the living species from DNA only (maximum likelihood on the 95 species with DNA, topology
constrained to Troyer's majority tree) and with Troyer's fossil constraints (all fossils inside Tetraodontiformes; Bolcabalistes with Monacanthidae; Zignoichthys with Molidae; Protobalistum and Spinacanthus with Ostracioidea; Balkaria with Tetraodontoidea). Four chains of 860 to 1,000 million steps, each with four
heated copies: every clade age has an effective sample size of at least 391, the root medians are within 0.6 Ma, and no fossil placement differs
(largest distance between chains 0.04).

- **Fossil placements.** 19 of 37 fossils have the same most probable placement as in Troyer's 500 trees. Of the 18 fossils that differ, 8 go deeper in TD-fFBD, on a stem rather than inside a crown, so they no longer date that crown: Eolactoria, Oligolactoria and Proaracana on the stem of Ostraciidae + Aracanidae (Troyer: stem Ostraciidae or stem Aracanidae), Eospinus on the stem of Balistidae + Monacanthidae (stem Monacanthidae), and Eotetraodon, two Archaeotetraodon and Sphoeroides hyperostosus on the stem of Tetraodontidae + Diodontidae (stem or crown Tetraodontidae). The 5 Eocene diodontid fossils (Heptadiodon, two Prodiodon, Pshekhadiodon, Zignodon) go to the stem of Molidae (stem Diodontidae). Eomola goes from the stem of Molidae
  to that of Tetraodontidae + Diodontidae, and Balkaria from that stem to the stem of Diodontidae; Eoplectus has no clear placement in either analysis
  (probability 0.52 and 0.32), and Prohollardia and Carpathospinosus go inside Triacanthodidae (its stem in Troyer).
- **Ages.** Crown Tetraodontiformes 95 Ma (95% HPD 82-107) against Troyer's 104 Ma (92-144). The intervals overlap for 70 of the 88 clades of living
  species found in both analyses (the 88 include the node joining the outgroup Antigonia to Tetraodontiformes; the root with fossils is left
  out). TD-fFBD is younger for 67 of the 88 and 7.0 Ma younger on average (median absolute difference 6.8 Ma). All 18 clades without overlap are inside Tetraodontidae, Monacanthidae and Diodontidae: crown Tetraodontidae 33 Ma
  against 66, crown Monacanthidae 27 against 56. The placed-fossil runs below show how much of the difference comes from the placements of the fossils.
- **Other rate models.** With one free shift, the next best model, 19 of 37 fossils again have Troyer's placement, and the crown is 88 Ma (79-99).
- **Not matched:** Troyer's larger matrix, their Ctenoplectus constraint (not in this matrix), their fossil-only clade Plectocretacicoidea (not
  used here), and their outgroups and root prior.

**Placed-fossil option** (`--fossils placed`): every fossil is held at a given placement and only the ages are estimated, with the same clocks and rate
model as above. Four chains of 4,000 million steps for each set of placements: every clade age has an effective sample size of at least 2,450
(published placements) and 600 (maximum-likelihood placements), and the chain medians of the crown age are within 1.1 and 1.6 Ma.
Both topologies also hold Ostracion tuberculatus, a living species with characters but no DNA.

- **Fossils at the published placements** (Troyer's majority-rule tree: 33 of 37 fossils are at their most probable placement in the 500 trees, and the
  other 4 have a probability of 0.50 or less there). Crown 101 Ma (95% HPD 88-114) against Troyer's 104 Ma (92-144). The intervals overlap for
  81 of the 88 clades, and TD-fFBD is younger for 57 (3.3 Ma on average; median absolute difference 4.6 Ma). Crown Tetraodontidae is 46 Ma
  (33 with the fossils moving; Troyer 66) and crown Monacanthidae 30 Ma (27; 56). Of the 18 clades without overlap in the default, 7 remain:
  5 inside Monacanthidae, 1 in Tetraodontidae and 1 in Diodontidae. About half of the age difference of the default therefore comes from
  where the fossils are; the rest, largest in Monacanthidae, does not.
- **Fossils where a maximum-likelihood tree of the DNA and the characters together puts them** (17 of 37 at Troyer's most probable placement).
  Crown 133 Ma (108-160), Diodontidae 51 Ma against Troyer's 21, Triacanthodidae 76 against 21 and Ostraciidae 79 against 41: that tree puts
  Eocene and Oligocene fossils inside these crowns. The intervals overlap for 69 of the 88 clades, and TD-fFBD is 8.1 Ma older on average.
  A single best tree is not a safe source of fossil placements.

![Tetraodontiformes, ages and fossil placements against Troyer et al.](validation/tipdate_tetraodontiformes_clades_vs_troyer.png)

*Test 10c* (`scripts/tipdate_figure.py`). A: medians and 95% intervals of 88 clades of living species. B: each fossil at the probability of its best placement in
Troyer's trees, there and in TD-fFBD (points moved slightly apart).

![Tetraodontiformes, time trees with fossils](validation/tipdate_tetraodontiformes_three_trees.png)

Result files: 12 groups, `validation/tipdate_tetraodontiformes_vs_troyer.tsv` (Troyer et al., TD-fFBD with the fossils moving, and the two placed-fossil runs); fossil placements, `tipdate_tetraodontiformes_places.tsv` (`tipdate_tetra_places.py`); all clades, `tipdate_tetraodontiformes_clades_vs_troyer.tsv` (`compare_tipdate.py`). Trees: `tipdate_three_trees.py`, Troyer's 500 trees pruned to the same taxa.

### 10d. The same matrix, reduced, against RevBayes

Full total-evidence FBD in RevBayes (`scripts/te_fbd.Rev`) on a reduced version of the Bannikov et al. (2017) matrix: 30 living
species, all 37 fossils, 744 bp, 210 characters. RevBayes ran to convergence (effective sample size at least 200 for every clade age;
its chains agree on the best placement of all 37 fossils). TD-fFBD: 4 chains.

- **Placements:** the same best placement for 34 of 37 fossils, and within one node for all 37. The two programs' distributions of placements
  overlap by 0.94 on average (1 = identical).
- **Ages:** the medians of the 29 clades of living species differ by 1.20 Ma on average (largest 4.3 Ma); TD-fFBD is 0.76 Ma younger.
- **Shared fossil ages:** the matrix has fossils that share one age, which distorts RevBayes (10f); 10f repeats this comparison
  with tie-free ages.
- **Limit:** all chains of both programs started from the same tree, so this test cannot show a chain stuck near its start.

### 10e. Acanthuriformes: published data on a DNA-only tree, against the published MrBayes analysis

Data: Santaquiteria et al. (2026), Nature Communications, "Ecological and genomic signatures of the convergent evolution of
planktivory in fossil and living reef fishes over deep time": the matrix of their MrBayes tip-dating analysis (82 living species,
32 fossils, 90,712 bp of exons and 1,463 bp of 12S/16S, 107 morphological characters) and their posterior trees (100 trees).
Their exon matrix gives no gene boundaries, so the DNA is partitioned by codon position (3 parts) plus 12S/16S.

TD-fFBD, default mode: the tree of the living species is the maximum-likelihood tree of the DNA alone (IQ-TREE, partitioned by
codon position, rooted on Luvarus), fixed; the fossils move, read from the characters, within the published clade constraints;
root ~ Uniform(55.8, 64), rho = 0.94; 4 chains of 1e9 steps, each with four heated copies. Also on the published topology (4 chains).
Not like for like: MrBayes estimates the whole topology from DNA and morphology together, under one set of branch rates for both.

**Clocks and rate model**, chosen by marginal likelihood (stepping-stone, two or three seeds each): gamma DNA clock, lognormal morphological clock and a
character rate with a trend through time (-1446.8; same clocks with one mean rate -1460.9; next DNA clock, exponential, -1455.2). For the
rates through time: constant -915.4, one free shift -874.8, two -865.9, three -859.3, four -858.8, fixed shifts at 5.333, 23.03, 33.9 and 56 Ma -886.9.
We used three free shifts (a fourth adds 0.5).

Results (clades of living species found in both analyses; 2 clades hold a species missing from the MrBayes trees):

| TD-fFBD run | clades | 95% HPDs overlap | MrBayes median inside TD-fFBD HPD | mean difference | median absolute difference | crown Acanthurinae | crown Naso |
|---|---|---|---|---|---|---|---|
| DNA-only tree | 79 | 79 | 78 | -1.0 Ma | 0.8 Ma | 47.6 Ma (42.8-54.9) | 16.7 Ma (9.3-30.5) |
| published topology | 79 | 79 | 78 | -1.1 Ma | 0.9 Ma | 46.8 Ma (41.6-53.3) | 13.3 Ma (9.2-19.3) |
| MrBayes (Santaquiteria et al. 2026) | | | | | | 47.3 Ma (41.1-56.0) | 16.3 Ma (12.0-22.8) |

Root: 63.5 Ma in TD-fFBD, 63.8 in MrBayes. Files: `validation/tipdate_acanthuriformes_vs_mrbayes.tsv`,
`validation/tipdate_acanthuriformes_her_topology_vs_mrbayes.tsv`.

- **Chains.** On each topology the four chains agree on every fossil placement (largest distance 0.10;
  `validation/tipdate_acanthuriformes_chain_check_dna.tsv`, `_her.tsv`), and every clade age has an effective sample size of at least 1,400.
- **Fossil placements** (`validation/tipdate_acanthuriformes_fossil_places.tsv`). 28 of 32 fossils have the same most probable placement as in MrBayes, on both
  topologies, among them Caprovesposus and Glarithurus, inside crown Acanthurinae in both programs (probability 0.59 and 0.54 in TD-fFBD on the DNA-only
  tree, 0.49 and 0.50 in MrBayes). The other 4 have no strong placement in MrBayes: Protozebrasoma and the two Tauichthys, on the stem of Acanthurinae (0.50),
  against the stem of Acanthuridae (0.89); Acanthuroides, on the stem of Naso (0.46), against the stem of Acanthuridae (0.58).
- **Other rate models.** Two of the three shifts bound the age of the richest fossil bed (medians 48.7 and 50.1 Ma; 22 of the 32 fossils are 48.5 to 50.5 Ma old). The
  results do not depend on them: with one shift or constant rates, 28 of 32 fossils again have MrBayes's placement, the intervals overlap for 78 and 79 of 79 clades, TD-fFBD is
  2.0 and 3.3 Ma younger on average, and crown Acanthurinae is 48.4 (42.4-54.4) and 45.9 Ma (22.3-55.2).
- **What the characters add.** Without the characters, with the fossils placed by the clade constraints only, 10 of 32 fossils have MrBayes's placement and crown
  Acanthurinae is 37.5 Ma (24.1-50.5).

![Acanthuriformes, ages and fossil placements against MrBayes](validation/tipdate_acanthuriformes_vs_mrbayes_3ways.png)

*Test 10e* (`scripts/tipdate_figure.py`). A and B: medians and 95% intervals of the 79 clades, on the DNA-only tree and on the published topology. C: each fossil at the
probability of its best placement in the MrBayes trees, there and in TD-fFBD (points moved slightly apart).

![Acanthuriformes, time trees with fossils](validation/tipdate_acanthuriformes_three_trees.png)

*Test 10e, time trees* (`scripts/tipdate_three_trees.py`): MrBayes; TD-fFBD on the DNA-only tree; the DNA phylogram it dates. Each
time tree is the majority-rule consensus plus compatible clades (as MrBayes `sumt contype=allcompat`) with median ages; fossils in
red, dots for sampled ancestors, numbers for clades under 95%.

![Acanthuriformes on the published topology](validation/tipdate_acanthuriformes_her_topology_trees.png)

*Test 10e, published topology*: MrBayes; TD-fFBD; the DNA phylogram on that topology.

**The DNA-only tree** (IQ-TREE, partitioned by codon position, rooted on Luvarus) differs from the published topology in 4 of 80 clades, all
weakly supported by the DNA (ultrafast bootstrap 11-84%; the other 76 clades: median 100%), among them the root of Naso
(Naso tergus sister to the other 19 species: ultrafast bootstrap 11%, SH-aLRT 75;
`validation/tipdate_acanthuriformes_dna_tree_support.tsv`).

### 10f. TD-fFBD against RevBayes on the same inputs: ages and fossil placements (December 2026)

*Convergence. The stop rule for RevBayes is an effective sample size of at least 200 for the posterior, the root age and every clade age,
and the same most probable placement for every fossil in both chains. Of the 148 sets compared, RevBayes met it in 45 and ran out of its run limit in 99; 4 were still running on 26 December 2026
(two with 6,000 bp and both with 55-70 living species) and are scored as they stood. TD-fFBD's clade ages have an effective sample size of at least 200 in 147 of the 148 sets (163 in the other,
one with a wrong model). Each set: `validation/td_convergence.tsv`.*

**In short.** On the 112 simulated sets with both kinds of data (steps 1 to 3; 2,910 clades, 1,620 fossils), the median clade ages of the two programs are 0.12 Ma apart on average and 95% of the fossils have the same most probable
placement. Against the truth, the 95% age intervals hold 93.5% of the true ages in TD-fFBD and 93.7% in RevBayes, and the true fossil placement gets probability 0.57 in both. On the 28 of these sets where RevBayes met the stop rule the agreement is
closer: 0.07 Ma, 98% of the fossils, 94.3% and 94.6%, 0.64 in both.

Both programs get the same inputs: the same fixed tree of living species, the same alignment and morphological matrix, the same
priors, and fossils free to move. TD-fFBD's tip dating (TD-fFBD below) uses its defaults; RevBayes runs full total-evidence FBD
(`te_fbd.Rev`) with heated chains, every chain started with the fossils in wrong placements. We score the ages of the clades of living
species and the placement of every fossil (each branch, as a tip or as a sampled ancestor), and, on simulated data, both against the
truth. Data files: `validation/td_*.tsv`; figure: `scripts/tipdate_td_figure.py`.

**Fossils of the same age distort RevBayes.** Many fossils of one bed share one age. With them, RevBayes's FBD places fossils of
equal age above one another as sampled ancestors far more often than its prior allows, even with no data at all (Acanthuriformes,
no data: living-clade ages 13.3 Ma apart from TD-fFBD, fossil placements 0.57 apart). Ages made different by at most 0.002 Ma remove
the effect (0.09 Ma and 0.012). Every comparison below uses such tie-free ages in both programs (10d used the tied ages).

**Step 1: one part of the data at a time** (10 simulated sets; Acanthuriformes, 30 living species and 32 fossils; Tetraodontiformes,
30 living species and 37 fossils). TD-fFBD minus RevBayes: mean absolute difference of the median clade ages, and mean difference of
the fossil placements (total variation, 0 = identical, 1 = no overlap):

| Data | 10 simulated sets | Acanthuriformes | Tetraodontiformes |
|---|---|---|---|
| No data | 0.08 Ma; placements 0.047 | 0.09 Ma; 0.012 | 0.45 Ma; 0.063 |
| Characters only | 0.03 Ma; 0.015 (same best placement 99%) | 0.08 Ma; 0.013 | 0.21 Ma; 0.018 (97%) |
| DNA only | 0.16 Ma; 0.056 | 0.37 Ma; 0.021 | 0.83 Ma; 0.057 |
| Both | 0.06 Ma; 0.024 (same best placement 97%) | 0.15 Ma; 0.005 (100%) | 0.49 Ma; 0.033 (100%) |
| Both, strict DNA clock | 0.56 Ma; 0.063 (same best placement 96%) | 1.00 Ma; 0.016 | 2.51 Ma; 0.090 (same best placement 78%) |

RevBayes has passed the stop rule for every Acanthuriformes row with data, for Tetraodontiformes with both data under either clock, for 6 of the 10
simulated sets with both data and 3 of 10 with a strict DNA clock; the other cells with data use RevBayes runs that do not meet it.

The largest differences are with a strict DNA clock, above all in Tetraodontiformes (2.5 Ma, same best placement for 78% of the fossils, with RevBayes converged). A strict clock is the wrong model for the simulated sets, whose DNA rates vary among branches: there the 95% intervals hold only 48% (TD-fFBD) and 46% (RevBayes) of the true ages. Use a relaxed DNA clock.

Without DNA the two programs agree within their own chain-to-chain noise. With DNA, two defaults of tip dating match how
RevBayes treats it (TIP_DATING.md): *one DNA rate per piece* of a living branch that fossils join, and *DNA terms whose error grows
with the branch length* (Poisson-shaped). The second matters with short alignments (Acanthuriformes: one gene, 1,416 sites, errors
30-50% of the lengths); with genome-scale alignments the errors are a few percent and the shape of the term barely matters.

**Step 3: rising difficulty, against the truth** (`validation/td_vs_truth.tsv`; 10 simulated sets per condition, 17-40 living species and 9-19 fossils,
both data):

| Condition | Age intervals holding the truth: TD-fFBD / RevBayes | p(true placement): TD-fFBD / RevBayes | RevBayes sets (passed the stop rule) |
|---|---|---|---|
| 200 characters (reference) | 94.0% / 94.8% | 0.738 / 0.741 | 10 (5) |
| 80 characters | 93.2% / 93.2% | 0.655 / 0.656 | 10 (3) |
| 200 characters, 75% of fossil scores missing | 90.4% / 90.8% | 0.580 / 0.575 | 10 (2) |
| 6,000 bp | 94.8% / 94.8% | 0.637 / 0.637 | 10 (0) |
| 300 bp | 95.6% / 95.6% | 0.642 / 0.633 | 10 (6) |
| very uneven clocks | 94.0% / 92.4% | 0.541 / 0.540 | 10 (1) |
| wrong model (unequal frequencies, correlated characters) | 82.7% / 85.9% | 0.314 / 0.311 | 10 (2) |
| 55-70 living species (2 sets) | 90.7% / 91.5% | 0.713 / 0.729 | 2 (0, still running) |
| 25 characters | 94.4% / 94.0% | 0.470 / 0.472 | 10 (0) |
| a quarter of the living species scored | 95.6% / 94.8% | 0.484 / 0.486 | 10 (2) |

The two programs are as good as each other against the truth; both lose accuracy the same way when the model is wrong or the
characters are few: the true age is inside the 95% interval for 83-96% of clades in TD-fFBD and 86-96% in RevBayes. The largest gap,
ages under the wrong model (83% against 86%), comes from sets where RevBayes did not pass the stop rule; on the 2 sets where it
did, the shares are 84% and 83%. RevBayes passed the stop rule in 21 of the 92 sets of this table.

Sparse sets (10 simulated sets, lognormal morphological clock, characters for a quarter of the living species): TD-fFBD's 95%
intervals hold 98% of the true ages, and the true fossil placement gets probability 0.42 on average; RevBayes 98% and 0.42 (1 of its 10 sets passed the stop rule).

**Real data with known answers: living species used as fossils.** Acanthuriformes, 10 sets: in each, 2 living species lose their DNA,
keep their characters and enter as fossils (age 0.005 Ma) with the 32 real fossils; the genomic tree says where they belong.
18 such species. Probability of the true placement: TD-fFBD 0.63,
RevBayes 0.62; the true placement is in the 95% set of placements for 16 of the 18 in TD-fFBD and 15 in RevBayes
(`validation/td_living_as_fossils.tsv`). On the 16 species (9 of the 10 sets) whose RevBayes runs passed the stop rule: 0.60 and 0.59, 14 and 13 of 16.

![TD-fFBD against RevBayes: ages and fossil placements](validation/tipdate_td_ffbd_vs_revbayes.png)

*TD-fFBD against RevBayes, same inputs.* A: median ages of the clades of living species, both data (simulated sets,
Acanthuriformes and Tetraodontiformes; 336 clades, 0.11 Ma apart on average). B: probability of each placement of each fossil (same best
placement for 98% of 216 fossils). C: living Acanthuriformes species used as fossils, probability of the true placement (mean 0.63 and 0.62).
D, E: simulated sets of rising difficulty against the truth: share of 95% age intervals that hold the true age, and probability of
the true fossil placement; conditions 1 to 10 are the rows of the step 3 table, in the same order. F: each part of the data (step 1): TD-fFBD minus RevBayes for clade ages and fossil placements, by data set;
hollow where RevBayes did not pass the stop rule in every set (`validation/td_parts.tsv`). G: sparse sets against the truth
(10 simulated sets, lognormal morphological clock, characters for a quarter of the living species): share of 95% age intervals that
hold the true age, and probability of the true fossil placement; small markers are sets, large ones means, hollow where RevBayes did not pass the stop rule (`validation/td_sparse.tsv`).

### 10g. Deep root attraction: a character rate that changes through time

**Question.** When the characters changed faster early in the history of a group, does TD-fFBD make the root too old, and does a character
rate that changes through time (`--morph-time`, [TIP_DATING.md](TIP_DATING.md#let-the-character-rate-change-through-time---morph-time)) put it right without moving the fossils?

**Data.** 12 simulated trees (30-60 living species, 13-27 fossils, root 68-98 Ma; 6,000 bp, 150 characters, lognormal morphological clock;
`scripts/sim_te.py --early`, `--early-frac`, `--early-trend`). On each tree, the same DNA, fossils and constraints, and four histories of the mean character rate:
constant; 5 or 15 times faster during the first 30% of the history; or falling steadily from 15 times today's rate at the root. Root prior: offset
lognormal, minimum at the oldest fossil, 95% of it below 1.2 x the true root. Fossils move inside a clade one level above their true placement.
Two chains of 5e8 proposals (four heated copies), 25% burn-in.

**Root age and fossil placements** (12 trees per cell; mean error, mean absolute error, and trees with the true root inside the 95% interval):

| Character rate | One mean rate (default) | Trend | Shift |
|---|---|---|---|
| Constant | -3%, 5%, 12 of 12 | -4%, 5%, 11 of 12 | -5%, 6%, 11 of 12 |
| Early burst, 5 times | +10%, 15%, 10 of 12 | +0%, 8%, 11 of 12 | -5%, 6%, 10 of 12 |
| Early burst, 15 times | +18%, 21%, 9 of 12 | +5%, 10%, 10 of 12 | -6%, 6%, 11 of 12 |
| Steady slowdown from 15 times | +14%, 16%, 8 of 12 | -4%, 7%, 11 of 12 | -2%, 7%, 11 of 12 |

| Probability of the true fossil placement | One mean rate | Trend | Shift |
|---|---|---|---|
| Constant | 0.82 | 0.82 | 0.82 |
| Early burst, 5 times | 0.80 | 0.80 | 0.80 |
| Early burst, 15 times | 0.78 | 0.79 | 0.80 |
| Steady slowdown from 15 times | 0.77 | 0.80 | 0.79 |

![Root age and fossil placements with a character rate that changes through time](validation/td_rate_through_time.png)

*Each point is one tree, bars are means* (`validation/td_rate_through_time.tsv`, `scripts/tipdate_rate_time_figure.py`).

- **With one mean rate, an early burst makes the root too old**, and the fossils keep their placements: a good fossil placement does not show that the deep
  ages are right.
- **With a shift, the root error falls to about the level of the data with a constant rate.** The other deep clades (older than half the root age) are inside their 95% intervals 88-93% of the time
  with a shift and 86-92% with one mean rate; the younger clades 94% and 91-93%.
- **The change itself is recovered.** With a shift, the true log ratio of the rates is inside the 95% interval in all 24 sets with a burst, and the interval lies above 0 in all 36 sets where the rate changed
  and in none of the 12 where it did not.
- **A trend is the second choice.** It is good when the change is steady, but after a 15-fold burst it covers only 73% of the deep clades.
- **A shift makes the root slightly too young** (2-6% on average). Most of it comes from two trees whose oldest fossil is only 62-64% as old as the root: there the root goes back towards its
  prior and comes out 16-31% too young. Without the worst of them the mean error is 0 to -3%.

**A maximum root age is not a cure.** 15-fold burst, one mean rate, other root priors:

| Root prior | Mean root error | True root in the 95% interval | Probability of the true fossil placement |
|---|---|---|---|
| Uniform, maximum 1.2 x the true root | +12% | 4 of 12 | 0.78 |
| Uniform, maximum 1.5 x | +29% | 2 of 12 | 0.79 |
| Uniform, maximum 2 x | +38% | 4 of 12 | 0.79 |
| Beta, maximum 1.5 x, peak at the true root | +12% | 6 of 12 | 0.78 |
| Beta, peak at the oldest fossil | +4% | 9 of 12 | 0.78 |
| Beta, peak at 1.25 x the true root | +26% | 2 of 12 | 0.79 |

**Code checks (passed).** Every cached value is recomputed after each proposal (trend and shift; strict, lognormal and independent-rate clocks; heated chains). Branch lengths equal numerical
integration (largest relative difference 3e-5). Without data the log ratio follows Normal(0, 1.5) and the shift time Uniform(0, 1), and the root keeps its prior. A resumed run
gives the same output.

**Limits.** The bursts were simulated with the model that `shift` fits, so these are favourable conditions; the steady slowdown is the only test of `shift` under another history. Other causes
of deep root attraction were not simulated. Of the 48 pairs of chains per model, 11 (one mean rate), 8 (trend) and 7 (shift) have an effective sample size below 200 for
some clade age; leaving them out changes the mean root errors by about 3 points at most, with the same conclusions.

### Test 10 in one figure

![TD-fFBD tip dating: node ages and fossil placements in every test](validation/tipdate_overview.png)

*All the tests of tip dating* (`scripts/tipdate_overview_figure.py`), with node ages and fossil placements for every data set.
a, b: simulated sets against the truth, TD-fFBD and RevBayes (10f, step 3): share of 95% age intervals that hold the true age,
and mean probability of the true fossil placement. Conditions 1 to 10 are the rows of the step 3 table, in the same order; 11 is
the sparse sets (lognormal morphological clock, characters for a quarter of the living species). RevBayes passed its stop rule
in 21 of the 92 sets of conditions 1 to 10 and in 1 of the 10 sparse sets. c to j: TD-fFBD against RevBayes on the same inputs
(10f and 10a), one column per data set (10 simulated sets; the bears; Acanthuriformes and Tetraodontiformes with 30 living
species each): median ages of the clades of living species above (with 95% intervals for the bears), and the probability of each
placement of each fossil below (for the bears, of its placement in the combined maximum-likelihood tree). Open diamonds: probability
that a bear fossil is a sampled ancestor. Open circles: probability of the true placement of living Acanthuriformes species used as
fossils. k, l: 12 simulated trees for each of four histories of the character rate, dated with one mean character rate, a trend
or a shift (10g): error of the root age and probability of the true fossil placement; points are trees, bars are means. m to p:
TD-fFBD against the published MrBayes analyses of Acanthuriformes (Santaquiteria et al. 2026; 10e) and Tetraodontiformes
(Troyer et al. 2022; 10c): median ages with 95% intervals (blue where the intervals overlap, orange where they do not), and the
probability of the best published placement of each fossil in the published analysis and in TD-fFBD (blue where it is also the best
placement in TD-fFBD, orange where it is not).

![TD-fFBD tip dating, test 10](validation/tipdate_validation.png)

*Test 10* (`scripts/tipdate_figure.py`). A: bears against RevBayes, fossils moving and placed (10.0). B: simulations, TD-fFBD
(fossils moving) and RevBayes against the true ages (10.0). C and D:
Acanthuriformes, ages and fossil placements against Santaquiteria et al. (2026) (10e). E and F: Tetraodontiformes, the same against Troyer et al. (2022) (10c).

### Limits of test 10

- The default moves the fossils but not the living species: their tree must come from genomic data. The simulations give the
  true tree of the living species.
- The placed-fossil option (`--fossils placed`) keeps each fossil where the given topology puts it; the ages are only as good as the
  placements.
- In 10f most RevBayes runs did not pass the stop rule within their run limit (45 of 148 sets did), so part of the differences there is RevBayes's own sampling noise. The conclusions are the same on the sets that passed.
- The RevBayes runs of 10.0 started with the fossils in their true placements; runs from wrong placements reached their run limit without passing the stop rule on 4 of the 30
  simulated sets (strict clock sets 4, 9 and 10; sparse set 7). The published
  comparisons (10c, 10e) are against other programs' analyses of other data treatments, not against true ages.

**Status (30 December 2026): 10f, TD-fFBD against RevBayes on the same inputs, done. Default checked against exact values, RevBayes and simulations, with strict and relaxed morphological clocks; 10a to 10e.**
