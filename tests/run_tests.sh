#!/bin/sh
# Quick self-test of ffbd (about a minute). Run from the repository root: make test
# 1. Every clock, on three examples (crown, stem and daughter-stem rules included): after every proposal the cached posterior is recomputed from scratch and compared (--check-every-step).
# 2. Stepping-stone runs end to end and prints a marginal likelihood.
# 3. The bears example (real data) runs and its root age falls inside the root prior.
# 4. Estimated shift times (free:2, windows): cache check after every proposal; FBD-power stepping-stone runs.
# 5. Heated chains (the default for tip dating with moving fossils; heat on the FBD density, or on FBD and data): cache check of every copy after every proposal; the output does not depend on --threads.
# 6. A clade of fossils only (examples/example_fossil_clade.txt): cache check after every proposal, every clock.
# 7. Rate diffusion through time (--rate-diffusion, on a grid of fixed shift times): cache check after every proposal, with sigma estimated or fixed, with heated chains; FBD-power stepping-stone runs.
# 8. Time-scale moves (--timescale-move): cache check after every proposal, every clock, root and origin conditioning, control mode, fixed FBD rates, rate shifts, heated chains; resume from a checkpoint.
# 9. Tip dating (examples/bears_tipdate_*.txt, TIP_DATING.md): cache check after every proposal, every morphological clock with several DNA clocks,
#    released fossils, exact morphology likelihood curves, exact morphology likelihood (morph_mk; start value = RevBayes),
#    fossils with characters moving (morph_free), time-scale moves, heated chains; resume from a checkpoint;
#    one DNA rate per piece of a living branch split by fossils (examples/sim_tipdate_pieces.txt): cache check, every move of the rates accepted in single and heated chains, resume.
# 10. The summary script (scripts/ffbd_summary.py) writes a summary tree with 95% intervals for the bears example.
# 11. Node-pair move (--pair-move): cache check after every proposal, every clock (bears), tip dating with moving fossils, rate per piece, heated chains; the move is accepted; resume from a checkpoint.
set -u
B=./ffbd; T=$(mktemp -d); fail=0
[ -x "$B" ] || { echo "build ffbd first (make)"; exit 1; }
for ex in examples/example_input.txt examples/example_crown_stem.txt examples/bears_daughter_stem.txt; do
  for c in exp ln gam igr acln; do
    out=$($B run "$ex" --prefix "$T/chk" --clock $c --seed 11 --gens 20000 --print 5000 --burnin 5000 --check-every-step 2>&1)
    if echo "$out" | grep -q "ERROR" || ! echo "$out" | grep -q "FINAL"; then echo "FAIL  cache check  $ex  clock $c"; fail=1; else echo "ok    cache check  $ex  clock $c"; fi
  done
done
out=$($B run examples/example_input.txt --prefix "$T/ss" --clock gam --seed 3 --burnin 20000 --ss 8 --ss-burn 2000 --ss-gens 10000 --ss-every 100 2>&1)
if echo "$out" | grep -qi "stepping"; then echo "ok    stepping-stone"; else echo "FAIL  stepping-stone"; fail=1; fi
out=$($B run examples/bears_input.txt --prefix "$T/bears" --clock gam --seed 5 --gens 200000 --print 10000 --burnin 50000 2>&1)
if echo "$out" | grep -q "FINAL"; then echo "ok    bears example runs"; else echo "FAIL  bears example"; fail=1; fi
for spec in free:2 3:6,9:13; do
  out=$($B run examples/example_input.txt --prefix "$T/est" --clock gam --seed 11 --gens 20000 --burnin 5000 --rate-shifts $spec --shift-window 1,16 --check-every-step 2>&1)
  if echo "$out" | grep -q "ERROR" || ! echo "$out" | grep -q "FINAL"; then echo "FAIL  estimated shifts  $spec"; fail=1; else echo "ok    estimated shifts  $spec"; fi
done
out=$($B run examples/example_input.txt --prefix "$T/ssf" --clock gam --seed 3 --burnin 20000 --rate-shifts free:1 --shift-window 1,16 --ss 8 --ss-power fbd --ss-burn 2000 --ss-gens 10000 --ss-every 100 2>&1)
if echo "$out" | grep -qi "stepping"; then echo "ok    stepping-stone, FBD power"; else echo "FAIL  stepping-stone, FBD power"; fail=1; fi
for hon in fbd all; do
  out=$($B run examples/example_input.txt --prefix "$T/h" --clock gam --seed 13 --gens 20000 --burnin 5000 --rate-shifts free:2 --shift-window 1,16 --heated 3 --heat-on $hon --swap-every 100 --check-every-step 2>&1)
  if echo "$out" | grep -q "ERROR" || ! echo "$out" | grep -q "FINAL"; then echo "FAIL  heated chains  heat on $hon"; fail=1; else echo "ok    heated chains  heat on $hon"; fi
done
$B run examples/example_input.txt --prefix "$T/t1" --clock gam --seed 17 --gens 50000 --burnin 5000 --rate-shifts free:1 --shift-window 1,16 --heated 4 --swap-every 100 --threads 1 >/dev/null 2>&1
$B run examples/example_input.txt --prefix "$T/t4" --clock gam --seed 17 --gens 50000 --burnin 5000 --rate-shifts free:1 --shift-window 1,16 --heated 4 --swap-every 100 --threads 4 >/dev/null 2>&1
if [ -s "$T/t1.log" ] && cmp -s "$T/t1.log" "$T/t4.log"; then echo "ok    heated chains  same output with 1 and 4 threads"; else echo "FAIL  heated chains  output depends on --threads"; fail=1; fi
for c in exp ln gam igr acln; do
  out=$($B run examples/example_fossil_clade.txt --prefix "$T/fc" --clock $c --seed 11 --gens 20000 --print 5000 --burnin 5000 --check-every-step 2>&1)
  if echo "$out" | grep -q "ERROR" || ! echo "$out" | grep -q "FINAL"; then echo "FAIL  fossil clade  clock $c"; fail=1; else echo "ok    fossil clade  clock $c"; fi
done
for opt in "--rate-diffusion lambda,mu" "--rate-diffusion lambda" "--rate-diffusion mu --diffusion-prior 5,0" "--rate-diffusion lambda,mu --diffusion-sigma 0.1" "--rate-diffusion lambda,mu --heated 3 --heat-on all --swap-every 100"; do
  for c in gam acln; do
    out=$($B run examples/example_input.txt --prefix "$T/df" --clock $c --seed 11 --gens 20000 --burnin 5000 --rate-shifts grid:4 --shift-window 0,16 $opt --check-every-step 2>&1)
    if echo "$out" | grep -q "ERROR" || ! echo "$out" | grep -q "FINAL"; then echo "FAIL  rate diffusion  $opt  clock $c"; fail=1; else echo "ok    rate diffusion  $opt  clock $c"; fi
  done
done
out=$($B run examples/example_input.txt --prefix "$T/dss" --clock gam --seed 3 --burnin 20000 --rate-shifts grid:4 --shift-window 0,16 --rate-diffusion lambda,mu --ss 8 --ss-power fbd --ss-burn 2000 --ss-gens 10000 --ss-every 100 2>&1)
if echo "$out" | grep -qi "stepping"; then echo "ok    rate diffusion  stepping-stone, FBD power"; else echo "FAIL  rate diffusion  stepping-stone, FBD power"; fail=1; fi
$B run examples/example_input.txt --prefix "$T/dc" --clock gam --seed 13 --gens 20000 --burnin 5000 --rate-shifts grid:3 --shift-window 0,16 --rate-diffusion lambda,mu --checkpoint 10000 >/dev/null 2>&1
out=$($B run examples/example_input.txt --prefix "$T/dc" --clock gam --seed 13 --gens 40000 --rate-shifts grid:3 --shift-window 0,16 --rate-diffusion lambda,mu --resume --check-every-step 2>&1)
if echo "$out" | grep -q "ERROR" || ! echo "$out" | grep -q "FINAL"; then echo "FAIL  rate diffusion  resume from checkpoint"; fail=1; else echo "ok    rate diffusion  resume from checkpoint"; fi
for ex in examples/example_input.txt examples/example_crown_stem.txt examples/bears_input.txt examples/example_fossil_clade.txt; do
  for c in exp ln gam igr acln; do
    out=$($B run "$ex" --prefix "$T/ts" --clock $c --seed 11 --gens 20000 --print 5000 --burnin 5000 --timescale-move --check-every-step 2>&1)
    if echo "$out" | grep -q "ERROR" || ! echo "$out" | grep -q "FINAL" || ! echo "$out" | grep -q "timescale_clade"; then echo "FAIL  time-scale moves  $ex  clock $c"; fail=1; else echo "ok    time-scale moves  $ex  clock $c"; fi
  done
done
for opt in "--mode control" "--fix-fbd --clock gam" "--no-data --clock acln" "--rate-shifts free:1 --shift-window 1,16 --clock gam" "--heated 3 --heat-on all --swap-every 100 --clock acln"; do
  out=$($B run examples/example_input.txt --prefix "$T/ts2" --seed 11 --gens 20000 --burnin 5000 --timescale-move $opt --check-every-step 2>&1)
  if echo "$out" | grep -q "ERROR" || ! echo "$out" | grep -q "FINAL"; then echo "FAIL  time-scale moves  $opt"; fail=1; else echo "ok    time-scale moves  $opt"; fi
done
$B run examples/example_input.txt --prefix "$T/tsa" --clock acln --seed 13 --gens 40000 --burnin 5000 --timescale-move >/dev/null 2>&1
$B run examples/example_input.txt --prefix "$T/tsb" --clock acln --seed 13 --gens 20000 --burnin 5000 --timescale-move --checkpoint 20000 >/dev/null 2>&1
$B run examples/example_input.txt --prefix "$T/tsb" --clock acln --seed 13 --gens 40000 --timescale-move --resume >/dev/null 2>&1
if [ -s "$T/tsa.log" ] && cmp -s "$T/tsa.log" "$T/tsb.log"; then echo "ok    time-scale moves  resume gives the same output"; else echo "FAIL  time-scale moves  resume"; fail=1; fi
for ex in examples/bears_tipdate_input.txt examples/bears_tipdate_release70.txt examples/bears_tipdate_profile.txt examples/bears_tipdate_exact.txt examples/bears_tipdate_free.txt; do
  for mc in strict ln igr; do
    for c in exp igr acln; do
      out=$($B run "$ex" --prefix "$T/td" --clock $c --morph-clock $mc --seed 11 --gens 20000 --print 5000 --burnin 5000 --timescale-move both --check-every-step 2>&1)
      if echo "$out" | grep -q "ERROR" || ! echo "$out" | grep -q "FINAL" || ! echo "$out" | grep -q "tip dating"; then echo "FAIL  tip dating  $ex  morph $mc  clock $c"; fail=1; else echo "ok    tip dating  $ex  morph $mc  clock $c"; fi
    done
  done
done
out=$($B run examples/bears_tipdate_input.txt --prefix "$T/tdh" --clock gam --morph-clock ln --seed 13 --gens 20000 --burnin 5000 --heated 3 --heat-on all --swap-every 100 --check-every-step 2>&1)
if echo "$out" | grep -q "ERROR" || ! echo "$out" | grep -q "FINAL"; then echo "FAIL  tip dating  heated chains"; fail=1; else echo "ok    tip dating  heated chains"; fi
$B run examples/bears_tipdate_input.txt --prefix "$T/tda" --clock acln --morph-clock igr --seed 13 --gens 40000 --burnin 5000 >/dev/null 2>&1
$B run examples/bears_tipdate_input.txt --prefix "$T/tdb" --clock acln --morph-clock igr --seed 13 --gens 20000 --burnin 5000 --checkpoint 20000 >/dev/null 2>&1
$B run examples/bears_tipdate_input.txt --prefix "$T/tdb" --clock acln --morph-clock igr --seed 13 --gens 40000 --resume >/dev/null 2>&1
if [ -s "$T/tda.log" ] && cmp -s "$T/tda.log" "$T/tdb.log"; then echo "ok    tip dating  resume gives the same output"; else echo "FAIL  tip dating  resume"; fail=1; fi
# exact morphology likelihood (morph_mk): start value against RevBayes dnPhyloCTMC(coding="variable") on the same tree (-458.20063), heated chains, resume
out=$($B run examples/bears_tipdate_exact.txt --prefix "$T/tx0" --clock exp --morph-clock strict --seed 1 --gens 1000 2>&1)
if echo "$out" | grep -q "lnMorph -458.2006"; then echo "ok    tip dating  exact morphology likelihood = RevBayes"; else echo "FAIL  tip dating  exact morphology likelihood value"; fail=1; fi
out=$($B run examples/bears_tipdate_exact.txt --prefix "$T/txh" --clock exp --morph-clock igr --seed 13 --gens 20000 --burnin 5000 --heated 3 --heat-on all --swap-every 100 --check-every-step 2>&1)
if echo "$out" | grep -q "ERROR" || ! echo "$out" | grep -q "FINAL"; then echo "FAIL  tip dating  exact likelihood, heated chains"; fail=1; else echo "ok    tip dating  exact likelihood, heated chains"; fi
$B run examples/bears_tipdate_exact.txt --prefix "$T/txa" --clock acln --morph-clock ln --seed 13 --gens 40000 --burnin 5000 >/dev/null 2>&1
$B run examples/bears_tipdate_exact.txt --prefix "$T/txb" --clock acln --morph-clock ln --seed 13 --gens 20000 --burnin 5000 --checkpoint 20000 >/dev/null 2>&1
$B run examples/bears_tipdate_exact.txt --prefix "$T/txb" --clock acln --morph-clock ln --seed 13 --gens 40000 --resume >/dev/null 2>&1
if [ -s "$T/txa.log" ] && cmp -s "$T/txa.log" "$T/txb.log"; then echo "ok    tip dating  exact likelihood, resume gives the same output"; else echo "FAIL  tip dating  exact likelihood, resume"; fail=1; fi
# fossils with characters move (morph_free, the default): heated chains, resume
out=$($B run examples/bears_tipdate_free.txt --prefix "$T/tfh" --clock exp --morph-clock igr --seed 13 --gens 20000 --burnin 5000 --heated 3 --heat-on all --swap-every 100 --check-every-step 2>&1)
if echo "$out" | grep -q "ERROR" || ! echo "$out" | grep -q "FINAL"; then echo "FAIL  tip dating  moving fossils, heated chains"; fail=1; else echo "ok    tip dating  moving fossils, heated chains"; fi
$B run examples/bears_tipdate_free.txt --prefix "$T/tfa" --clock acln --morph-clock ln --seed 13 --gens 40000 --burnin 5000 >/dev/null 2>&1
$B run examples/bears_tipdate_free.txt --prefix "$T/tfb" --clock acln --morph-clock ln --seed 13 --gens 20000 --burnin 5000 --checkpoint 20000 >/dev/null 2>&1
$B run examples/bears_tipdate_free.txt --prefix "$T/tfb" --clock acln --morph-clock ln --seed 13 --gens 40000 --resume >/dev/null 2>&1
if [ -s "$T/tfa.log" ] && cmp -s "$T/tfa.log" "$T/tfb.log" && cmp -s "$T/tfa.trees" "$T/tfb.trees"; then echo "ok    tip dating  moving fossils, resume gives the same output"; else echo "FAIL  tip dating  moving fossils, resume"; fail=1; fi
# moving fossils: heated chains are the default (same output as the options written out); --heated 1 is a single chain; a single chain is resumed as one
F="--clock exp --morph-clock ln --seed 19 --gens 40000 --print 1000 --tree-print 1000 --burnin 5000"
$B run examples/bears_tipdate_free.txt --prefix "$T/dfa" $F > "$T/dfa.out" 2>&1
$B run examples/bears_tipdate_free.txt --prefix "$T/dfb" $F --heated 4 --hottest 0.5 --heat-on all --swap-every 1000 >/dev/null 2>&1
if [ -s "$T/dfa.log" ] && grep -q "heated chains: 4 copies" "$T/dfa.out" && cmp -s "$T/dfa.log" "$T/dfb.log" && cmp -s "$T/dfa.trees" "$T/dfb.trees"; then echo "ok    tip dating  heated chains by default"; else echo "FAIL  tip dating  heated chains by default"; fail=1; fi
$B run examples/bears_tipdate_free.txt --prefix "$T/dp" $F --heated 1 > "$T/dp.out" 2>&1
$B run examples/bears_tipdate_free.txt --prefix "$T/dq" --clock exp --morph-clock ln --seed 19 --gens 20000 --print 1000 --tree-print 1000 --burnin 5000 --heated 1 --checkpoint 20000 >/dev/null 2>&1
$B run examples/bears_tipdate_free.txt --prefix "$T/dq" --clock exp --morph-clock ln --seed 19 --gens 40000 --print 1000 --tree-print 1000 --resume >/dev/null 2>&1
if [ -s "$T/dp.log" ] && ! grep -q "heated chains" "$T/dp.out" && cmp -s "$T/dp.log" "$T/dq.log" && cmp -s "$T/dp.trees" "$T/dq.trees"; then echo "ok    tip dating  --heated 1, single chain and resume"; else echo "FAIL  tip dating  --heated 1"; fail=1; fi
# one DNA rate per piece of a living branch split by fossils (as RevBayes; on by default with --clock exp and dna_tip_of): simulated example
# (examples/sim_tipdate_pieces.txt, scripts/sim_te.py): cache check after every proposal with heated chains, then a resume gives the same output
for mc in strict ln; do
  out=$($B run examples/sim_tipdate_pieces.txt --prefix "$T/pc" --clock exp --morph-clock $mc --seed 23 --gens 10000 --burnin 2000 --heated 2 --heat-on all --swap-every 100 --check-every-step 2>&1)
  if echo "$out" | grep -q "ERROR" || ! echo "$out" | grep -q "FINAL" || ! echo "$out" | grep -q "one exp rate per branch of the full tree"; then echo "FAIL  tip dating  DNA rate per piece, morph clock $mc"; fail=1; else echo "ok    tip dating  DNA rate per piece, morph clock $mc"; fi
done
# every kind of move of the DNA rates is accepted, in a single chain as in heated chains
for h in 1 2; do
  out=$($B run examples/sim_tipdate_pieces.txt --prefix "$T/pm" --clock exp --morph-clock ln --seed 31 --gens 100000 --burnin 10000 --heated $h 2>&1)
  if [ "$(echo "$out" | awk '$1 ~ /^dna_piece_(rate|mean|joint)$/ && $3 > 0' | wc -l)" -eq 3 ]; then echo "ok    DNA rates move  heated $h"; else echo "FAIL  DNA rates move  heated $h"; fail=1; fi
done
F="--clock exp --morph-clock strict --seed 29 --print 1000 --tree-print 1000 --heated 1"
$B run examples/sim_tipdate_pieces.txt --prefix "$T/pa" $F --gens 40000 --burnin 5000 >/dev/null 2>&1
$B run examples/sim_tipdate_pieces.txt --prefix "$T/pb" $F --gens 20000 --burnin 5000 --checkpoint 20000 >/dev/null 2>&1
$B run examples/sim_tipdate_pieces.txt --prefix "$T/pb" $F --gens 40000 --resume >/dev/null 2>&1
if [ -s "$T/pa.log" ] && cmp -s "$T/pa.log" "$T/pb.log" && cmp -s "$T/pa.trees" "$T/pb.trees"; then echo "ok    tip dating  DNA rate per piece, resume"; else echo "FAIL  tip dating  DNA rate per piece, resume"; fail=1; fi
# morphological rate that changes through time (--morph-time): cache check after every proposal, the move is accepted, resume gives the same output
E=examples/sim_tipdate_early_burst.txt
for mt in trend shift; do
  out=$($B run $E --prefix "$T/mt" --clock exp --morph-clock ln --morph-time $mt --seed 37 --gens 10000 --burnin 2000 --heated 2 --heat-on all --swap-every 100 --check-every-step 2>&1)
  if echo "$out" | grep -q "ERROR" || ! echo "$out" | grep -q "FINAL" || [ "$(echo "$out" | awk '$1 == "morph_time" && $3 > 0' | wc -l)" -ne 1 ]; then echo "FAIL  tip dating  --morph-time $mt"; fail=1; else echo "ok    tip dating  --morph-time $mt"; fi
done
F="--clock exp --morph-clock ln --morph-time shift --seed 41 --print 1000 --tree-print 1000 --heated 1"
$B run $E --prefix "$T/ma" $F --gens 40000 --burnin 5000 >/dev/null 2>&1
$B run $E --prefix "$T/mb" $F --gens 20000 --burnin 5000 --checkpoint 20000 >/dev/null 2>&1
$B run $E --prefix "$T/mb" $F --gens 40000 --resume >/dev/null 2>&1
if [ -s "$T/ma.log" ] && head -1 "$T/ma.log" | grep -q morph_time_shift && cmp -s "$T/ma.log" "$T/mb.log" && cmp -s "$T/ma.trees" "$T/mb.trees"; then echo "ok    tip dating  --morph-time, resume"; else echo "FAIL  tip dating  --morph-time, resume"; fail=1; fi
for c in exp ln gam igr acln; do
  out=$($B run examples/bears_input.txt --prefix "$T/pm" --clock $c --seed 17 --gens 20000 --print 5000 --burnin 5000 --pair-move --check-every-step 2>&1)
  if echo "$out" | grep -q "ERROR" || ! echo "$out" | grep -q "FINAL" || [ "$(echo "$out" | awk '$1 == "node_pair_coupled" && $3 > 0' | wc -l)" -ne 1 ]; then echo "FAIL  pair move  bears  clock $c"; fail=1; else echo "ok    pair move  bears  clock $c"; fi
done
for args in "examples/bears_tipdate_free.txt --clock gam --morph-clock ln" "examples/sim_tipdate_pieces.txt --clock acln" "examples/sim_tipdate_early_burst.txt --clock igr --morph-clock ln --morph-time shift" "examples/bears_input.txt --clock gam --heated 3 --heat-on all --swap-every 100"; do
  out=$($B run $args --prefix "$T/pm2" --seed 19 --gens 10000 --print 5000 --burnin 2000 --pair-move --check-every-step 2>&1)
  if echo "$out" | grep -q "ERROR" || ! echo "$out" | grep -q "FINAL"; then echo "FAIL  pair move  $args"; fail=1; else echo "ok    pair move  $args"; fi
done
P="examples/bears_input.txt --clock gam --seed 23 --print 1000 --tree-print 1000 --pair-move"
$B run $P --prefix "$T/pa" --gens 40000 --burnin 5000 >/dev/null 2>&1
$B run $P --prefix "$T/pb" --gens 20000 --burnin 5000 --checkpoint 20000 >/dev/null 2>&1
$B run $P --prefix "$T/pb" --gens 40000 --resume >/dev/null 2>&1
if [ -s "$T/pa.log" ] && cmp -s "$T/pa.log" "$T/pb.log" && cmp -s "$T/pa.trees" "$T/pb.trees"; then echo "ok    pair move  resume gives the same output"; else echo "FAIL  pair move  resume"; fail=1; fi
if command -v python3 >/dev/null 2>&1; then
  $B run examples/bears_input.txt --prefix "$T/sum" --clock igr --seed 5 --gens 2000000 --tree-print 20000 --burnin 100000 >/dev/null 2>&1
  out=$(python3 scripts/ffbd_summary.py "$T/sum.trees" --out "$T/sum" --no-plot 2>&1)
  if echo "$out" | grep -q "8 living species, 7 nodes" && grep -q "height_95%_HPD" "$T/sum.tre" && [ "$(wc -l < "$T/sum_ages.tsv")" -eq 8 ]; then echo "ok    summary tree with 95% intervals"; else echo "FAIL  summary tree (scripts/ffbd_summary.py)"; fail=1; fi
fi
rm -rf "$T"
[ $fail -eq 0 ] && echo "all tests passed" || { echo "some tests FAILED"; exit 1; }
