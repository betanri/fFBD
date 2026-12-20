#!/bin/sh
# Default runs are unchanged by --timescale-move (off by default): run an older build and this build with the same seeds,
# without the flag, and compare the log, tree, stepping-stone and printed output byte for byte (timing lines removed).
#   sh scripts/default_unchanged.sh OLD_FFBD NEW_FFBD     (run from the repository root)
set -u
OLD=$1; NEW=$2; T=$(mktemp -d); fail=0; i=0
cat > "$T/cases" <<'CASES'
examples/example_input.txt --clock exp --seed 11 --gens 300000 --print 1000 --burnin 20000
examples/example_input.txt --clock ln --seed 12 --gens 300000 --print 1000 --burnin 20000
examples/example_input.txt --clock gam --seed 13 --gens 300000 --print 1000 --burnin 20000
examples/example_input.txt --clock igr --seed 14 --gens 300000 --print 1000 --burnin 20000
examples/example_input.txt --clock acln --seed 15 --gens 300000 --print 1000 --burnin 20000
examples/example_crown_stem.txt --clock gam --seed 3 --gens 300000 --print 1000 --burnin 20000
examples/bears_daughter_stem.txt --clock acln --seed 3 --gens 300000 --print 1000 --burnin 20000
examples/bears_input.txt --clock ln --seed 4 --gens 300000 --print 1000 --burnin 20000
examples/example_fossil_clade.txt --clock igr --seed 5 --gens 300000 --print 1000 --burnin 20000
examples/example_input.txt --mode control --seed 6 --gens 300000 --print 1000 --burnin 20000
examples/example_input.txt --clock gam --seed 7 --gens 300000 --print 1000 --burnin 20000 --no-data
examples/example_input.txt --clock gam --seed 7 --gens 300000 --print 1000 --burnin 20000 --fix-fbd
examples/example_input.txt --clock gam --seed 8 --gens 200000 --burnin 5000 --rate-shifts free:2 --shift-window 1,16
examples/example_input.txt --clock acln --seed 9 --gens 200000 --burnin 5000 --rate-shifts grid:4 --shift-window 0,16 --rate-diffusion lambda,mu
examples/example_input.txt --clock gam --seed 10 --gens 100000 --burnin 5000 --rate-shifts free:1 --shift-window 1,16 --heated 3 --heat-on all --swap-every 100
examples/example_input.txt --clock gam --seed 3 --burnin 20000 --ss 4 --ss-burn 2000 --ss-gens 10000 --ss-every 100
examples/bears_tipdate_input.txt --clock igr --morph-clock ln --seed 5 --gens 100000 --print 1000 --burnin 10000
examples/bears_tipdate_free.txt --clock igr --morph-clock ln --seed 5 --gens 100000 --print 1000 --burnin 10000 --heated 1
examples/bears_tipdate_free.txt --clock exp --morph-clock strict --seed 6 --gens 100000 --print 1000 --burnin 10000 --heated 3 --heat-on all --hottest 0.3
CASES
while read -r inp rest; do
  i=$((i + 1))
  for b in OLD NEW; do eval bin=\$$b
    # shellcheck disable=SC2086
    $bin run "$inp" --prefix "$T/${b}_$i" $rest 2>&1 | grep -v -E "s = |\(.* s\)" > "$T/${b}_$i.stdout"
  done
  same=1; for e in log trees stdout pp ml.tsv; do [ -f "$T/OLD_$i.$e" ] && { cmp -s "$T/OLD_$i.$e" "$T/NEW_$i.$e" || same=0; }; done
  if [ $same -eq 1 ]; then echo "same      $inp $rest"; else echo "DIFFERENT $inp $rest"; fail=1; fi
done < "$T/cases"
for b in OLD NEW; do eval bin=\$$b
  $bin run examples/example_input.txt --prefix "$T/${b}_ck" --clock acln --seed 21 --gens 100000 --burnin 5000 --checkpoint 50000 >/dev/null 2>&1
  $bin run examples/example_input.txt --prefix "$T/${b}_ck" --clock acln --seed 21 --gens 200000 --resume >/dev/null 2>&1
done
if cmp -s "$T/OLD_ck.log" "$T/NEW_ck.log" && cmp -s "$T/OLD_ck.ckp" "$T/NEW_ck.ckp"; then echo "same      checkpoint and resume (log and checkpoint file)"; else echo "DIFFERENT checkpoint and resume"; fail=1; fi
rm -rf "$T"
[ $fail -eq 0 ] && echo "default output unchanged in every case" || { echo "default output CHANGED"; exit 1; }
