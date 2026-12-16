#!/bin/sh
# Tests 3a, 3b and 3c, fFBD part, on the published sets (build_set.py). ffbd_bin = this release of ffbd (copied next to this script).
# 3a/3b: mode control, 2 chains per set (run_c1, run_c2). 3c: mode fast, --no-data, --timescale-move both, one chain per clock.
F=$(cd "$(dirname "$0")" && pwd)/ffbd_bin; cd "$(dirname "$0")/.."; G=${G:-4000000000}
{ for s in vipers_win vipers_pt cetaceans_pt; do
    echo "$s ctl c1 1003"; echo "$s ctl c2 2003"
    k=5; for c in exp ln gam igr acln; do echo "$s $c tc_$c $((k * 1000 + 3))"; k=$((k + 1)); done
  done; } | xargs -P ${J:-6} -n 4 sh -c '
  s=$0; c=$1; o=$2; seed=$3
  if [ $c = ctl ]; then "'$F'" run $s/ffbd/input.txt --prefix $s/ffbd/run_$o --seed $seed --gens '$G' --print 20000 --tree-print 2000000000 --burnin 1000000 --mode control --no-data --fix-fbd --log-fossils > $s/ffbd/run_$o.out 2>&1
  else "'$F'" run $s/ffbd/input_fast.txt --prefix $s/ffbd/run_$o --seed $seed --gens '$G' --print 20000 --tree-print 2000000000 --burnin 1000000 --mode fast --no-data --fix-fbd --log-fossils --timescale-move both --clock $c > $s/ffbd/run_$o.out 2>&1; fi
  echo "$s $o done $(date)"'
