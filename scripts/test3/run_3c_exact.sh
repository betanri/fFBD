#!/bin/sh
# Test 3c: the 7 exact cases of test 3b in fFBD fast mode with no data, --timescale-move both, each of the 5 clocks (own seed each). Must match exact.tsv.
# usage: run_3c_exact.sh FFBD (run in a folder with in/ = the inputs of scripts/revbayes_moves/make.py, ff/ for output)
F=$1
for c in one_wide two two_old nested four six single2; do s=3; for k in exp ln gam igr acln; do echo "$c $k $s"; s=$((s+1)); done; done |
xargs -P 8 -n 3 sh -c '"$0" run in/$1.txt --prefix ff/${1}_$2 --seed $3 --gens 100000000 --print 2000 --tree-print 100000000 --burnin 20000 --mode fast --no-data --fix-fbd --log-fossils --timescale-move both --clock $2 > ff/${1}_$2.out 2>&1' "$F"
