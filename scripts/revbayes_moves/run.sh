#!/bin/sh
# run.sh FFBD RB [JOBS]: test 3b. Seven small cases of 1 to 6 fossils (make.py), the exact answer (exact.cpp), fFBD, and RevBayes with its tree moves on and off.
set -eu
F=$1; RB=$2; J=${3:-4}; cd "$(dirname "$0")"; mkdir -p ff out
python3 make.py; c++ -O2 -std=c++17 -o exact exact.cpp; ./exact 1 10000000 > exact.tsv
for c in one_wide two two_old nested four six single2; do "$F" run ff/$c.txt --prefix ff/$c --seed 3 --gens 100000000 --print 2000 --tree-print 100000000 --burnin 20000 --mode control --fix-fbd --log-fossils > ff/$c.out; done
go() { n=$1_$2_$3; na=TRUE nn=TRUE fn=TRUE be=TRUE; case $3 in narrow) na=FALSE;; nni) nn=FALSE;; fnpr) fn=FALSE;; beta) be=FALSE;; onlynarrow) nn=FALSE fn=FALSE;; onlynni) na=FALSE fn=FALSE;; onlyfnpr) na=FALSE nn=FALSE;; esac
for s in 1 2; do printf 'seed_val <- %s\ncase <- "%s"\nrg <- "%s"\nout <- "out/%s_%s"\nuse_narrow <- %s\nuse_nni <- %s\nuse_fnpr <- %s\nuse_beta <- %s\nsource("grow.Rev")\n' $s $1 $2 $n $s $na $nn $fn $be > out/${n}_$s.cfg.Rev; echo out/${n}_$s; done; }
( for c in one_wide two two_old nested four six single2; do go $c pt all; go $c rng all; done; for m in narrow nni fnpr beta onlynarrow onlynni onlyfnpr; do go four pt $m; go six pt $m; done ) > list.txt
xargs -P "$J" -I{} sh -c "$RB {}.cfg.Rev > {}.out 2>&1" < list.txt
python3 compare.py
