#!/bin/bash
# mb_one.sh NEX MODEL_TSV OUTDIR MOVES NGEN SAMPLEFREQ SEED: one MrBayes 3.2.7 analysis (nruns=2, one MPI task per run), then
# tree_table.py on both runs. MOVES: default (MrBayes' own moves) or noext (ExtSprClock switched off; see README, MrBayes check).
set -eu
NEX=$1; M=$2; O=$3; MV=$4; G=$5; F=$6; S=$7; P=${TEST3_DIR:-$(cd "$(dirname "$0")/.." && pwd)}
mkdir -p $O; cd $O
grep -v -E '^  (set seed|mcmcp|mcmc;)' $NEX | sed '$d' > run.nex      # model only; drop the final "end;"
[ "$MV" = noext ] && echo '  propset ExtSprClock(Tau,V)$prob=0;' >> run.nex
cat >> run.nex <<NEX
  set seed=$S swapseed=$S;
  mcmcp data=no ngen=$G samplefreq=$F printfreq=10000000 nruns=2 nchains=1 mcmcdiagn=no checkfreq=50000000 file=run;
  mcmc;
end;
NEX
echo "mb $NEX $MV start $(date)"
mpirun -np 2 mb run.nex > mb.log 2>&1
for r in 1 2; do python3 $P/scripts/tree_table.py $M mrbayes run.run$r.t run$r.tree_table.tsv; done
echo "mb $NEX $MV end $(date)"
