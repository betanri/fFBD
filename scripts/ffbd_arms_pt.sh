#!/bin/bash
# ffbd_arms_pt.sh REP: fFBD arms 3 to 6 of test 7a with every fossil at its true age (as the RevBayes runs of scripts_v4), two chains each.
# Same as scripts/ffbd_arms.sh, but the taxa, settings and constraints come from reps/rREP/pt_ffbd (prep_point.py). Arm 7 (exact branch
# lengths) is reps/rREP/pt_ffbd/exact_s1/2. Output: reps/rREP/ffbd_pt/.
set -eu
T=$(cd "$(dirname "$0")/.." && pwd); r=$1; d=$T/reps/r$r; q=$d/pt_ffbd; o=$d/ffbd_pt; F=$T/../fast_FBD_release; mkdir -p $o; G=${GENS:-200000000}
run() { # name setdir
  python3 $F/scripts/ffbd_convert.py --set $2 --out $o/$1.txt --terms-file fast_terms.Rev --root-prior uniform 90 110 --auto-start > /dev/null
  for s in 1 2; do [ -s $o/$1_s$s.log ] && grep -q "RUN done" $o/$1_s$s.out 2>/dev/null && continue
    $F/ffbd run $o/$1.txt --prefix $o/$1_s$s --clock exp --seed $((r * 10 + s)) --gens $G --burnin 20000000 --print 100000 --tree-print 20000000 > $o/$1_s$s.out & done; wait; }
for a in few_one few_gene many_one many_gene; do
  [ -s $d/$a.treefile ] && [ "$(ls $d/boot_$a/ | grep -c treefile)" -ge 100 ] || { echo "r$r $a: not ready"; continue; }
  for v in same plain; do s=$o/set_${a}_$v; mkdir -p $s; for f in fbd_taxa.tsv settings.Rev backbone.nwk constraints_members.tsv; do cp $q/$f $s/; done
    x=""; [ $v = same ] && x=--same-length
    python3 $F/scripts/fish_fast.py table $d/${a%%_*}.fa $d/backbone.nwk $d/$a.treefile $d/boot_$a $s $x | tail -1; run ${a}_$v $s; done
done
