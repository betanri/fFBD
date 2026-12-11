#!/bin/sh
# Full-DNA FBD in RevBayes 1.3.2 on one data folder (tests 4a and 7a).
#   dna_fbd.sh DATA_DIR OUT_PREFIX SEED [NGEN] [NBURN] [PRINTGEN] [PROCESSES]
# DATA_DIR holds the files listed in dna_fbd.Rev, plus aln.fasta and, for a partitioned model, parts.Rev.
# MODE=control or MODE=fast (environment) drops the DNA. LENGTH_FORM=FALSE samples branch rates instead of branch lengths. With PROCESSES > 1, rb-mpi splits the site patterns.
# Checkpoint restarts do not work with the root-conditioned model in RevBayes 1.3.2: to extend a run, run a longer chain.
set -eu
D=$(cd "$1" && pwd); O=$2; SEED=$3; NGEN=${4:-100000}; NBURN=${5:-1000}; PG=${6:-20}; NP=${7:-1}; M=${MODE:-dna}
HERE=$(cd "$(dirname "$0")" && pwd)
ALN='""'; [ "$M" = dna ] && ALN="\"$D/aln.fasta\""
PR='""'; [ -f "$D/parts.Rev" ] && PR="\"$D/parts.Rev\""
if [ "$M" = dna ] && [ ! -s "$D/exact_brlens.Rev" ]; then python3 "$HERE/exact_brlens.py" "$D"; fi
cat > "$O.cfg.Rev" <<CFG
mode <- "$M"
data_dir <- "$D"
aln_file <- $ALN
part_rev <- $PR
fast_dir <- "$D"
out_prefix <- "$O"
seed_val <- $SEED
n_gen <- $NGEN
n_burn <- $NBURN
printgen <- $PG
treegen <- $((PG * 5))
ckpt_gen <- 5000
under_prior <- FALSE
log_rates <- TRUE
start_only <- ${START_ONLY:-FALSE}
length_form <- ${LENGTH_FORM:-TRUE}
tree_updown <- ${TREE_UPDOWN:-FALSE}
start_tree <- "${START_TREE:-initial.nwk}"
source("$HERE/dna_fbd.Rev")
CFG
if [ "$NP" -gt 1 ]; then mpirun -np "$NP" rb-mpi "$O.cfg.Rev"; else rb "$O.cfg.Rev"; fi
