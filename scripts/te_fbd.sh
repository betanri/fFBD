#!/bin/sh
# Full total-evidence FBD in RevBayes 1.3.2 (scripts/te_fbd.Rev) on a folder made by ffbd_tipdate.py.
#   te_fbd.sh WORK DNA MORPH N_STATES ORIGIN_MIN ORIGIN_MAX OUT_PREFIX SEED [NGEN] [NBURN] [PRINTGEN]
# Environment: CODON=TRUE (DNA = one gene, partitioned by codon position), CONS=file.Rev (defines the vector constraints),
# BACKBONE=TRUE (topology of the living species fixed to WORK/living_backbone.nwk), RHO (default 1), RB (default rb).
set -eu
W=$(cd "$1" && pwd); D=$2; M=$3; NS=$4; OLO=$5; OHI=$6; O=$7; SEED=$8; NGEN=${9:-50000}; NBURN=${10:-2000}; PG=${11:-10}
HERE=$(cd "$(dirname "$0")" && pwd)
BB='""'; [ "${BACKBONE:-FALSE}" = TRUE ] && BB="\"$W/living_backbone.nwk\""
CS='""'; [ -n "${CONS:-}" ] && CS="\"$CONS\""
DN='""'; [ -n "$D" ] && DN="\"$D\""
cat > "$O.cfg.Rev" <<CFG
taxa_file <- "$W/rb_taxa.tsv"
dna_file <- $DN
dna_codon <- ${CODON:-FALSE}
morph_file <- "$M"
n_states <- $NS
constraints_rev <- $CS
backbone_file <- $BB
start_tree <- "$W/full_start_dated.nwk"
origin_min <- $OLO
origin_max <- $OHI
origin_init <- $(awk -v a="$OLO" -v b="$OHI" 'BEGIN{print (a+b)/2}')
rho <- ${RHO:-1.0}
out_prefix <- "$O"
seed_val <- $SEED
n_gen <- $NGEN
n_burn <- $NBURN
printgen <- $PG
treegen <- $((PG * 5))
source("$HERE/te_fbd.Rev")
CFG
${RB:-rb} "$O.cfg.Rev"
