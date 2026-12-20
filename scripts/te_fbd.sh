#!/bin/sh
# Full total-evidence FBD in RevBayes 1.3.2 (scripts/te_fbd.Rev) on a folder made by ffbd_tipdate.py.
#   te_fbd.sh WORK DNA MORPH N_STATES ORIGIN_MIN ORIGIN_MAX OUT_PREFIX SEED [NGEN] [NBURN] [PRINTGEN]
# Environment: CODON=TRUE (DNA = one gene, partitioned by codon position), CONS=file.Rev (defines the vector constraints),
# BACKBONE=TRUE (topology of the living species fixed to WORK/living_backbone.nwk), RHO (default 1), RB (default rb),
# START=tree (dated start tree; default WORK/full_start_dated.nwk. Start each chain with its fossils in different places: two chains
# that share a start can agree on a fossil that never moved),
# MCLOCK=ln (lognormal morphological clock; default strict), CKPT=TRUE (checkpoint to OUT_PREFIX.ckpt; run again after a stop to resume until NGEN generations are in the log).
set -eu
W=$(cd "$1" && pwd); D=$2; M=$3; NS=$4; OLO=$5; OHI=$6; O=$7; SEED=$8; NGEN=${9:-50000}; NBURN=${10:-2000}; PG=${11:-10}
HERE=$(cd "$(dirname "$0")" && pwd)
BB='""'; [ "${BACKBONE:-FALSE}" = TRUE ] && BB="\"$W/living_backbone.nwk\""
CS='""'; [ -n "${CONS:-}" ] && CS="\"$CONS\""
CK='""'; RES=FALSE; NRUN=$NGEN
if [ "${CKPT:-FALSE}" = TRUE ]; then
  CK="\"$O.ckpt\""
  LAST=0; [ -f "$O.log" ] && LAST=$(tail -1 "$O.log" | cut -f1); case $LAST in ''|*[!0-9]*) LAST=0;; esac
  [ "$LAST" -ge "$NGEN" ] && { echo "$O: $LAST of $NGEN generations done"; exit 0; }
  if [ -f "$O.ckpt" ] && [ -f "${O}_mcmc.ckpt" ] && [ -f "$O.log" ]; then
    # resume from the last checkpoint: drop log and tree rows written after it, run the generations still missing
    DONE=$(awk -F' = ' '$1=="iter"{print $2}' "${O}_mcmc.ckpt"); case $DONE in ''|*[!0-9]*) DONE=0;; esac
    [ "$DONE" -ge "$NGEN" ] && { echo "$O: $DONE of $NGEN generations done"; exit 0; }
    for f in "$O.log" "$O.trees"; do awk -F'\t' -v g="$DONE" 'NR==1 || ($1 ~ /^[0-9]+$/ && $1+0 <= g)' "$f" > "$f.tmp" && mv "$f.tmp" "$f"; done
    RES=TRUE; NRUN=$((NGEN - DONE))
  fi
fi
DN='""'; [ -n "$D" ] && DN="\"$D\""
cat > "$O.cfg.Rev" <<CFG
taxa_file <- "$W/rb_taxa.tsv"
dna_file <- $DN
dna_codon <- ${CODON:-FALSE}
morph_file <- "$M"
n_states <- $NS
constraints_rev <- $CS
backbone_file <- $BB
start_tree <- "${START:-$W/full_start_dated.nwk}"
origin_min <- $OLO
origin_max <- $OHI
origin_init <- $(awk -v a="$OLO" -v b="$OHI" 'BEGIN{print (a+b)/2}')
rho <- ${RHO:-1.0}
morph_clock <- "${MCLOCK:-strict}"
out_prefix <- "$O"
seed_val <- $SEED
n_gen <- $NRUN
ckpt_file <- $CK
resume <- $RES
n_burn <- $NBURN
printgen <- $PG
treegen <- $((PG * 5))
source("$HERE/te_fbd.Rev")
CFG
${RB:-rb} "$O.cfg.Rev"
