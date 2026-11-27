#!/bin/bash
# The whole density ladder: every batch x level x replicate, in order, resumable.
#
#   run_density_all.sh <queries_dir> <workroot> <results.tsv>
#
# LEVELS and SEEDS are environment variables so the ladder can be retuned for a bigger backbone
# without editing this file:
#   LEVELS="500 1000 2000 4000 6446"   SEEDS="1 2 3"
# The top level (>= the backbone size) has no randomness, so it is run for seed 1 only.
#
# Cells are independent and each writes a .done marker, so re-running skips what finished.
# Run this in the background with a heartbeat; it is long.
set -u
QDIR=$1; ROOT=$2; RESULTS=$3
HERE=$(cd "$(dirname "$0")" && pwd)
LEVELS=${LEVELS:-"500 1000 2000 4000 999999"}
SEEDS=${SEEDS:-"1 2 3"}
mkdir -p "$ROOT"
FULL=$(grep -c . "$(dirname "$HERE")/data/backbone_genomes.txt")
echo "backbone has $FULL genomes; levels: $LEVELS; seeds: $SEEDS"

TOTAL=0; DONE=0
for Q in "$QDIR"/batch_*.txt; do for K in $LEVELS; do for S in $SEEDS; do
    if [ "$K" -ge "$FULL" ] && [ "$S" != "1" ]; then continue; fi
    TOTAL=$((TOTAL+1))
done; done; done
echo "$TOTAL cells to run"

START=$(date +%s)
for Q in "$QDIR"/batch_*.txt; do for K in $LEVELS; do for S in $SEEDS; do
    if [ "$K" -ge "$FULL" ] && [ "$S" != "1" ]; then continue; fi
    DONE=$((DONE+1))
    EL=$(( $(date +%s) - START ))
    [ "$DONE" -gt 1 ] && echo "--- cell $DONE/$TOTAL, elapsed ${EL}s, ETA $(( EL/(DONE-1)*(TOTAL-DONE+1) ))s"
    bash "$HERE/run_density.sh" "$Q" "$K" "$S" "$ROOT" "$RESULTS" || echo "!!! cell failed: $Q k=$K s=$S"
done; done; done
echo "ladder finished: $DONE cells, $(( $(date +%s) - START ))s"
