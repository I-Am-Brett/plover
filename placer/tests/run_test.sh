#!/bin/bash
# Regression test: place 10 genomes and compare the calls with tests/fixtures/expected_calls.tsv.
# Needs prodigal-gv, hmmsearch/hmmalign/hmmbuild, epa-ng and python on PATH (or use --use-conda).
#
#   bash tests/run_test.sh [workdir]
set -e
HERE=$(cd "$(dirname "$0")/.." && pwd)
WORK=${1:-$(mktemp -d)}
mkdir -p "$WORK"
SNAKE=${SNAKEMAKE:-snakemake}
ls "$HERE"/tests/fixtures/genomes/*.fasta > "$WORK/genomes.txt"
$SNAKE -s "$HERE/placement.smk" --cores "${CORES:-4}" --rerun-triggers mtime \
    --config genome_list="$WORK/genomes.txt" output_directory="$WORK/out" max_chunks="${CHUNKS:-4}" ani_screen=false \
    ${SNAKEMAKE_ARGS:-}
cut -f1,11,13,15,17,19 "$WORK/out/placements.tsv" | sort > "$WORK/calls.tsv"
if diff -q "$WORK/calls.tsv" "$HERE/tests/fixtures/expected_calls.tsv" > /dev/null; then
    echo "PASS: calls match tests/fixtures/expected_calls.tsv ($(($(wc -l < "$WORK/calls.tsv") - 1)) genomes)"
else
    echo "FAIL: calls differ from the expected file"; diff "$HERE/tests/fixtures/expected_calls.tsv" "$WORK/calls.tsv" | head -20; exit 1
fi
