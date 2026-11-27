#!/bin/bash
# One clade-holdout test: remove a taxon from the backbone, re-place its genomes, score the result.
#   run_holdout.sh <rank> <taxon> [workdir]
set -e
RANK=$1; TAXON=$2; WORK=${3:-/tmp/holdout_$TAXON}
HERE=$(cd "$(dirname "$0")/.." && pwd)
PY=${PLACER_PYTHON:-python3}
RECON=${PLACER_RECONCILIATIONS_SOURCE:?set PLACER_RECONCILIATIONS_SOURCE to the reconciliations directory}
GENOMES=${BACKBONE_GENOME_DIR:?set BACKBONE_GENOME_DIR to the directory of backbone genome FASTAs}
mkdir -p "$WORK"
PLACER_DATA=$HERE/data $PY "$HERE/tests/build_holdout.py" --rank "$RANK" --taxon "$TAXON" \
    --out "$WORK/data" --reconciliations "$RECON"
$PY - "$WORK" "$GENOMES" <<'PYEOF'
import json, os, sys
work, gdir = sys.argv[1], sys.argv[2]
held = json.load(open(f"{work}/data/holdout.json"))["genomes"]
paths = [f"{gdir}/{g}.fna" for g in held]
found = [p for p in paths if os.path.exists(p)]
open(f"{work}/genomes.txt", "w").write("\n".join(found) + "\n")
if len(found) < len(held):
    print(f"  WARNING: {len(held) - len(found)} of {len(held)} held-out genomes have no FASTA in "
          f"{gdir} and cannot be re-placed; the score covers the other {len(found)}")
PYEOF
${SNAKEMAKE:-snakemake} -s "$HERE/placement.smk" --cores "${CORES:-8}" \
    --config genome_list="$WORK/genomes.txt" output_directory="$WORK/out" max_chunks="${CHUNKS:-20}" \
             placer_data="$WORK/data" ani_screen=true
PLACER_RECONCILIATIONS="$WORK/data/reconciliations" $PY "$HERE/tests/score_holdout.py" "$WORK/data" "$WORK/out" --quiet
