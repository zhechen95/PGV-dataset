#!/usr/bin/env bash
set -euo pipefail

# Usage: bash pgv_virus_identification.sh {all|virsorter2|vibrant|deepvirfinder}
# Run individual stages in their respective software environments if needed.
# No queue submission. Use the versions/databases employed in the study.
# pgvcom50.fa is the example input; for primary discovery, supply the assembled
# contigs from qc_and_assemble.sh instead of the final viral catalogue.
# This script saves independent predictions, not a final curated viral catalogue.
STAGE="${1:-all}"
CONTIGS="${CONTIGS:-pgvcom50.fa}"
OUTDIR="${OUTDIR:-PGVvirusidentify_output}"
THREADS="${THREADS:-8}"

VS2_DB="${VS2_DB:-/path/to/virsorter2/db}"
VS2_GROUPS="${VS2_GROUPS:-dsDNAphage,NCLDV,RNA,ssDNA,lavidaviridae}"
VIBRANT_DB="${VIBRANT_DB:-/path/to/VIBRANT/databases}"
VIBRANT_FILES="${VIBRANT_FILES:-/path/to/VIBRANT/files}"
DVF_SCRIPT="${DVF_SCRIPT:-/path/to/DeepVirFinder/dvf.py}"
DVF_PYTHON="${DVF_PYTHON:-python}"
# Leave unset to use the models directory adjacent to dvf.py.
DVF_MODELS="${DVF_MODELS:-}"

fail() { echo "ERROR: $*" >&2; exit 1; }
require_tool() { command -v "$1" >/dev/null || fail "Missing tool: $1"; }
require_dir() { [[ -d "$1" ]] || fail "Missing directory: $1"; }
selected() { [[ "$STAGE" == all || "$STAGE" == "$1" ]]; }

case "$STAGE" in
    all|virsorter2|vibrant|deepvirfinder) ;;
    *) fail "Usage: bash pgv_virus_identification.sh {all|virsorter2|vibrant|deepvirfinder}" ;;
esac
[[ "$THREADS" =~ ^[1-9][0-9]*$ ]] || fail "THREADS must be positive."
[[ -s "$CONTIGS" ]] || fail "Missing or empty contig FASTA: $CONTIGS"
CONTIGS="$(cd "$(dirname "$CONTIGS")" && pwd)/$(basename "$CONTIGS")"

# Check selected tools and databases before starting a potentially long run.
if selected virsorter2; then
    require_tool virsorter
    require_dir "$VS2_DB"
fi
if selected vibrant; then
    require_tool VIBRANT_run.py
    require_dir "$VIBRANT_DB"
    require_dir "$VIBRANT_FILES"
fi
if selected deepvirfinder; then
    require_tool "$DVF_PYTHON"
    [[ -s "$DVF_SCRIPT" ]] || fail "Set DVF_SCRIPT to dvf.py."
    DVF_MODELS="${DVF_MODELS:-$(dirname "$DVF_SCRIPT")/models}"
    require_dir "$DVF_MODELS"
fi

mkdir -p "$OUTDIR"
OUTDIR=$(cd "$OUTDIR" && pwd)
# Some upstream programs build unquoted shell commands internally.
for path in "$CONTIGS" "$OUTDIR" "$VS2_DB" "$VIBRANT_DB" "$VIBRANT_FILES"; do
    [[ ! "$path" =~ [[:space:]] ]] || fail "Use paths without whitespace: $path"
done
for stage in virsorter2 vibrant deepvirfinder; do
    if selected "$stage"; then
        [[ ! -e "$OUTDIR/$stage" ]] || fail "Stage output already exists: $OUTDIR/$stage"
    fi
done
mkdir -p "$OUTDIR/logs"
# Separate invocations may share OUTDIR, but must use the same input file.
if [[ -f "$OUTDIR/input_contigs.path.txt" ]]; then
    [[ "$(< "$OUTDIR/input_contigs.path.txt")" == "$CONTIGS" ]] || fail "OUTDIR belongs to another input."
else
    printf '%s\n' "$CONTIGS" > "$OUTDIR/input_contigs.path.txt"
fi

# 1. VirSorter2: retain the five groups used in the original script.
if selected virsorter2; then
    echo "Running VirSorter2"
    virsorter run -d "$VS2_DB" -j "$THREADS" \
        --include-groups "$VS2_GROUPS" -i "$CONTIGS" \
        -w "$OUTDIR/virsorter2" all > "$OUTDIR/logs/virsorter2.log" 2>&1
    echo "VirSorter2 results: $OUTDIR/virsorter2/final-viral-score.tsv"
fi

# 2. VIBRANT: -d contains HMM databases; -m contains auxiliary/model files.
# Default minimum length/ORF requirements are unchanged (1000 bp / 4 ORFs).
if selected vibrant; then
    echo "Running VIBRANT"
    mkdir "$OUTDIR/vibrant"
    VIBRANT_run.py -t "$THREADS" -i "$CONTIGS" \
        -folder "$OUTDIR/vibrant" -d "$VIBRANT_DB" -m "$VIBRANT_FILES" \
        > "$OUTDIR/logs/vibrant.log" 2>&1
    echo "VIBRANT results: $OUTDIR/vibrant"
fi

# 3. DeepVirFinder: retain per-contig scores and P values for later filtering.
if selected deepvirfinder; then
    echo "Running DeepVirFinder"
    mkdir "$OUTDIR/deepvirfinder"
    "$DVF_PYTHON" "$DVF_SCRIPT" -c "$THREADS" -i "$CONTIGS" \
        -m "$DVF_MODELS" -o "$OUTDIR/deepvirfinder" \
        > "$OUTDIR/logs/deepvirfinder.log" 2>&1
    echo "DeepVirFinder results: $OUTDIR/deepvirfinder"
fi

# No new score cutoffs, union/intersection rules, pVOG filtering, or
# dereplication criteria are assumed here; add the study-specific curation later.
echo "Commands completed. Inspect tool logs and prediction files in: $OUTDIR"
