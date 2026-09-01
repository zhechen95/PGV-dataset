#!/usr/bin/env bash
set -euo pipefail

# Candidate auxiliary metabolic gene (AMG) detection using two workflows:
#   pgvcom50.fa -> VirSorter2 -> DRAM-v annotate -> DRAM-v distill
#   pgvcom50.fa -> VIBRANT -> AMG annotations
# Usage: bash amg_detection.sh {all|virsorter2|annotate|distill|vibrant}
# Run separate stages after activating the corresponding software environment.
# This example uses the DRAM-v 1.x CLI (DRAM-v.py), not the DRAM2 CLI.
# All tool databases must already be installed/configured. No queue submission.
# Use the software/database versions and final curation criteria from the study.
STAGE="${1:-all}"
CONTIGS="${CONTIGS:-pgvcom50.fa}"
OUTDIR="${OUTDIR:-pgvcom50_AMG_output}"
THREADS="${THREADS:-8}"

VS2_DB="${VS2_DB:-/path/to/virsorter2/db}"
VS2_GROUPS="${VS2_GROUPS:-dsDNAphage,NCLDV,RNA,ssDNA,lavidaviridae}"
VIBRANT_DB="${VIBRANT_DB:-/path/to/VIBRANT/databases}"
VIBRANT_FILES="${VIBRANT_FILES:-/path/to/VIBRANT/files}"
# Leave empty to use the databases registered in the DRAM environment.
# Optional --config_loc requires a DRAM-v version that supports this argument.
DRAM_CONFIG="${DRAM_CONFIG:-}"
# These are DRAM-v software defaults, not additional study-specific cutoffs.
DRAM_MIN_CONTIG_SIZE="${DRAM_MIN_CONTIG_SIZE:-2500}"
DRAM_MAX_AUX_SCORE="${DRAM_MAX_AUX_SCORE:-3}"

fail() { echo "ERROR: $*" >&2; exit 1; }
require_tool() { command -v "$1" >/dev/null || fail "Missing tool: $1"; }
require_file() { [[ -s "$1" ]] || fail "Missing or empty file: $1"; }
require_dir() { [[ -d "$1" ]] || fail "Missing directory: $1"; }
selected() { [[ "$STAGE" == all || "$STAGE" == "$1" ]]; }

case "$STAGE" in
    all|virsorter2|annotate|distill|vibrant) ;;
    *) fail "Usage: bash amg_detection.sh {all|virsorter2|annotate|distill|vibrant}" ;;
esac
[[ "$THREADS" =~ ^[1-9][0-9]*$ ]] || fail "THREADS must be positive."
require_file "$CONTIGS"
CONTIGS="$(cd "$(dirname "$CONTIGS")" && pwd)/$(basename "$CONTIGS")"
BASE="${CONTIGS##*/}"
BASE="${BASE%.*}"

# Validate only the selected tools, so stages can run in different environments.
if selected virsorter2; then
    require_tool virsorter
    require_dir "$VS2_DB"
fi
DRAM_CONFIG_ARGS=()
if selected annotate || selected distill; then
    require_tool DRAM-v.py
    [[ "$DRAM_MIN_CONTIG_SIZE" =~ ^[0-9]+$ ]] || fail "DRAM_MIN_CONTIG_SIZE must be nonnegative."
    [[ "$DRAM_MAX_AUX_SCORE" =~ ^[1-5]$ ]] || fail "DRAM_MAX_AUX_SCORE must be 1-5."
    if [[ -n "$DRAM_CONFIG" ]]; then
        require_file "$DRAM_CONFIG"
        DRAM_CONFIG_ARGS=(--config_loc "$DRAM_CONFIG")
    fi
fi
if selected vibrant; then
    require_tool VIBRANT_run.py
    require_dir "$VIBRANT_DB"
    require_dir "$VIBRANT_FILES"
fi

mkdir -p "$OUTDIR"
OUTDIR=$(cd "$OUTDIR" && pwd)
# Upstream programs may construct unquoted shell commands internally.
for path in "$CONTIGS" "$OUTDIR" "$VS2_DB" "$VIBRANT_DB" "$VIBRANT_FILES"; do
    [[ ! "$path" =~ [[:space:]] ]] || fail "Use paths without whitespace: $path"
done
mkdir -p "$OUTDIR/logs"
if [[ -f "$OUTDIR/input_contigs.path.txt" ]]; then
    [[ "$(< "$OUTDIR/input_contigs.path.txt")" == "$CONTIGS" ]] || fail "OUTDIR belongs to another input."
else
    printf '%s\n' "$CONTIGS" > "$OUTDIR/input_contigs.path.txt"
fi
for step in virsorter2 annotate distill vibrant; do
    if selected "$step"; then
        [[ ! -e "$OUTDIR/$step" ]] || fail "Stage output already exists: $OUTDIR/$step"
    fi
done

DRAM_FASTA="$OUTDIR/virsorter2/for-dramv/final-viral-combined-for-dramv.fa"
DRAM_AFFI="$OUTDIR/virsorter2/for-dramv/viral-affi-contigs-for-dramv.tab"
ANNOTATIONS="$OUTDIR/annotate/annotations.tsv"

# 1. Prepare BOTH DRAM-v inputs from the same VirSorter2 run.
# Do not substitute pgvcom50.fa or final-viral-combined.fa for DRAM_FASTA:
# the for-dramv files use compatible sequence names and gene-context records.
if selected virsorter2; then
    echo "[1/4] VirSorter2: preparing DRAM-v inputs"
    virsorter run -i "$CONTIGS" -w "$OUTDIR/virsorter2" \
        -d "$VS2_DB" -j "$THREADS" --include-groups "$VS2_GROUPS" \
        --prep-for-dramv all > "$OUTDIR/logs/virsorter2.log" 2>&1
    require_file "$DRAM_FASTA"
    require_file "$DRAM_AFFI"
fi

# 2. Annotate genes and assign auxiliary scores and AMG flags.
# DRAM-v is supplied only the viruses retained by VirSorter2; this need not
# include every input genome. The minimum contig size also limits annotation.
if selected annotate; then
    require_file "$DRAM_FASTA"
    require_file "$DRAM_AFFI"
    echo "[2/4] DRAM-v: annotating viral genes"
    DRAM-v.py annotate -i "$DRAM_FASTA" -v "$DRAM_AFFI" \
        -o "$OUTDIR/annotate" --threads "$THREADS" \
        --min_contig_size "$DRAM_MIN_CONTIG_SIZE" "${DRAM_CONFIG_ARGS[@]}" \
        > "$OUTDIR/logs/dramv_annotate.log" 2>&1
    require_file "$ANNOTATIONS"
fi

# 3. Summarize candidate AMGs using DRAM-v's own distillation rules.
# The default includes the M flag, excludes V/A/P flags, and uses score <=3.
# No additional --remove_transposons or --remove_fs filtering is imposed.
# annotations.tsv contains ALL annotated genes; it is not itself an AMG list.
if selected distill; then
    require_file "$ANNOTATIONS"
    echo "[3/4] DRAM-v: summarizing candidate AMGs"
    DRAM-v.py distill -i "$ANNOTATIONS" -o "$OUTDIR/distill" \
        --max_auxiliary_score "$DRAM_MAX_AUX_SCORE" "${DRAM_CONFIG_ARGS[@]}" \
        > "$OUTDIR/logs/dramv_distill.log" 2>&1
    require_file "$OUTDIR/distill/amg_summary.tsv"
    echo "DRAM-v candidate AMG summary: $OUTDIR/distill/amg_summary.tsv"
fi

# 4. Independently identify/annotate viruses and candidate AMGs with VIBRANT.
# Retain the earlier VIBRANT command settings (including no -virome flag).
# Defaults require >=1000 bp and >=4 ORFs; not all input genomes may be retained.
if selected vibrant; then
    echo "[4/4] VIBRANT: identifying candidate AMGs"
    mkdir "$OUTDIR/vibrant"
    VIBRANT_run.py -i "$CONTIGS" -t "$THREADS" \
        -folder "$OUTDIR/vibrant" -d "$VIBRANT_DB" -m "$VIBRANT_FILES" \
        > "$OUTDIR/logs/vibrant.log" 2>&1
    VIBRANT_RESULTS="$OUTDIR/vibrant/VIBRANT_${BASE}/VIBRANT_results_${BASE}"
    VIBRANT_AMGS="$VIBRANT_RESULTS/VIBRANT_AMG_individuals_${BASE}.tsv"
    require_file "$VIBRANT_AMGS"
    echo "VIBRANT candidate AMG table: $VIBRANT_AMGS"
fi

# Retain native gene/scaffold IDs, coordinates, sequences, and annotations.
# Tools can predict different ORFs and viral fragments: do not join on gene IDs
# or add their AMG row counts. Reconcile loci before study-specific integration.
# These are candidate AMGs, not experimentally validated metabolic functions.
echo "Finished selected stage(s). Results and logs: $OUTDIR"
