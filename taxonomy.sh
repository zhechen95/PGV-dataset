#!/usr/bin/env bash
set -euo pipefail

# Taxonomic annotation: PhaGCN2 predictions and vConTACT2 genome clustering.
# Usage: bash taxonomy.sh {all|phagcn2|vcontact2}
# Activate each software environment before running its stage separately.
# Databases/models must be installed beforehand; no queue submission.
# Use the study's software/model versions. ICTV VMR_19-250422_MSL37 is a
# taxonomy reference, not a database name accepted directly by these commands.
# This script does not propagate taxonomy within clusters or merge results.
STAGE="${1:-all}"
CONTIGS="${CONTIGS:-pgvcom50.fa}"
# Preselected COMPLETE genomes from pgvcom50.fa, retaining original contig IDs.
COMPLETE_CONTIGS="${COMPLETE_CONTIGS:-pgvcom50.complete.fa}"
OUTDIR="${OUTDIR:-pgvcom50_taxonomy_output}"
THREADS="${THREADS:-8}"
PHAGCN_DIR="${PHAGCN_DIR:-/path/to/PhaGCN2.0}"
# Software example/default cutoff; replace with the setting used in the study.
PHAGCN_MIN_LEN="${PHAGCN_MIN_LEN:-8000}"
# None clusters the supplied complete genomes without bundled references.
# If references were used, specify the exact installed vConTACT2 database.
VCONTACT_DB="${VCONTACT_DB:-None}"
# Optional ClusterONE JAR path; leave empty if discoverable in the environment.
CLUSTERONE_JAR="${CLUSTERONE_JAR:-}"

fail() { echo "ERROR: $*" >&2; exit 1; }
require_tool() { command -v "$1" >/dev/null || fail "Missing tool: $1"; }
require_file() { [[ -s "$1" ]] || fail "Missing or empty file: $1"; }
abspath() { printf '%s/%s\n' "$(cd "$(dirname "$1")" && pwd)" "$(basename "$1")"; }
selected() { [[ "$STAGE" == all || "$STAGE" == "$1" ]]; }

case "$STAGE" in
    all|phagcn2|vcontact2) ;;
    *) fail "Usage: bash taxonomy.sh {all|phagcn2|vcontact2}" ;;
esac
[[ "$THREADS" =~ ^[1-9][0-9]*$ ]] || fail "THREADS must be positive."
require_file "$CONTIGS"
CONTIGS=$(abspath "$CONTIGS")
if selected phagcn2; then
    require_tool python
    require_file "$PHAGCN_DIR/run_Speed_up.py"
    PHAGCN_DIR=$(cd "$PHAGCN_DIR" && pwd)
    [[ "$PHAGCN_MIN_LEN" =~ ^[1-9][0-9]*$ ]] || fail "PHAGCN_MIN_LEN must be positive."
    [[ ! -e "$PHAGCN_DIR/pgv_taxonomy_result" ]] || fail "Use a clean PhaGCN2 installation."
fi
C1_ARGS=()
if selected vcontact2; then
    require_file "$COMPLETE_CONTIGS"
    COMPLETE_CONTIGS=$(abspath "$COMPLETE_CONTIGS")
    for tool in prodigal vcontact2_gene2genome vcontact2 diamond mcl java; do
        require_tool "$tool"
    done
    if [[ -n "$CLUSTERONE_JAR" ]]; then
        require_file "$CLUSTERONE_JAR"
        CLUSTERONE_JAR=$(abspath "$CLUSTERONE_JAR")
        C1_ARGS=(--c1-bin "$CLUSTERONE_JAR")
    fi
fi

mkdir -p "$OUTDIR"
OUTDIR=$(cd "$OUTDIR" && pwd)
# Upstream programs construct shell commands internally: avoid unsafe paths.
for path in "$CONTIGS" "$OUTDIR" "$PHAGCN_DIR" "$COMPLETE_CONTIGS" "$CLUSTERONE_JAR"; do
    [[ "$path" != *[!a-zA-Z0-9_./:-]* ]] || fail "Use simple paths without spaces or shell metacharacters: $path"
done
if selected phagcn2; then
    [[ "$OUTDIR/" != "$PHAGCN_DIR/"* ]] || fail "OUTDIR must not be inside PHAGCN_DIR."
fi
mkdir -p "$OUTDIR/logs"
if [[ -f "$OUTDIR/input_contigs.path.txt" ]]; then
    [[ "$(< "$OUTDIR/input_contigs.path.txt")" == "$CONTIGS" ]] || fail "OUTDIR belongs to another input."
else
    printf '%s\n' "$CONTIGS" > "$OUTDIR/input_contigs.path.txt"
fi
for step in phagcn2 vcontact2; do
    if selected "$step"; then
        [[ ! -e "$OUTDIR/$step" ]] || fail "Stage output already exists: $OUTDIR/$step"
    fi
done

# 1. PhaGCN2: annotate viral contigs using the installed model/reference set.
# Use a private copy because PhaGCN2 writes intermediate files in its program
# directory. This also copies models/databases and requires additional disk space.
# Requires the run_Speed_up.py CLI with --outpath; THREADS does not control it.
if selected phagcn2; then
    echo "[1/2] PhaGCN2: predicting viral taxonomy"
    mkdir "$OUTDIR/phagcn2"
    cp -RL "$PHAGCN_DIR/." "$OUTDIR/phagcn2/"
    (
        cd "$OUTDIR/phagcn2"
        export MKL_SERVICE_FORCE_INTEL=1
        python run_Speed_up.py --contigs "$CONTIGS" \
            --len "$PHAGCN_MIN_LEN" --outpath pgv_taxonomy_result
    ) > "$OUTDIR/logs/phagcn2.log" 2>&1
    require_file "$OUTDIR/phagcn2/pgv_taxonomy_result/final_prediction.csv"
    echo "PhaGCN2 predictions: $OUTDIR/phagcn2/pgv_taxonomy_result/final_prediction.csv"
fi

# 2. vConTACT2: predict proteins, map them to genomes, and cluster genomes.
# A viral cluster is not by itself an assigned family or a phylogenetic clade.
if selected vcontact2; then
    echo "[2/2] vConTACT2: clustering complete viral genomes"
    mkdir "$OUTDIR/vcontact2"
    printf '%s\n' "$COMPLETE_CONTIGS" > "$OUTDIR/vcontact2/input_complete.path.txt"
    PROTEINS="$OUTDIR/vcontact2/pgvcom50.complete.faa"
    GENE2GENOME="$OUTDIR/vcontact2/gene_to_genome.csv"
    prodigal -i "$COMPLETE_CONTIGS" -a "$PROTEINS" -p meta \
        -f gff -o "$OUTDIR/vcontact2/pgvcom50.complete.gff" \
        > "$OUTDIR/logs/prodigal_taxonomy.log" 2>&1
    require_file "$PROTEINS"
    vcontact2_gene2genome -p "$PROTEINS" -o "$GENE2GENOME" -s Prodigal-FAA \
        > "$OUTDIR/logs/gene2genome.log" 2>&1
    require_file "$GENE2GENOME"
    vcontact2 --raw-proteins "$PROTEINS" --proteins-fp "$GENE2GENOME" \
        --db "$VCONTACT_DB" --rel-mode Diamond --pcs-mode MCL \
        --vcs-mode ClusterONE --threads "$THREADS" "${C1_ARGS[@]}" \
        --output-dir "$OUTDIR/vcontact2/network" \
        > "$OUTDIR/logs/vcontact2.log" 2>&1
    require_file "$OUTDIR/vcontact2/network/genome_by_genome_overview.csv"
    echo "vConTACT2 results: $OUTDIR/vcontact2/network"
fi

echo "Finished selected stage(s). Results and logs: $OUTDIR"
