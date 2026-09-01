#!/usr/bin/env bash
set -euo pipefail

# Cluster viral genomes into species-level vOTUs (95% ANI over 85% coverage).
# Usage: bash votu_clustering.sh
# BLASTANI and CLUSTER_PY refer to blastani.py and cluster.py used in this study.
INPUT_FA="${INPUT_FA:-all_viral_genomes.fa}"
OUTDIR="${OUTDIR:-pgvcom50_vOTU_clustering}"
THREADS="${THREADS:-8}"
BLASTANI="${BLASTANI:-/path/to/blastani.py}"
CLUSTER_PY="${CLUSTER_PY:-/path/to/cluster.py}"

fail() { echo "ERROR: $*" >&2; exit 1; }
require_file() { [[ -s "$1" ]] || fail "Missing or empty file: $1"; }
require_tool() { command -v "$1" >/dev/null || fail "Missing tool: $1"; }

require_file "$INPUT_FA"
require_file "$BLASTANI"
require_file "$CLUSTER_PY"
for tool in python makeblastdb blastn seqkit; do require_tool "$tool"; done
[[ "$THREADS" =~ ^[1-9][0-9]*$ ]] || fail "THREADS must be positive."
[[ ! -e "$OUTDIR" ]] || fail "Output already exists: $OUTDIR"
mkdir -p "$OUTDIR/logs" "$OUTDIR/blastdb"
OUTDIR=$(cd "$OUTDIR" && pwd)
INPUT_FA=$(cd "$(dirname "$INPUT_FA")" && pwd)/$(basename "$INPUT_FA")

BLAST_DB="$OUTDIR/blastdb/viral_genomes"
BLAST_TSV="$OUTDIR/all_vs_all.blast.tsv"
ANI_TSV="$OUTDIR/all_vs_all.ani.tsv"
CLUSTERS="$OUTDIR/clusters_ani95_af85.tsv"
REP_IDS="$OUTDIR/pgvcom50.ids"
REP_FA="$OUTDIR/pgvcom50.fa"

echo "[1/5] Building nucleotide database"
makeblastdb -in "$INPUT_FA" -dbtype nucl -parse_seqids -out "$BLAST_DB" \
    > "$OUTDIR/logs/makeblastdb.log" 2>&1

echo "[2/5] All-versus-all BLASTn"
blastn -task megablast -query "$INPUT_FA" -db "$BLAST_DB" \
    -outfmt '6 std qlen slen' -max_target_seqs 25000 \
    -perc_identity 90 -num_threads "$THREADS" -out "$BLAST_TSV" \
    > "$OUTDIR/logs/blastn.log" 2>&1
require_file "$BLAST_TSV"

echo "[3/5] Calculating pairwise ANI and alignment coverage"
python "$BLASTANI" -i "$BLAST_TSV" -o "$ANI_TSV" \
    > "$OUTDIR/logs/blastani.log" 2>&1
require_file "$ANI_TSV"

echo "[4/5] Clustering at 95% ANI and 85% alignment fraction"
python "$CLUSTER_PY" --fna "$INPUT_FA" --ani "$ANI_TSV" --out "$CLUSTERS" \
    --min_ani 95 --min_qcov 0 --min_tcov 85 \
    > "$OUTDIR/logs/cluster.log" 2>&1
require_file "$CLUSTERS"

echo "[5/5] Extracting vOTU representatives"
cut -f1 "$CLUSTERS" > "$REP_IDS"
seqkit grep -f "$REP_IDS" "$INPUT_FA" -o "$REP_FA" \
    > "$OUTDIR/logs/seqkit.log" 2>&1
require_file "$REP_FA"
[[ "$(wc -l < "$CLUSTERS")" -eq "$(grep -c '^>' "$REP_FA")" ]] || \
    fail "Cluster and representative counts differ."

echo "vOTU representatives: $REP_FA"
echo "Cluster membership: $CLUSTERS"
