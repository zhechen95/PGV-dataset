#!/usr/bin/env bash
set -euo pipefail

# Requirements: MinCED (and Java), NCBI BLAST+, and standard Unix tools.
# Run from the directory containing pgvcom50.fa after editing the paths below.
# Each genome directory must contain one uncompressed .fa/.fna/.fasta per genome
# directly in that directory. Filenames must not contain whitespace or "__".
VIRAL_FASTA="${VIRAL_FASTA:-pgvcom50.fa}"
UHGG_DIR="${UHGG_DIR:-/path/to/UHGG_genomes}"
MAG_DIR="${MAG_DIR:-/path/to/study_MAGs}"
OUTDIR="${OUTDIR:-hostprediction_output}"
THREADS="${THREADS:-16}"

for tool in minced makeblastdb blastn awk sort; do
    command -v "$tool" >/dev/null || { echo "Missing tool: $tool" >&2; exit 1; }
done
[[ -s "$VIRAL_FASTA" ]] || { echo "Missing viral FASTA: $VIRAL_FASTA" >&2; exit 1; }
[[ -d "$UHGG_DIR" && -d "$MAG_DIR" ]] || { echo "Set UHGG_DIR and MAG_DIR." >&2; exit 1; }
[[ "$THREADS" =~ ^[1-9][0-9]*$ ]] || { echo "THREADS must be positive." >&2; exit 1; }

# Use a new directory for each run to avoid mixing old and new results.
mkdir "$OUTDIR"
mkdir -p "$OUTDIR/minced/UHGG" "$OUTDIR/minced/MAG" "$OUTDIR/blastdb"
printf 'spacer_id\tsource\tgenome_file\toriginal_spacer_id\n' > "$OUTDIR/spacer_to_genome.tsv"

# 1. Predict CRISPR spacers using the default MinCED detection parameters.
# -spacers only enables FASTA output; it does not change detection thresholds.
extract_spacers() {
    local source="$1" genome_dir="$2"
    local genome genome_file prefix spacer_fasta
    local -a genomes
    shopt -s nullglob
    genomes=("$genome_dir"/*.fa "$genome_dir"/*.fna "$genome_dir"/*.fasta)
    if (( ${#genomes[@]} == 0 )); then
        echo "No genome FASTA files in $genome_dir" >&2
        exit 1
    fi
    : > "$OUTDIR/${source}.spacers.fa"
    for genome in "${genomes[@]}"; do
        genome_file="${genome##*/}"
        if [[ "$genome_file" =~ [[:space:]] || "$genome_file" == *"__"* ]]; then
            echo "Unsupported genome filename: $genome_file" >&2
            exit 1
        fi
        prefix="$OUTDIR/minced/$source/$genome_file"
        minced -spacers "$genome" "${prefix}.txt" > "${prefix}.log" 2>&1
        # MinCED appends "_spacers.fa" to the supplied output filename.
        spacer_fasta="${prefix}.txt_spacers.fa"
        [[ -f "$spacer_fasta" ]] || { echo "Missing MinCED output: $spacer_fasta" >&2; exit 1; }

        # Prefix spacer IDs to retain their genome of origin after combining files.
        # Identical sequences from different genomes are deliberately retained.
        awk -v source="$source" -v genome="$genome_file" \
            -v map="$OUTDIR/spacer_to_genome.tsv" '
            BEGIN { OFS = "\t" }
            /^>/ {
                original = substr($1, 2)
                id = source "__" genome "__" original
                print ">" id
                print id, source, genome, original >> map
                next
            }
            { print }
        ' "$spacer_fasta" >> "$OUTDIR/${source}.spacers.fa"
    done
}

echo "[1/3] Predicting spacers from UHGG and study MAGs"
extract_spacers UHGG "$UHGG_DIR"
extract_spacers MAG "$MAG_DIR"
cat "$OUTDIR/UHGG.spacers.fa" "$OUTDIR/MAG.spacers.fa" > "$OUTDIR/all.spacers.fa"
[[ -s "$OUTDIR/all.spacers.fa" ]] || { echo "No spacers detected." >&2; exit 1; }

# 2. Build a nucleotide BLAST database from the example viral genome catalogue.
echo "[2/3] Building the pgvcom50 nucleotide database"
makeblastdb -in "$VIRAL_FASTA" -dbtype nucl -parse_seqids \
    -out "$OUTDIR/blastdb/pgvcom50" > "$OUTDIR/makeblastdb.log" 2>&1

# 3. Align bacterial spacers (queries) against viral genomes (subjects).
# Retain all possible subject targets, rather than only the default top 500.
VIRAL_COUNT=$(awk '/^>/ { n++ } END { print n+0 }' "$VIRAL_FASTA")
[[ "$VIRAL_COUNT" -gt 0 ]] || { echo "No viral FASTA records." >&2; exit 1; }
echo "[3/3] Running BLASTn-short and filtering spacer matches"
blastn -task blastn-short \
    -query "$OUTDIR/all.spacers.fa" \
    -db "$OUTDIR/blastdb/pgvcom50" \
    -num_threads "$THREADS" \
    -max_target_seqs "$VIRAL_COUNT" \
    -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen" \
    -out "$OUTDIR/spacer_vs_pgvcom50.raw.tsv"

# Columns 1-12: standard BLAST tabular output; column 13: full spacer length.
# Keep full-length, ungapped HSPs with at most one mismatch.
# This filters reported local alignments; it does not extend clipped HSP ends.
awk -F '\t' '
    $4 == $13 && $5 <= 1 && $6 == 0 &&
    (($7 == 1 && $8 == $13) || ($8 == 1 && $7 == $13))
' "$OUTDIR/spacer_vs_pgvcom50.raw.tsv" > "$OUTDIR/spacer_vs_pgvcom50.filtered.tsv"

# Unique virus-spacer links; join spacer_id to spacer_to_genome.tsv for host MAGs.
{
    printf 'viral_contig_id\tspacer_id\n'
    awk -F '\t' 'BEGIN { OFS = "\t" } { print $2, $1 }' \
        "$OUTDIR/spacer_vs_pgvcom50.filtered.tsv" | LC_ALL=C sort -u
} > "$OUTDIR/virus_spacer_links.tsv"

echo "Finished. Filtered matches: $OUTDIR/spacer_vs_pgvcom50.filtered.tsv"
echo "Spacer origins: $OUTDIR/spacer_to_genome.tsv"
