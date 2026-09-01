#!/usr/bin/env bash
set -euo pipefail

# One sample per run; no queue submission.
# Usage: bash qc_and_assemble.sh shortread
#        bash qc_and_assemble.sh hifi
# QC/assembly starts from raw reads, not the downstream pgvcom50.fa catalogue.
# Use the software versions and reference genome employed in the study.
MODE="${1:-shortread}"
SAMPLE="${SAMPLE:-sample01}"
THREADS="${THREADS:-8}"
OUTDIR="${OUTDIR:-${SAMPLE}.${MODE}.assembly}"

# VLP and bulk paired-end reads. HOST_INDEX is the pig Bowtie2 index prefix.
READ1="${READ1:-/path/to/sample01.R1.fq.gz}"
READ2="${READ2:-/path/to/sample01.R2.fq.gz}"
HOST_INDEX="${HOST_INDEX:-/path/to/sus_scrofa/index/scrofa_bow2}"
MEGAHIT_MEMORY="${MEGAHIT_MEMORY:-0.4}"

# Set HIFI_READS to existing HiFi FASTA/FASTQ (optionally gzip-compressed)
# to skip CCS generation and BAM conversion.
SUBREADS_BAM="${SUBREADS_BAM:-/path/to/sample01.subreads.bam}"
HIFI_READS="${HIFI_READS:-}"
GENOME_SIZE="${GENOME_SIZE:-100m}"
CANU_MEMORY_GB="${CANU_MEMORY_GB:-55}"

fail() { echo "ERROR: $*" >&2; exit 1; }
require_tool() { command -v "$1" >/dev/null || fail "Missing tool: $1"; }
require_file() { [[ -s "$1" ]] || fail "Missing or empty input: $1"; }

case "$MODE" in
    shortread|hifi) ;;
    *) fail "Usage: bash qc_and_assemble.sh {shortread|hifi}" ;;
esac
[[ "$SAMPLE" =~ ^[A-Za-z0-9][A-Za-z0-9_.-]*$ ]] || fail "Use a simple sample ID."
[[ "$THREADS" =~ ^[1-9][0-9]*$ ]] || fail "THREADS must be positive."

if [[ "$MODE" == shortread ]]; then
    for tool in fastp bowtie2 samtools megahit; do require_tool "$tool"; done
    require_file "$READ1"
    require_file "$READ2"
    # Check all six index components, including large-index (.bt2l) support.
    index_ext=bt2
    [[ -s "${HOST_INDEX}.1.bt2" ]] || index_ext=bt2l
    for part in 1 2 3 4 rev.1 rev.2; do require_file "${HOST_INDEX}.${part}.${index_ext}"; done
else
    require_tool canu
    [[ "$CANU_MEMORY_GB" =~ ^[1-9][0-9]*$ ]] || fail "CANU_MEMORY_GB must be positive."
    if [[ -n "$HIFI_READS" ]]; then
        require_file "$HIFI_READS"
    else
        for tool in ccs samtools gzip awk; do require_tool "$tool"; done
        require_file "$SUBREADS_BAM"
    fi
fi

# Never mix results with a previous run. Select a new OUTDIR when rerunning.
[[ ! -e "$OUTDIR" ]] || fail "Output already exists: $OUTDIR"
mkdir -p "$OUTDIR"
OUTDIR=$(cd "$OUTDIR" && pwd)
mkdir "$OUTDIR/logs"

if [[ "$MODE" == shortread ]]; then
    mkdir "$OUTDIR/01_fastp" "$OUTDIR/02_host_removal"
    QC_R1="$OUTDIR/01_fastp/${SAMPLE}.fastp.R1.fq.gz"
    QC_R2="$OUTDIR/01_fastp/${SAMPLE}.fastp.R2.fq.gz"
    CLEAN_R1="$OUTDIR/02_host_removal/${SAMPLE}.clean.R1.fastq"
    CLEAN_R2="$OUTDIR/02_host_removal/${SAMPLE}.clean.R2.fastq"
    # Older fastp releases cap their worker count at 16.
    FASTP_THREADS=$(( THREADS > 16 ? 16 : THREADS ))

    echo "[1/3] Quality filtering and adapter trimming"
    # --cut_tail is the current name for the original --cut_by_quality3.
    fastp --cut_tail -W 4 -M 20 -n 5 -c -l 50 -w "$FASTP_THREADS" \
        -i "$READ1" -I "$READ2" -o "$QC_R1" -O "$QC_R2" \
        -h "$OUTDIR/01_fastp/${SAMPLE}.fastp.html" \
        -j "$OUTDIR/01_fastp/${SAMPLE}.fastp.json" \
        > "$OUTDIR/logs/fastp.log" 2>&1

    echo "[2/3] Removing reads aligned to the pig reference genome"
    # Keep primary paired reads only when both read and mate are unmapped.
    # Only the pig reference is used; no additional contaminant filtering.
    bowtie2 -p "$THREADS" -x "$HOST_INDEX" -1 "$QC_R1" -2 "$QC_R2" \
        2> "$OUTDIR/logs/bowtie2.log" \
        | samtools view -u -f 12 -F 2304 - 2> "$OUTDIR/logs/samtools_view.log" \
        | samtools sort -n -@ 1 -T "$OUTDIR/02_host_removal/sort_tmp" \
            -o "$OUTDIR/02_host_removal/${SAMPLE}.unmapped.name_sorted.bam" - \
            2> "$OUTDIR/logs/samtools_sort.log"
    samtools fastq -n \
        -1 "$CLEAN_R1" -2 "$CLEAN_R2" -0 /dev/null -s /dev/null \
        "$OUTDIR/02_host_removal/${SAMPLE}.unmapped.name_sorted.bam" \
        > /dev/null 2> "$OUTDIR/logs/samtools_fastq.log"
    require_file "$CLEAN_R1"
    require_file "$CLEAN_R2"

    echo "[3/3] Assembling non-host reads with MEGAHIT"
    megahit --k-min 21 --k-max 141 --k-step 12 --min-contig-len 800 \
        -m "$MEGAHIT_MEMORY" -t "$THREADS" \
        -1 "$CLEAN_R1" -2 "$CLEAN_R2" -o "$OUTDIR/03_megahit" \
        > "$OUTDIR/logs/megahit.log" 2>&1
    ASSEMBLED_FASTA="$OUTDIR/03_megahit/final.contigs.fa"
else
    if [[ -z "$HIFI_READS" ]]; then
        mkdir "$OUTDIR/01_ccs"
        echo "[1/2] Generating CCS reads and converting BAM to FASTQ"
        # CCS infers its output format from the extension; use a supported BAM.
        # Preserve CCS quality/pass defaults rather than inventing study thresholds.
        ccs "$SUBREADS_BAM" "$OUTDIR/01_ccs/${SAMPLE}.ccs.bam" -j "$THREADS" \
            > "$OUTDIR/logs/ccs.log" 2>&1
        HIFI_READS="$OUTDIR/01_ccs/${SAMPLE}.hifi.fastq.gz"
        samtools fastq "$OUTDIR/01_ccs/${SAMPLE}.ccs.bam" \
            2> "$OUTDIR/logs/ccs_fastq.log" | gzip -c > "$HIFI_READS"
        gzip -cd "$HIFI_READS" | awk 'END { exit (NR == 0) }' || fail "No CCS reads generated."
    else
        echo "[1/2] Using existing HiFi reads: $HIFI_READS"
    fi

    echo "[2/2] Assembling HiFi reads with Canu"
    # Retain the original assembly settings; disable automatic grid submission.
    # The original HiFi branch did not specify a host-read removal step.
    canu -p "$SAMPLE" -d "$OUTDIR/02_canu" \
        genomeSize="$GENOME_SIZE" maxInputCoverage=1000 \
        minInputCoverage=5 stopOnLowCoverage=5 \
        batMemory="$CANU_MEMORY_GB" maxMemory="$CANU_MEMORY_GB" \
        maxThreads="$THREADS" useGrid=false -pacbio-hifi "$HIFI_READS" \
        > "$OUTDIR/logs/canu.log" 2>&1
    ASSEMBLED_FASTA="$OUTDIR/02_canu/${SAMPLE}.contigs.fasta"
fi

require_file "$ASSEMBLED_FASTA"
printf '%s\n' "$ASSEMBLED_FASTA" > "$OUTDIR/assembled_contigs.path.txt"
echo "Finished. Assembled contigs: $ASSEMBLED_FASTA"
# Use this FASTA as CONTIGS for pgv_virus_identification.sh. It is not yet pgvcom50.fa.
