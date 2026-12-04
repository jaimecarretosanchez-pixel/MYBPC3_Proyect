#!/bin/bash
# ==============================================================================
# Paired-end RNA-seq read alignment with STAR and BAM indexing with samtools
#
# Required environment variables (via shell or .env at project root):
#   STAR_GENOME_DIR   Path to the STAR genome index (GRCh38)
#   RAW_FASTQ_DIR     Directory containing *_1.fq.gz and *_2.fq.gz read pairs
#
# Optional variables:
#   OUT_DIR           Output directory for BAMs (default: data/alignment/samples/patients)
#   STAR_TMP_BASE     Temporary directory base for STAR (default: /tmp)
#   THREADS           Number of threads (default: 10)
# ==============================================================================

set -euo pipefail

# Increase open file descriptors limit
ulimit -n 65536

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="${PROJECT_ROOT:-$(cd "${SCRIPT_DIR}/../.." && pwd)}"

if [[ -f "${PROJECT_ROOT}/.env" ]]; then
    while IFS= read -r line || [[ -n "$line" ]]; do
        [[ "$line" =~ ^[[:space:]]*(#|$) ]] && continue
        if [[ "$line" =~ ^([A-Za-z_][A-Za-z0-9_]*)=(.*)$ ]]; then
            key="${BASH_REMATCH[1]}"
            val="${BASH_REMATCH[2]}"
            val="${val%\"}" ; val="${val#\"}"
            val="${val%\'}" ; val="${val#\'}"
            if [[ -z "${!key:-}" ]]; then
                export "$key=$val"
            fi
        fi
    done < "${PROJECT_ROOT}/.env"
fi

STAR_GENOME_DIR="${STAR_GENOME_DIR:-}"
RAW_FASTQ_DIR="${RAW_FASTQ_DIR:-}"
OUT_DIR="${OUT_DIR:-${PROJECT_ROOT}/data/alignment/samples/patients}"
TMP_BASE="${STAR_TMP_BASE:-/tmp}"
THREADS="${THREADS:-10}"

if [[ -z "${STAR_GENOME_DIR}" || ! -d "${STAR_GENOME_DIR}" ]]; then
    echo "Error: STAR_GENOME_DIR is not set or does not exist (${STAR_GENOME_DIR:-empty})." >&2
    exit 1
fi

if [[ -z "${RAW_FASTQ_DIR}" || ! -d "${RAW_FASTQ_DIR}" ]]; then
    echo "Error: RAW_FASTQ_DIR is not set or does not exist (${RAW_FASTQ_DIR:-empty})." >&2
    exit 1
fi

mkdir -p "${OUT_DIR}/aligned_bams"

shopt -s nullglob
for r1 in "${RAW_FASTQ_DIR}"/*_1.fq.gz; do
    filename=$(basename "$r1")
    sample="${filename%_1.fq.gz}"
    r2="${RAW_FASTQ_DIR}/${sample}_2.fq.gz"
    final_bam="${OUT_DIR}/aligned_bams/${sample}_Aligned.sortedByCoord.out.bam"
    final_bai="${final_bam}.bai"

    if [ -f "$final_bam" ] && [ -f "$final_bai" ]; then
        echo "Sample $sample already completed. Skipping..."
        continue
    fi

    echo "Processing sample: $sample"

    tmp_dir="${TMP_BASE}/STAR_tmp_${sample}"
    rm -rf "$tmp_dir" "$final_bam"

    STAR \
      --runThreadN "$THREADS" \
      --genomeDir "$STAR_GENOME_DIR" \
      --readFilesIn "$r1" "$r2" \
      --readFilesCommand zcat \
      --outSAMattrRGline ID:"$sample" SM:"$sample" PL:ILLUMINA LB:lib1 PU:unit1 \
      --twopassMode Basic \
      --outTmpDir "$tmp_dir" \
      --outSAMtype BAM SortedByCoordinate \
      --outFileNamePrefix "${OUT_DIR}/aligned_bams/${sample}_"

    echo "Indexing BAM for $sample..."
    samtools index -@ "$THREADS" "$final_bam"

    rm -rf "$tmp_dir"
done
