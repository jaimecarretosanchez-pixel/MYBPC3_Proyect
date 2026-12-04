#!/bin/bash

set -euo pipefail

# Increase open file descriptors limit
ulimit -n 65536

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="${PROJECT_ROOT:-$(cd "${SCRIPT_DIR}/../.." && pwd)}"

STAR_GENOME_DIR="${STAR_GENOME_DIR:-}"
RAW_FASTQ_DIR="${RAW_FASTQ_DIR:-}"
OUT_DIR="${OUT_DIR:-${PROJECT_ROOT}/data/alignment/samples/Enfermos}"
TMP_BASE="${STAR_TMP_BASE:-/tmp}"
THREADS="${THREADS:-10}"

if [[ -z "${STAR_GENOME_DIR}" || ! -d "${STAR_GENOME_DIR}" ]]; then
    echo "Error: STAR_GENOME_DIR no definido o no existe (${STAR_GENOME_DIR:-vacío})." >&2
    exit 1
fi

if [[ -z "${RAW_FASTQ_DIR}" || ! -d "${RAW_FASTQ_DIR}" ]]; then
    echo "Error: RAW_FASTQ_DIR no definido o no existe (${RAW_FASTQ_DIR:-vacío})." >&2
    exit 1
fi

mkdir -p "${OUT_DIR}/BAM_Alineados"

shopt -s nullglob
for r1 in "${RAW_FASTQ_DIR}"/*_1.fq.gz; do
    filename=$(basename "$r1")
    sample="${filename%_1.fq.gz}"
    r2="${RAW_FASTQ_DIR}/${sample}_2.fq.gz"
    final_bam="${OUT_DIR}/BAM_Alineados/${sample}_Aligned.sortedByCoord.out.bam"
    final_bai="${final_bam}.bai"

    if [ -f "$final_bam" ] && [ -f "$final_bai" ]; then
        echo "Muestra $sample ya completada. Saltando..."
        continue
    fi

    echo "Procesando muestra: $sample"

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
      --outFileNamePrefix "${OUT_DIR}/BAM_Alineados/${sample}_"

    echo "Indexando BAM para $sample..."
    samtools index -@ "$THREADS" "$final_bam"

    rm -rf "$tmp_dir"
done
