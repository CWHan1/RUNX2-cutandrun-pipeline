#!/bin/bash
# Step 3 - fastp QC & trimming for all CUT&RUN samples
# Run from WSL: bash /mnt/d/Runx2OE_data/run_fastp.sh

set -euo pipefail

DATA=/mnt/d/Runx2OE_data/data
OUT=/mnt/d/Runx2OE_data/cutandrun_output
THREADS=4

# Sample list: "SampleID  Target"
SAMPLES=(
    "s2RR_S34   RUNX2"
    "s3RA_S35   H3K27ac"
    "s4RM_S36   H3K27me3"
    "s5RC1_S37  IgG"
    "s6RC2_S38  IgG"
)

echo "========================================="
echo "  CUT&RUN fastp trimming - all samples"
echo "========================================="
echo ""

for entry in "${SAMPLES[@]}"; do
    SAMPLE=$(echo "$entry" | awk '{print $1}')
    TARGET=$(echo "$entry" | awk '{print $2}')

    R1="${DATA}/${SAMPLE}_R1_001.fastq.gz"
    R2="${DATA}/${SAMPLE}_R2_001.fastq.gz"

    echo "-----------------------------------------"
    echo "Sample: ${SAMPLE}  |  Target: ${TARGET}"
    echo "  R1: ${R1}"
    echo "  R2: ${R2}"
    echo "-----------------------------------------"

    fastp \
        -i "${R1}" \
        -I "${R2}" \
        -o "${OUT}/trimmed/${SAMPLE}_R1.trimmed.fastq.gz" \
        -O "${OUT}/trimmed/${SAMPLE}_R2.trimmed.fastq.gz" \
        --html "${OUT}/qc/${SAMPLE}_fastp.html" \
        --json "${OUT}/qc/${SAMPLE}_fastp.json" \
        --thread ${THREADS} \
        --detect_adapter_for_pe \
        --length_required 20 \
        --qualified_quality_phred 20 \
        --unqualified_percent_limit 40 \
        --trim_poly_g \
        2> "${OUT}/logs/${SAMPLE}_fastp.log"

    echo "  ✓ Done: ${SAMPLE}"
    echo ""
done

echo "========================================="
echo "  All samples trimmed. QC reports in:"
echo "  ${OUT}/qc/"
echo "========================================="
