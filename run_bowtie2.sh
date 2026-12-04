#!/bin/bash
# Step 4 - Bowtie2 alignment for all CUT&RUN samples
# Run from WSL: bash /mnt/d/Runx2OE_data/run_bowtie2.sh

set -euo pipefail

INDEX=/mnt/d/genomes/hg38/GRCh38_noalt_as/GRCh38_noalt_as
TRIM=/mnt/d/Runx2OE_data/cutandrun_output/trimmed
BAM=/mnt/d/Runx2OE_data/cutandrun_output/bam
LOGS=/mnt/d/Runx2OE_data/cutandrun_output/logs
THREADS=4          # 4 threads: bowtie2 index (~3.5G) + threads fits in 7.6G RAM
SORT_MEM=512M      # per-thread sort buffer; samtools uses SORT_MEM x (SORT_THREADS+1)
SORT_THREADS=1

SAMPLES=(
    "s2RR_S34   RUNX2"
    "s3RA_S35   H3K27ac"
    "s4RM_S36   H3K27me3"
    "s5RC1_S37  IgG"
    "s6RC2_S38  IgG"
)

echo "========================================="
echo "  CUT&RUN Bowtie2 alignment - all samples"
echo "========================================="
echo ""

for entry in "${SAMPLES[@]}"; do
    SAMPLE=$(echo "$entry" | awk '{print $1}')
    TARGET=$(echo "$entry" | awk '{print $2}')

    R1="${TRIM}/${SAMPLE}_R1.trimmed.fastq.gz"
    R2="${TRIM}/${SAMPLE}_R2.trimmed.fastq.gz"
    OUT_BAM="${BAM}/${SAMPLE}.sorted.bam"

    echo "-----------------------------------------"
    echo "Sample: ${SAMPLE}  |  Target: ${TARGET}"
    echo "  Aligning to: ${INDEX}"
    echo "-----------------------------------------"

    START=$(date +%s)

    bowtie2 \
        -x "${INDEX}" \
        -1 "${R1}" \
        -2 "${R2}" \
        --end-to-end \
        --very-sensitive \
        --no-mixed \
        --no-discordant \
        -X 1000 \
        --threads ${THREADS} \
        2> "${LOGS}/${SAMPLE}_bowtie2.log" \
    | samtools sort \
        -@ ${SORT_THREADS} \
        -m ${SORT_MEM} \
        -O bam \
        -o "${OUT_BAM}"

    samtools index "${OUT_BAM}"

    END=$(date +%s)
    ELAPSED=$(( END - START ))

    # Pull alignment stats from bowtie2 log
    OVERALL=$(grep "overall alignment rate" "${LOGS}/${SAMPLE}_bowtie2.log" || echo "  (log not yet written)")

    echo "  ✓ Done: ${SAMPLE}  |  Time: ${ELAPSED}s"
    echo "  ${OVERALL}"
    echo ""
done

echo "========================================="
echo "  All samples aligned. BAMs in:"
echo "  ${BAM}/"
echo "========================================="
echo ""
echo "BAM file sizes:"
ls -lh "${BAM}/"
