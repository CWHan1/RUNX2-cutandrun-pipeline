#!/bin/bash
# Step 5 - Duplicate marking, filtering, and blacklist removal
# Run from WSL: bash /mnt/d/Runx2OE_data/run_filter.sh

set -euo pipefail

BAM=/mnt/d/Runx2OE_data/cutandrun_output/bam
LOGS=/mnt/d/Runx2OE_data/cutandrun_output/logs
BLACKLIST=/mnt/d/genomes/hg38/hg38-blacklist.v2.bed.gz
THREADS=4

SAMPLES=(
    "s2RR_S34   RUNX2"
    "s3RA_S35   H3K27ac"
    "s4RM_S36   H3K27me3"
    "s5RC1_S37  IgG"
    "s6RC2_S38  IgG"
)

echo "========================================="
echo "  Step 5 - Duplicate marking + filtering"
echo "========================================="
echo ""

for entry in "${SAMPLES[@]}"; do
    SAMPLE=$(echo "$entry" | awk '{print $1}')
    TARGET=$(echo "$entry" | awk '{print $2}')

    IN="${BAM}/${SAMPLE}.sorted.bam"
    NAMESORT="${BAM}/${SAMPLE}.namesort.bam"
    FIXMATE="${BAM}/${SAMPLE}.fixmate.bam"
    FILTERED="${BAM}/${SAMPLE}.filtered.bam"

    echo "-----------------------------------------"
    echo "Sample: ${SAMPLE}  |  Target: ${TARGET}"
    echo "-----------------------------------------"

    # Step 5a: Name-sort (required for fixmate)
    echo "  [1/4] Name-sorting..."
    samtools sort -n -@ ${THREADS} -m 512M -o "${NAMESORT}" "${IN}"

    # Step 5b: fixmate - adds MC (mate CIGAR) tag required by markdup; -r removes unmapped/secondary
    echo "  [2/4] Running fixmate..."
    samtools fixmate -m -r -@ ${THREADS} "${NAMESORT}" "${FIXMATE}"
    rm "${NAMESORT}"

    # Step 5c: Coordinate-sort fixmate output, then markdup (removes dups with -r),
    #           filter bad flags (-F 1804: dup|unmapped|not-primary|mate-unmapped|fail-QC,
    #           -f 2: keep only properly paired), then remove blacklist regions
    echo "  [3/4] Coord-sort → markdup → flag-filter → blacklist remove..."
    samtools sort -@ ${THREADS} -m 512M "${FIXMATE}" \
    | samtools markdup -r -s -f "${LOGS}/${SAMPLE}_markdup.log" -@ ${THREADS} - - \
    | samtools view -b -F 1804 -f 2 -@ ${THREADS} \
    | bedtools intersect -v -a stdin -b "${BLACKLIST}" \
    > "${FILTERED}"
    rm "${FIXMATE}"

    # Step 5d: Coordinate-sort and index the filtered BAM
    echo "  [4/4] Sorting and indexing filtered BAM..."
    samtools sort -@ ${THREADS} -m 512M -O bam -o "${FILTERED}.tmp.bam" "${FILTERED}"
    mv "${FILTERED}.tmp.bam" "${FILTERED}"
    samtools index "${FILTERED}"

    # Stats
    TOTAL_IN=$(samtools view -c "${IN}" 2>/dev/null)
    TOTAL_OUT=$(samtools view -c "${FILTERED}" 2>/dev/null)
    DUP_STATS=$(cat "${LOGS}/${SAMPLE}_markdup.log" 2>/dev/null || echo "  (log not found)")

    echo "  ✓ Done: ${SAMPLE}"
    echo "  Reads in (aligned):   ${TOTAL_IN}"
    echo "  Reads out (filtered): ${TOTAL_OUT}"
    echo "  Markdup stats:"
    echo "${DUP_STATS}" | sed 's/^/    /'
    echo ""
done

echo "========================================="
echo "  Filtering complete. Filtered BAMs in:"
echo "  ${BAM}/"
echo "========================================="
ls -lh "${BAM}/"*.filtered.bam 2>/dev/null
