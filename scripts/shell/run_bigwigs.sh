#!/bin/bash
# Step 7 - Signal tracks (bigWig) using deepTools bamCompare
# Produces log2(sample/IgG) bigWig files for genome browser visualisation
# Run from WSL: bash /mnt/d/Runx2OE_data/run_bigwigs.sh

set -euo pipefail

BAM=/mnt/d/Runx2OE_data/cutandrun_output/bam
BW=/mnt/d/Runx2OE_data/cutandrun_output/bigwigs
LOGS=/mnt/d/Runx2OE_data/cutandrun_output/logs
BAMCMP=/opt/biotools/bin/bamCompare
BAMCOV=/opt/biotools/bin/bamCoverage
IgG="${BAM}/pooled_igG.filtered.bam"
THREADS=4

# For RUNX2 + pooled IgG (3.4 + 4.9 GB BAMs): 1 thread only to stay under 7.6 GB RAM
THREADS_HEAVY=1

mkdir -p "${BW}"

echo "========================================="
echo "  Step 7 - Signal Tracks (bigWig)"
echo "========================================="
echo ""

# bamCompare: log2(treatment / IgG), RPKM normalised, 10 bp bins, 30 bp smoothing
# --extendReads: use actual fragment size from paired-end data
# --ignoreDuplicates not needed (already removed in Step 5)

run_bamcompare() {
    local SAMPLE="$1"
    local LABEL="$2"
    local NTHREADS="${3:-${THREADS}}"
    local OUT="${BW}/${SAMPLE}.log2ratio.bw"

    if [[ -s "${OUT}" ]]; then
        echo "  ${LABEL}: bigWig already exists, skipping."
        return
    fi

    echo "  [log2 ratio] ${LABEL} (threads: ${NTHREADS})..."
    "${BAMCMP}" \
        -b1 "${BAM}/${SAMPLE}.filtered.bam" \
        -b2 "${IgG}" \
        --operation log2 \
        --normalizeUsing RPKM \
        --scaleFactorsMethod None \
        --binSize 50 \
        --smoothLength 150 \
        --extendReads \
        --ignoreDuplicates \
        --minMappingQuality 20 \
        -p ${NTHREADS} \
        -o "${OUT}" \
        2> "${LOGS}/${SAMPLE}_bamcompare.log"
    echo "  → ${OUT} ($(du -sh ${OUT} | cut -f1))"
}

run_bamcompare "s2RR_S34" "RUNX2"     "${THREADS_HEAVY}"
run_bamcompare "s3RA_S35" "H3K27ac"   "${THREADS}"
run_bamcompare "s4RM_S36" "H3K27me3"  "${THREADS}"

echo ""

# Also generate individual coverage bigWigs (RPKM normalised) — useful for IGV
run_coverage() {
    local SAMPLE="$1"
    local LABEL="$2"
    local NTHREADS="${3:-${THREADS}}"
    local OUT="${BW}/${SAMPLE}.RPKM.bw"

    if [[ -s "${OUT}" ]]; then
        echo "  ${LABEL} coverage: already exists, skipping."
        return
    fi

    echo "  [RPKM coverage] ${LABEL} (threads: ${NTHREADS})..."
    "${BAMCOV}" \
        -b "${BAM}/${SAMPLE}.filtered.bam" \
        --normalizeUsing RPKM \
        --binSize 50 \
        --smoothLength 150 \
        --extendReads \
        --ignoreDuplicates \
        --minMappingQuality 20 \
        -p ${NTHREADS} \
        -o "${OUT}" \
        2> "${LOGS}/${SAMPLE}_bamcoverage.log"
    echo "  → ${OUT} ($(du -sh ${OUT} | cut -f1))"
}

run_coverage "s2RR_S34"   "RUNX2"    "${THREADS_HEAVY}"
run_coverage "s3RA_S35"   "H3K27ac"  "${THREADS}"
run_coverage "s4RM_S36"   "H3K27me3" "${THREADS}"
run_coverage "pooled_igG" "IgG"      "${THREADS_HEAVY}"

echo ""
echo "========================================="
echo "  BigWig files:"
ls -lh "${BW}"/*.bw 2>/dev/null | awk '{print "  "$5"\t"$9}'
echo "========================================="
