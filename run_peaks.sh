#!/bin/bash
# Step 6 - Peak calling: SEACR + MACS3
# Uses filtered BAMs from Step 5
# Run from WSL: bash /mnt/d/Runx2OE_data/run_peaks.sh

set -euo pipefail

BAM=/mnt/d/Runx2OE_data/cutandrun_output/bam
PEAKS=/mnt/d/Runx2OE_data/cutandrun_output/peaks
BEDGRAPHS=/mnt/d/Runx2OE_data/cutandrun_output/bedgraphs
LOGS=/mnt/d/Runx2OE_data/cutandrun_output/logs
GENOMESIZE=/mnt/d/genomes/hg38/hg38.chrom.sizes
SEACR=/opt/SEACR/SEACR_1.3.sh
MACS3=/opt/biotools/bin/macs3
THREADS=4

mkdir -p "${PEAKS}/seacr" "${PEAKS}/macs3" "${BEDGRAPHS}"

echo "========================================="
echo "  Step 6 - Peak Calling (SEACR + MACS3)"
echo "========================================="
echo ""

# ---------------------------------------------------
# 6a. Generate chromosome sizes from BAM header
# ---------------------------------------------------
echo "[6a] Generating hg38 chromosome sizes..."
samtools view -H "${BAM}/s2RR_S34.filtered.bam" \
    | awk '/^@SQ/ {gsub("SN:",""); gsub("LN:",""); print $2"\t"$3}' \
    > "${GENOMESIZE}"
echo "  Written: ${GENOMESIZE} ($(wc -l < ${GENOMESIZE}) contigs)"
echo ""

# ---------------------------------------------------
# 6b. Pool IgG controls
# ---------------------------------------------------
echo "[6b] Merging IgG controls..."
POOLED="${BAM}/pooled_igG.filtered.bam"
if [[ ! -f "${POOLED}" ]]; then
    samtools merge -f -@ 2 \
        "${POOLED}" \
        "${BAM}/s5RC1_S37.filtered.bam" \
        "${BAM}/s6RC2_S38.filtered.bam"
    samtools index "${POOLED}"
    echo "  Pooled IgG reads: $(samtools view -c ${POOLED})"
else
    echo "  Already exists, skipping merge."
fi
echo ""

# ---------------------------------------------------
# 6c. BAM → BEDPE → bedgraph (for SEACR)
# ---------------------------------------------------
# For SEACR: convert fragment pairs to coverage bedgraph
# samtools sort -n → bedtools bamtobed -bedpe → filter same-chr pairs <1000bp
# → extract fragment coordinates → genomecov -bg

bam_to_bedgraph() {
    local BAM_IN="$1"
    local PREFIX="$2"
    local BG_OUT="${BEDGRAPHS}/${PREFIX}.fragments.bedgraph"

    if [[ -s "${BG_OUT}" ]]; then
        echo "  ${PREFIX}: bedgraph already exists, skipping."
        return
    fi

    echo "  Converting ${PREFIX} to bedgraph (streaming, no name-sort)..."
    # -pc = use pair coordinates (fragment start→end from TLEN), no name-sort needed
    # Coordinate-sorted BAM works directly. Much lower RAM than BEDPE approach.
    bedtools genomecov \
        -ibam "${BAM_IN}" \
        -bg -pc \
    > "${BG_OUT}"

    echo "  → ${BG_OUT} ($(wc -l < ${BG_OUT}) bedgraph intervals)"
}

echo "[6c] Converting BAMs to fragment bedgraphs..."
bam_to_bedgraph "${BAM}/s2RR_S34.filtered.bam"   "s2RR_S34"
bam_to_bedgraph "${BAM}/s3RA_S35.filtered.bam"   "s3RA_S35"
bam_to_bedgraph "${BAM}/s4RM_S36.filtered.bam"   "s4RM_S36"
bam_to_bedgraph "${POOLED}"                       "pooled_igG"
echo ""

# ---------------------------------------------------
# 6d. SEACR peak calling
# ---------------------------------------------------
echo "[6d] Running SEACR..."
IgG_BG="${BEDGRAPHS}/pooled_igG.fragments.bedgraph"

for SAMPLE in s2RR_S34 s3RA_S35 s4RM_S36; do
    TARGET_BG="${BEDGRAPHS}/${SAMPLE}.fragments.bedgraph"
    OUT_PREFIX="${PEAKS}/seacr/${SAMPLE}"

    echo "  SEACR: ${SAMPLE} vs pooled IgG [stringent]..."
    bash "${SEACR}" \
        "${TARGET_BG}" \
        "${IgG_BG}" \
        non \
        stringent \
        "${OUT_PREFIX}.stringent" \
        2>> "${LOGS}/${SAMPLE}_seacr.log"

    echo "  SEACR: ${SAMPLE} vs pooled IgG [relaxed]..."
    bash "${SEACR}" \
        "${TARGET_BG}" \
        "${IgG_BG}" \
        non \
        relaxed \
        "${OUT_PREFIX}.relaxed" \
        2>> "${LOGS}/${SAMPLE}_seacr.log"

    STR_N=$(wc -l < "${OUT_PREFIX}.stringent.bed" 2>/dev/null || echo 0)
    REL_N=$(wc -l < "${OUT_PREFIX}.relaxed.bed" 2>/dev/null || echo 0)
    echo "  → ${SAMPLE}: stringent=${STR_N} peaks, relaxed=${REL_N} peaks"
done
echo ""

# ---------------------------------------------------
# 6e. MACS3 peak calling
# ---------------------------------------------------
echo "[6e] Running MACS3..."

# RUNX2 — transcription factor: narrow peaks
echo "  MACS3: s2RR_S34 RUNX2 (narrow)..."
"${MACS3}" callpeak \
    -t "${BAM}/s2RR_S34.filtered.bam" \
    -c "${POOLED}" \
    -f BAMPE \
    -g hs \
    --keep-dup all \
    -q 0.05 \
    -n s2RR_S34_RUNX2 \
    --outdir "${PEAKS}/macs3" \
    2> "${LOGS}/s2RR_S34_macs3.log"

# H3K27ac — broad histone mark
echo "  MACS3: s3RA_S35 H3K27ac (broad)..."
"${MACS3}" callpeak \
    -t "${BAM}/s3RA_S35.filtered.bam" \
    -c "${POOLED}" \
    -f BAMPE \
    -g hs \
    --keep-dup all \
    --broad --broad-cutoff 0.1 \
    -n s3RA_S35_H3K27ac \
    --outdir "${PEAKS}/macs3" \
    2> "${LOGS}/s3RA_S35_macs3.log"

# H3K27me3 — broad histone mark
echo "  MACS3: s4RM_S36 H3K27me3 (broad)..."
"${MACS3}" callpeak \
    -t "${BAM}/s4RM_S36.filtered.bam" \
    -c "${POOLED}" \
    -f BAMPE \
    -g hs \
    --keep-dup all \
    --broad --broad-cutoff 0.1 \
    -n s4RM_S36_H3K27me3 \
    --outdir "${PEAKS}/macs3" \
    2> "${LOGS}/s4RM_S36_macs3.log"

echo ""
echo "========================================="
echo "  Peak calling complete!"
echo ""
echo "  SEACR peaks:"
ls -lh "${PEAKS}/seacr/"*.bed 2>/dev/null | awk '{print "  "$5" "$9}' || echo "  (none found)"
echo ""
echo "  MACS3 peaks:"
ls -lh "${PEAKS}/macs3/"*.{narrowPeak,broadPeak} 2>/dev/null | awk '{print "  "$5" "$9}' || echo "  (none found)"
echo "========================================="
