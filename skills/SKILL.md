---
name: cutandrun-peak-pipeline
description: 'CUT&RUN analysis pipeline from raw paired-end FASTQ to SEACR peak calling, RPKM bigwig generation, ChIPseeker genomic annotation, and promoter-proximal (+-2kb TSS) RNA-seq integration. USE FOR: fastp trimming, Bowtie2 alignment, samtools/bedtools BAM filtering and deduplication, ENCODE blacklist removal, bedgraph conversion, SEACR peak calling with IgG empirical background, deepTools bamCoverage/bamCompare bigwig generation, ChIPseeker annotatePeak genomic feature annotation, and defining promoter-proximal gene targets for RUNX2/ChIP/CUT&RUN-style experiments.'
---

# CUT&RUN Peak Calling and Annotation Pipeline

## Overview
End-to-end CUT&RUN processing: raw paired-end FASTQ → trimmed reads → aligned, filtered BAMs → fragment bedgraphs → SEACR peaks (IgG background) → RPKM bigwigs for visualisation → ChIPseeker genomic annotation → promoter-proximal (±2 kb TSS) gene-level integration with RNA-seq DEGs.

## When to Use
- Processing a new CUT&RUN/ChIP-seq-style dataset with a paired IgG (or other) negative control
- Calling enrichment peaks with SEACR using empirical background (no arbitrary p-value cutoff)
- Annotating peaks to genomic features (promoter, UTR, exon, intron, distal intergenic, downstream) with ChIPseeker
- Defining "promoter-proximal" binding (commonly ±2 kb of TSS) and intersecting with RNA-seq differential expression

## Pipeline Steps

| Step | Script | Tool(s) | Output |
|------|--------|---------|--------|
| 1. Adapter trimming & QC | [run_fastp.sh](./scripts/shell/run_fastp.sh) | fastp | trimmed FASTQ + QC reports |
| 2. Alignment | [run_bowtie2.sh](./scripts/shell/run_bowtie2.sh) | Bowtie2, samtools | coordinate-sorted BAM |
| 3. Dedup & filtering | [run_filter.sh](./scripts/shell/run_filter.sh) | samtools, bedtools | filtered BAM (deduplicated, blacklist-removed) |
| 4. Peak calling | [run_peaks.sh](./scripts/shell/run_peaks.sh) | bedtools, SEACR v1.3, MACS3 (optional) | SEACR stringent/relaxed BED peaks |
| 5. Signal tracks | [run_bigwigs.sh](./scripts/shell/run_bigwigs.sh) | deepTools bamCoverage / bamCompare | RPKM bigwig + log2(sample/IgG) bigwig |
| 6. Annotation + integration | [analyse_cutandrun.R](./scripts/r/analyse_cutandrun.R) | ChIPseeker, TxDb.Hsapiens.UCSC.hg38.knownGene | annotation pie charts, promoter-proximal gene tables, DEG overlap |

## Key Parameters / Decisions
- **Trimming**: fastp, `--length_required 20 --qualified_quality_phred 20 --trim_poly_g --detect_adapter_for_pe`
- **Alignment**: Bowtie2 end-to-end, `--very-sensitive --no-mixed --no-discordant -X 1000`
- **Filtering**: `samtools fixmate` → `samtools markdup -r` (remove duplicates) → flag filter `-F 1804 -f 2` (properly paired, primary, mapped) → ENCODE hg38 blacklist v2 removal via `bedtools intersect -v`
- **Peak calling**: filtered BAM → fragment bedgraph via `bedtools genomecov -bg -pc` (paired fragment coverage); SEACR v1.3 run with pooled IgG bedgraph as background (`norm=non`), both stringent and relaxed thresholds generated
- **Signal tracks**: deepTools `bamCoverage --normalizeUsing RPKM --binSize 50 --smoothLength 150 --extendReads --ignoreDuplicates --minMappingQuality 20` for true RPKM bigwigs; `bamCompare --operation log2` for sample/IgG log-ratio tracks
- **Annotation**: ChIPseeker `annotatePeak()` with `TxDb.Hsapiens.UCSC.hg38.knownGene`, `tssRegion = c(-2000, 2000)`; promoter-proximal genes defined by filtering `abs(distanceToTSS) <= 2000` on the annotated output (not by `tssRegion` alone)

## Common Pitfalls
- **bigwig normalisation mislabeling**: a bedgraph→bigWig shortcut (`bedtools genomecov` → UCSC `bedGraphToBigWig`) produces *raw* fragment coverage with no RPKM scaling, even when the output file is named `*.RPKM.bw`. Always verify which script actually generated a given bigwig — only `deepTools bamCoverage --normalizeUsing RPKM` produces true RPKM-normalised signal.
- **`tssRegion` is a label only**: `tssRegion` in `annotatePeak()` does not filter peaks; `annotatePeak()` assigns every peak to its nearest gene regardless of distance, and `tssRegion` only controls the annotation text (e.g. "Promoter <=1kb"). Promoter-proximal filtering must be applied manually using `distanceToTSS` after annotation.
- **SEACR requires bedgraph input, not bigwig or BAM**: fragment bedgraphs must be generated first via `bedtools genomecov -bg -pc`.
- **IgG pooling**: replicate IgG BAMs should be merged (`samtools merge`) into a single pooled control bedgraph before SEACR, rather than used separately per replicate.
- **samtools is not an aligner**: in methods text, attribute alignment to Bowtie2 and describe samtools only for sorting/filtering steps.

## Required Tools
- fastp, Bowtie2, samtools, bedtools (WSL2/Linux)
- SEACR v1.3 (bash script)
- deepTools (`bamCoverage`, `bamCompare`)
- R: ChIPseeker, TxDb.Hsapiens.UCSC.hg38.knownGene, org.Hs.eg.db, tidyverse — see [install_r_pkgs.R](./scripts/r/install_r_pkgs.R)

## Reference Genome
- hg38 (Bowtie2 index built from GRCh38 no-alt analysis set)
- ENCODE hg38 blacklist v2 (Amemiya et al. 2019, *Scientific Reports*)
