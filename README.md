# RUNX2 CUT&RUN Pipeline

CUT&RUN processing pipeline, from raw paired-end FASTQ through SEACR peak calling, RPKM signal track generation, ChIPseeker genomic annotation, and promoter-proximal (±2 kb TSS) integration with RNA-seq differential expression results.

This is the **core pipeline only**. Downstream analyses (enhancer/distal-peak analysis, motif scanning, publication figure generation, genome browser visualisation scripts) are not included here.

## Pipeline Overview

```
FASTQ (paired-end)
  │  fastp (adapter trim, QC)
  ▼
Trimmed FASTQ
  │  Bowtie2 (--end-to-end --very-sensitive --no-mixed --no-discordant -X 1000) + samtools sort
  ▼
Sorted BAM
  │  samtools fixmate → markdup (dedup) → flag filter (-F 1804 -f 2) → bedtools (ENCODE hg38 blacklist v2 removal)
  ▼
Filtered BAM
  │  bedtools genomecov -bg -pc
  ▼
Fragment bedgraph
  │  SEACR v1.3 (pooled IgG bedgraph as empirical background, stringent + relaxed)
  ▼
Peak BED (SEACR)                    deepTools bamCoverage/bamCompare
  │                                        │
  │                                        ▼
  │                                 RPKM / log2(sample÷IgG) bigWig
  ▼
ChIPseeker annotatePeak()
(TxDb.Hsapiens.UCSC.hg38.knownGene)
  │
  ▼
Genomic feature annotation + promoter-proximal (±2 kb TSS) gene tables
  │
  ▼
Integration with RNA-seq DEGs (activated / repressed targets)
```

## Scripts

| Order | Script | Description |
|-------|--------|-------------|
| 1 | [scripts/shell/run_fastp.sh](./scripts/shell/run_fastp.sh) | Adapter trimming and quality filtering |
| 2 | [scripts/shell/run_bowtie2.sh](./scripts/shell/run_bowtie2.sh) | Alignment to hg38 |
| 3 | [scripts/shell/run_filter.sh](./scripts/shell/run_filter.sh) | Deduplication, flag filtering, blacklist removal |
| 4 | [scripts/shell/run_peaks.sh](./scripts/shell/run_peaks.sh) | Bedgraph conversion + SEACR (and optional MACS3) peak calling |
| 5 | [scripts/shell/run_bigwigs.sh](./scripts/shell/run_bigwigs.sh) | RPKM and log2-ratio bigWig signal tracks (deepTools) |
| 6 | [scripts/r/analyse_cutandrun.R](./scripts/r/analyse_cutandrun.R) | ChIPseeker annotation, promoter-proximal gene definition, RNA-seq DEG integration |
| — | [scripts/r/install_r_pkgs.R](./scripts/r/install_r_pkgs.R) | One-time R package installation for step 6 |

All shell scripts are intended to be run from WSL2/Linux in the order listed. Each script hardcodes paths under `/mnt/d/Runx2OE_data/` — update `BASE`/path variables for your own environment.

## Requirements

**Command-line tools (WSL2/Linux):**
- fastp
- Bowtie2 + a prebuilt hg38 index (e.g. GRCh38 no-alt analysis set)
- samtools
- bedtools
- SEACR v1.3
- deepTools (`bamCoverage`, `bamCompare`)
- (optional) MACS3

**Reference files:**
- hg38 genome / Bowtie2 index
- ENCODE hg38 blacklist v2 (Amemiya et al. 2019, *Scientific Reports*)

**R packages** (see [install_r_pkgs.R](./scripts/r/install_r_pkgs.R)):
- ChIPseeker, TxDb.Hsapiens.UCSC.hg38.knownGene, org.Hs.eg.db, clusterProfiler, ReactomePA, msigdbr, tidyverse, ggvenn, patchwork, ggrepel

## Key Methodological Notes

- **SEACR peak calling** requires bedgraph input (not BAM/bigWig). Peaks are called using a pooled IgG replicate bedgraph as the empirical background — no arbitrary p-value threshold is applied.
- **`tssRegion` in `annotatePeak()` is a label only.** ChIPseeker assigns every peak to its nearest gene regardless of distance; promoter-proximal filtering (±2 kb of TSS) is applied manually on `distanceToTSS` after annotation.
- **bigWig normalisation**: only `deepTools bamCoverage --normalizeUsing RPKM` (as in `run_bigwigs.sh`) produces true RPKM-normalised signal. A separate bedgraph→bigWig shortcut using `bedtools genomecov` + UCSC `bedGraphToBigWig` (not included here) produces *raw, unnormalised* fragment coverage — verify provenance before describing any bigWig as RPKM-normalised in a methods section.

## Data

No sequencing data, BAM, bigWig, or intermediate files are included in this repository — scripts only. Input FASTQ/sample naming conventions are documented in the sample lists within each shell script.
