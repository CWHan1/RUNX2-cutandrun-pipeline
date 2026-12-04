# Run this script ONCE in RStudio before running the analysis script.
# It installs all required packages for the CUT&RUN integration analysis.

# --- CRAN packages ---
install.packages(
  c("BiocManager", "tidyverse", "ggvenn", "patchwork", "ggrepel", "msigdbr",
    "circlize", "GOplot", "RColorBrewer"),
  repos = "https://cloud.r-project.org"
)

# --- Bioconductor packages ---
BiocManager::install(c(
  "ChIPseeker",
  "TxDb.Hsapiens.UCSC.hg38.knownGene",
  "org.Hs.eg.db",
  "clusterProfiler",
  "ReactomePA",
  "fgsea",
  "ComplexHeatmap",
  "Gviz",          # genome browser tracks
  "rtracklayer"    # read bigWig files
), ask = FALSE)

cat("All packages installed.\n")
