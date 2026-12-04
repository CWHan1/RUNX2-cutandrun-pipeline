###############################################################################
# analyse_cutandrun.R  -  CUT&RUN x RNA-seq Integration
#
# PROMOTER-PROXIMAL ANALYSIS (+-2kb TSS)
# All gene set definitions use peaks within +-2kb of any annotated TSS.
# tssRegion in annotatePeak() only controls annotation LABELS - it does NOT
# filter peaks. We apply the +-2kb distance filter ourselves after annotation.
#
# NOTE: RUNX2 binds mainly distal enhancers (~7% of peaks are proximal),
# so numbers will be small. That is the expected biological result.
# Enhancer-based analysis is in analyse_enhancers.R (run separately).
#
# Steps:
#   1. RUNX2-bound genes     -- peaks within +-2kb TSS, full per-peak & per-gene tables
#   2. H3K27ac-only genes    -- H3K27ac +-2kb, NOT H3K27me3 +-2kb
#   3. H3K27me3-only genes   -- H3K27me3 +-2kb, NOT H3K27ac +-2kb
#   4. Pathway enrichment    -- Reactome + Hallmark on steps 2 & 3
#   5. Activated DEG overlap -- RNA-seq UP x RUNX2 / H3K27ac / H3K27me3 (all +-2kb)
#   6. Repressed DEG overlap -- RNA-seq DOWN x same
#
# PREREQUISITE: run install_r_pkgs.R once first (includes msigdbr).
###############################################################################

suppressPackageStartupMessages({
  library(ChIPseeker)
  library(TxDb.Hsapiens.UCSC.hg38.knownGene)
  library(org.Hs.eg.db)
  library(tidyverse)
  library(ggvenn)
  library(patchwork)
  library(ggrepel)
  library(clusterProfiler)
  library(ReactomePA)
  library(msigdbr)
})

# -- Paths --------------------------------------------------------------------
BASE  <- "D:/Runx2OE_data"
SEACR <- file.path(BASE, "cutandrun_output/peaks/seacr")
OUT   <- file.path(BASE, "results/promoter_proximal")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene

# Okabe-Ito colorblind palette
CB <- c(
  RUNX2     = "#E69F00",
  H3K27ac   = "#56B4E9",
  H3K27me3  = "#009E73",
  activated = "#D55E00",
  repressed = "#0072B2",
  bivalent  = "#CC79A7",
  IgG       = "#999999"
)

###############################################################################
# SECTION 0 -- Load SEACR peaks & annotate with ChIPseeker
###############################################################################

cat("=================================================================\n")
cat("  CUT&RUN PROMOTER-PROXIMAL ANALYSIS (+-2kb TSS)\n")
cat("=================================================================\n\n")
cat("Section 0: Loading and annotating peaks...\n")

read_seacr <- function(path) {
  df <- read.table(path, header = FALSE, sep = "\t",
                   col.names = c("chr","start","end","max_signal","total_signal","summit"))
  GRanges(seqnames = df$chr,
          ranges   = IRanges(df$start + 1, df$end),
          score    = df$max_signal,
          total    = df$total_signal)
}

runx2_peaks    <- read_seacr(file.path(SEACR, "s2RR_S34.stringent.bed"))
h3k27ac_peaks  <- read_seacr(file.path(SEACR, "s3RA_S35.stringent.bed"))
h3k27me3_peaks <- read_seacr(file.path(SEACR, "s4RM_S36.stringent.bed"))

cat(sprintf("  RUNX2:    %d peaks\n",   length(runx2_peaks)))
cat(sprintf("  H3K27ac:  %d peaks\n",  length(h3k27ac_peaks)))
cat(sprintf("  H3K27me3: %d peaks\n",  length(h3k27me3_peaks)))

# annotatePeak assigns every peak to its NEAREST gene regardless of distance.
# tssRegion only affects the annotation label (e.g. "Promoter <=1kb").
anno_runx2    <- annotatePeak(runx2_peaks,    tssRegion = c(-2000, 2000),
                               TxDb = txdb, annoDb = "org.Hs.eg.db", verbose = FALSE)
anno_h3k27ac  <- annotatePeak(h3k27ac_peaks,  tssRegion = c(-2000, 2000),
                               TxDb = txdb, annoDb = "org.Hs.eg.db", verbose = FALSE)
anno_h3k27me3 <- annotatePeak(h3k27me3_peaks, tssRegion = c(-2000, 2000),
                               TxDb = txdb, annoDb = "org.Hs.eg.db", verbose = FALSE)

df_runx2    <- as.data.frame(anno_runx2)
df_h3k27ac  <- as.data.frame(anno_h3k27ac)
df_h3k27me3 <- as.data.frame(anno_h3k27me3)

# RNA-seq DEG lists
activated <- read.csv(file.path(BASE, "activated_Runx2targets.csv"))
repressed  <- read.csv(file.path(BASE, "repressed_Runx2targets.csv"))

# Full RNA-seq results (all measured genes) – used to join logFC/FDR into outputs
oe_de_full <- read.csv(file.path(BASE, "OE_DE_results.csv")) %>%
  dplyr::select(gene, OE_logFC = logFC, OE_FDR = FDR)

# Auto-detect gene column name
get_gene_col <- function(df) {
  m <- match(c("gene","symbol","gene_symbol","genename"), tolower(names(df)))
  m <- m[!is.na(m)][1]
  if (is.na(m)) stop("Cannot detect gene column. Columns: ", paste(names(df), collapse=", "))
  names(df)[m]
}
activated <- activated %>% rename(gene = all_of(get_gene_col(activated)))
repressed  <- repressed  %>% rename(gene = all_of(get_gene_col(repressed)))

cat(sprintf("  RNA-seq DEGs: %d activated, %d repressed\n\n", nrow(activated), nrow(repressed)))

###############################################################################
# SECTION 0b -- ChIPseeker annotation overview plots (all peaks, nearest-gene)
###############################################################################

cat("Section 0b: ChIPseeker annotation overview plots...\n")

anno_list <- list(RUNX2 = anno_runx2, H3K27ac = anno_h3k27ac, H3K27me3 = anno_h3k27me3)

pdf(file.path(OUT, "s0_peak_annotation_plots.pdf"), width = 13, height = 6)
plotAnnoBar(anno_list, title = "Genomic feature distribution (all peaks, nearest-gene)")
plotDistToTSS(anno_list,
  title = "Distance of peaks to nearest TSS\n(the +-2kb window captures only a fraction of all peaks)")
dev.off()

pdf(file.path(OUT, "s0_peak_annotation_pies.pdf"), width = 15, height = 5)
par(mfrow = c(1, 3))
plotAnnoPie(anno_runx2,    main = sprintf("RUNX2\n n=%d peaks",    length(runx2_peaks)))
plotAnnoPie(anno_h3k27ac,  main = sprintf("H3K27ac\n n=%d peaks",  length(h3k27ac_peaks)))
plotAnnoPie(anno_h3k27me3, main = sprintf("H3K27me3\n n=%d peaks", length(h3k27me3_peaks)))
par(mfrow = c(1, 1))
dev.off()

cat("  -> s0_peak_annotation_plots.pdf\n")
cat("  -> s0_peak_annotation_pies.pdf\n\n")

###############################################################################
# Helper: build per-gene summary from annotated df, filtered to +-2kb TSS
###############################################################################

proximal_genes_from <- function(df_anno, tss_cutoff = 2000) {
  # group_by columns: SYMBOL always present; GENENAME/ENTREZID may be absent
  # if org.Hs.eg.db mapping produced no hits
  grp_cols <- intersect(c("SYMBOL", "GENENAME", "ENTREZID"), names(df_anno))
  df_anno %>%
    filter(!is.na(SYMBOL), abs(distanceToTSS) <= tss_cutoff) %>%
    group_by(across(all_of(grp_cols))) %>%
    summarise(
      n_peaks         = n(),
      max_signal      = max(score),
      sum_signal      = sum(score),
      closest_dist_bp = min(abs(distanceToTSS)),
      annotations     = paste(sort(unique(annotation)), collapse = "; "),
      .groups = "drop"
    ) %>%
    arrange(closest_dist_bp)
}

###############################################################################
# STEP 1 -- RUNX2-bound genes (promoter-proximal, +-2kb TSS)
###############################################################################

cat("====== STEP 1: RUNX2-bound genes (+-2kb TSS) ======\n")

runx2_prox_peaks <- df_runx2 %>%
  filter(!is.na(SYMBOL), abs(distanceToTSS) <= 2000) %>%
  select(any_of(c("seqnames", "start", "end", "width", "score", "total",
                  "annotation", "distanceToTSS", "SYMBOL", "GENENAME", "ENTREZID"))) %>%
  arrange(SYMBOL, abs(distanceToTSS))

runx2_prox_genes <- proximal_genes_from(df_runx2)

cat(sprintf("  RUNX2 peaks total:               %d\n",   length(runx2_peaks)))
cat(sprintf("  Peaks within +-2kb TSS:          %d  (%.1f%%)\n",
            nrow(runx2_prox_peaks), 100 * nrow(runx2_prox_peaks) / length(runx2_peaks)))
cat(sprintf("  Unique RUNX2-bound genes (+-2kb): %d\n\n", nrow(runx2_prox_genes)))

write.csv(runx2_prox_peaks, file.path(OUT, "step1_runx2_proximal_peaks.csv"), row.names = FALSE)
write.csv(runx2_prox_genes, file.path(OUT, "step1_runx2_proximal_genes.csv"), row.names = FALSE)
cat("  -> step1_runx2_proximal_peaks.csv   (one row per peak within +-2kb)\n")
cat("  -> step1_runx2_proximal_genes.csv   (one row per gene, collapsed)\n\n")

###############################################################################
# STEP 2 -- H3K27ac-only genes (H3K27ac +-2kb, NOT H3K27me3 +-2kb)
###############################################################################

cat("====== STEP 2: H3K27ac-only genes (+-2kb TSS) ======\n")

h3k27ac_prox_genes  <- proximal_genes_from(df_h3k27ac)
h3k27me3_prox_genes <- proximal_genes_from(df_h3k27me3)

h3k27ac_only_genes <- h3k27ac_prox_genes %>%
  filter(!SYMBOL %in% h3k27me3_prox_genes$SYMBOL)

cat(sprintf("  H3K27ac  peaks +-2kb: %d peaks -> %d genes\n",
            nrow(filter(df_h3k27ac,  abs(distanceToTSS) <= 2000)), nrow(h3k27ac_prox_genes)))
cat(sprintf("  H3K27me3 peaks +-2kb: %d peaks -> %d genes\n",
            nrow(filter(df_h3k27me3, abs(distanceToTSS) <= 2000)), nrow(h3k27me3_prox_genes)))
cat(sprintf("  H3K27ac-only (no H3K27me3 +-2kb): %d genes\n\n", nrow(h3k27ac_only_genes)))

write.csv(h3k27ac_prox_genes,  file.path(OUT, "step2_h3k27ac_proximal_genes.csv"), row.names = FALSE)
write.csv(h3k27ac_only_genes,  file.path(OUT, "step2_h3k27ac_only_genes.csv"),     row.names = FALSE)
cat("  -> step2_h3k27ac_proximal_genes.csv   (all H3K27ac +-2kb genes)\n")
cat("  -> step2_h3k27ac_only_genes.csv        (H3K27ac only, no H3K27me3)\n\n")

###############################################################################
# STEP 3 -- H3K27me3-only genes (H3K27me3 +-2kb, NOT H3K27ac +-2kb)
###############################################################################

cat("====== STEP 3: H3K27me3-only genes (+-2kb TSS) ======\n")

h3k27me3_only_genes <- h3k27me3_prox_genes %>%
  filter(!SYMBOL %in% h3k27ac_prox_genes$SYMBOL)

bivalent_genes <- intersect(h3k27ac_prox_genes$SYMBOL, h3k27me3_prox_genes$SYMBOL)

cat(sprintf("  H3K27me3-only (no H3K27ac +-2kb): %d genes\n",   nrow(h3k27me3_only_genes)))
cat(sprintf("  Bivalent (both marks at +-2kb):   %d genes\n\n", length(bivalent_genes)))

write.csv(h3k27me3_prox_genes,  file.path(OUT, "step3_h3k27me3_proximal_genes.csv"), row.names = FALSE)
write.csv(h3k27me3_only_genes,  file.path(OUT, "step3_h3k27me3_only_genes.csv"),     row.names = FALSE)
cat("  -> step3_h3k27me3_proximal_genes.csv   (all H3K27me3 +-2kb genes)\n")
cat("  -> step3_h3k27me3_only_genes.csv        (H3K27me3 only, no H3K27ac)\n\n")

###############################################################################
# STEP 3b -- Combined chromatin-mark membership table
#
# One row per gene that appears in ANY of the three CUT&RUN mark sets.
# Columns: RUNX2_proximal, H3K27ac_proximal, H3K27me3_proximal (TRUE/FALSE)
# Derived flags:
#   bivalent          = H3K27ac AND H3K27me3 (both marks at +-2kb)
#   RUNX2_and_H3K27ac = RUNX2 bound AND H3K27ac at +-2kb
#   RUNX2_and_H3K27me3= RUNX2 bound AND H3K27me3 at +-2kb
#   RUNX2_only_mark   = RUNX2 bound, no H3K27ac, no H3K27me3
#   H3K27ac_only_mark = H3K27ac, no RUNX2, no H3K27me3
#   H3K27me3_only_mark= H3K27me3, no RUNX2, no H3K27ac
#
# NOTE: H3K27ac and H3K27me3 are NOT mutually exclusive by design.
#       A gene can carry both marks (bivalent chromatin). The _only CSVs above
#       are the exclusive subsets. Use `bivalent == TRUE` to find shared genes.
###############################################################################

cat("====== STEP 3b: Combined chromatin-mark membership table ======\n")

all_mark_genes <- unique(c(runx2_prox_genes$SYMBOL,
                            h3k27ac_prox_genes$SYMBOL,
                            h3k27me3_prox_genes$SYMBOL))

mark_membership <- data.frame(
  SYMBOL             = all_mark_genes,
  RUNX2_proximal     = all_mark_genes %in% runx2_prox_genes$SYMBOL,
  H3K27ac_proximal   = all_mark_genes %in% h3k27ac_prox_genes$SYMBOL,
  H3K27me3_proximal  = all_mark_genes %in% h3k27me3_prox_genes$SYMBOL
) %>%
  mutate(
    bivalent           = H3K27ac_proximal  & H3K27me3_proximal,
    RUNX2_and_H3K27ac  = RUNX2_proximal    & H3K27ac_proximal,
    RUNX2_and_H3K27me3 = RUNX2_proximal    & H3K27me3_proximal,
    RUNX2_only_mark    = RUNX2_proximal    & !H3K27ac_proximal & !H3K27me3_proximal,
    H3K27ac_only_mark  = H3K27ac_proximal  & !RUNX2_proximal   & !H3K27me3_proximal,
    H3K27me3_only_mark = H3K27me3_proximal & !RUNX2_proximal   & !H3K27ac_proximal
  ) %>%
  arrange(SYMBOL) %>%
  left_join(oe_de_full, by = c("SYMBOL" = "gene")) %>%
  mutate(
    OE_upregulated   = !is.na(OE_logFC) & OE_logFC >=  0.5 & OE_FDR <= 0.05,
    OE_downregulated = !is.na(OE_logFC) & OE_logFC <= -0.5 & OE_FDR <= 0.05
  )

write.csv(mark_membership, file.path(OUT, "step3b_chromatin_mark_membership.csv"),
          row.names = FALSE)

cat(sprintf("  Total unique genes across all three marks: %d\n", nrow(mark_membership)))
cat(sprintf("  RUNX2 AND H3K27ac  (both at +-2kb):  %d\n",
            sum(mark_membership$RUNX2_and_H3K27ac)))
cat(sprintf("  RUNX2 AND H3K27me3 (both at +-2kb):  %d\n",
            sum(mark_membership$RUNX2_and_H3K27me3)))
cat(sprintf("  RUNX2 only (no H3K27ac or H3K27me3): %d\n",
            sum(mark_membership$RUNX2_only_mark)))
cat(sprintf("  H3K27ac only (no RUNX2 or H3K27me3): %d\n",
            sum(mark_membership$H3K27ac_only_mark)))
cat(sprintf("  H3K27me3 only (no RUNX2 or H3K27ac): %d\n",
            sum(mark_membership$H3K27me3_only_mark)))
cat(sprintf("  Bivalent (H3K27ac AND H3K27me3):      %d\n",
            sum(mark_membership$bivalent)))
cat("  -> step3b_chromatin_mark_membership.csv\n\n")

###############################################################################
# STEP 4 -- Pathway enrichment: Reactome + Hallmark MSigDB
###############################################################################

cat("====== STEP 4: Pathway enrichment (Reactome + Hallmark) ======\n")

hallmark_t2g <- msigdbr(species = "Homo sapiens", category = "H") %>%
  select(gs_name, entrez_gene) %>%
  mutate(entrez_gene = as.character(entrez_gene)) %>%
  rename(term = gs_name, gene = entrez_gene)

bg_entrez <- keys(org.Hs.eg.db, keytype = "ENTREZID")

run_enrichment <- function(gene_symbols, label, out_prefix) {
  n <- length(gene_symbols)
  cat(sprintf("\n  -- %s  (n = %d genes) --\n", label, n))
  if (n < 5) { cat("  Too few genes -- skipping.\n"); return(list()) }

  ids <- bitr(gene_symbols, fromType = "SYMBOL", toType = "ENTREZID",
              OrgDb = org.Hs.eg.db, drop = TRUE)
  cat(sprintf("  Mapped %d / %d to Entrez IDs\n", nrow(ids), n))
  res <- list()

  # Reactome
  r <- tryCatch(
    enrichPathway(gene = ids$ENTREZID, universe = bg_entrez,
                  organism = "human", pvalueCutoff = 0.05,
                  qvalueCutoff = 0.2, readable = TRUE),
    error = function(e) { cat("  Reactome error:", e$message, "\n"); NULL })
  if (!is.null(r) && nrow(r) > 0) {
    cat(sprintf("  Reactome: %d significant pathways\n", nrow(r)))
    write.csv(as.data.frame(r), file.path(OUT, paste0(out_prefix, "_reactome.csv")), row.names = FALSE)
    res$reactome <- r
  } else cat("  Reactome: 0 significant pathways\n")

  # Hallmark
  h <- tryCatch(
    enricher(gene = ids$ENTREZID, universe = bg_entrez,
             TERM2GENE = hallmark_t2g, pvalueCutoff = 0.05, qvalueCutoff = 0.2),
    error = function(e) { cat("  Hallmark error:", e$message, "\n"); NULL })
  if (!is.null(h) && nrow(h) > 0) {
    h <- setReadable(h, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
    cat(sprintf("  Hallmark:  %d significant gene sets\n", nrow(h)))
    write.csv(as.data.frame(h), file.path(OUT, paste0(out_prefix, "_hallmark.csv")), row.names = FALSE)
    res$hallmark <- h
  } else cat("  Hallmark:  0 significant gene sets\n")
  res
}

enrich_ac  <- run_enrichment(h3k27ac_only_genes$SYMBOL,  "H3K27ac-only  (+-2kb)", "step4_h3k27ac_only")
enrich_me3 <- run_enrichment(h3k27me3_only_genes$SYMBOL, "H3K27me3-only (+-2kb)", "step4_h3k27me3_only")

pdf(file.path(OUT, "step4_pathway_enrichment.pdf"), width = 14, height = 9)
plot_enrich <- function(obj, lbl, col) {
  if (!is.null(obj$reactome) && nrow(obj$reactome) > 0) {
    print(dotplot(obj$reactome, showCategory = 20, font.size = 10) +
      scale_color_gradient(low = col, high = "grey95") +
      labs(title = sprintf("Reactome ORA -- %s genes (promoter +-2kb)", lbl)) +
      theme_bw(base_size = 11) + theme(plot.title = element_text(face = "bold")))
  }
  if (!is.null(obj$hallmark) && nrow(obj$hallmark) > 0) {
    print(dotplot(obj$hallmark, showCategory = 20, font.size = 10) +
      scale_color_gradient(low = col, high = "grey95") +
      labs(title = sprintf("Hallmark MSigDB ORA -- %s genes (promoter +-2kb)", lbl), x = "Gene Ratio") +
      theme_bw(base_size = 11) + theme(plot.title = element_text(face = "bold")))
  }
}
plot_enrich(enrich_ac,  "H3K27ac-only",  CB["H3K27ac"])
plot_enrich(enrich_me3, "H3K27me3-only", CB["H3K27me3"])
dev.off()
cat("\n  -> step4_pathway_enrichment.pdf\n\n")

###############################################################################
# STEP 5 -- Activated DEGs x CUT&RUN (+-2kb TSS)
###############################################################################

cat("====== STEP 5: Activated DEGs x CUT&RUN (+-2kb TSS) ======\n")

activated_annot <- activated %>%
  mutate(
    has_RUNX2    = gene %in% runx2_prox_genes$SYMBOL,
    has_H3K27ac  = gene %in% h3k27ac_prox_genes$SYMBOL,
    has_H3K27me3 = gene %in% h3k27me3_prox_genes$SYMBOL
  ) %>%
  left_join(runx2_prox_genes    %>% select(SYMBOL, runx2_n_peaks   = n_peaks,
                                            runx2_max_signal = max_signal,
                                            runx2_closest_bp = closest_dist_bp),
            by = c("gene" = "SYMBOL")) %>%
  left_join(h3k27ac_prox_genes  %>% select(SYMBOL, ac_n_peaks      = n_peaks,
                                            ac_max_signal    = max_signal,
                                            ac_closest_bp    = closest_dist_bp),
            by = c("gene" = "SYMBOL")) %>%
  left_join(h3k27me3_prox_genes %>% select(SYMBOL, me3_n_peaks     = n_peaks,
                                            me3_max_signal   = max_signal,
                                            me3_closest_bp   = closest_dist_bp),
            by = c("gene" = "SYMBOL"))

cat(sprintf("  RUNX2 bound:              %d / %d  (%.1f%%)\n",
    sum(activated_annot$has_RUNX2),    nrow(activated_annot), 100*mean(activated_annot$has_RUNX2)))
cat(sprintf("  H3K27ac:                  %d / %d  (%.1f%%)\n",
    sum(activated_annot$has_H3K27ac),  nrow(activated_annot), 100*mean(activated_annot$has_H3K27ac)))
cat(sprintf("  H3K27me3:                 %d / %d  (%.1f%%)\n",
    sum(activated_annot$has_H3K27me3), nrow(activated_annot), 100*mean(activated_annot$has_H3K27me3)))
cat(sprintf("  RUNX2 + H3K27ac:          %d / %d\n",
    sum(activated_annot$has_RUNX2 & activated_annot$has_H3K27ac),  nrow(activated_annot)))
cat(sprintf("  RUNX2 + H3K27ac, no me3:  %d / %d  (direct activated)\n",
    sum(activated_annot$has_RUNX2 & activated_annot$has_H3K27ac & !activated_annot$has_H3K27me3),
    nrow(activated_annot)))

write.csv(activated_annot, file.path(OUT, "step5_activated_DEG_cutandrun.csv"), row.names = FALSE)
cat("  -> step5_activated_DEG_cutandrun.csv\n\n")

###############################################################################
# STEP 6 -- Repressed DEGs x CUT&RUN (+-2kb TSS)
###############################################################################

cat("====== STEP 6: Repressed DEGs x CUT&RUN (+-2kb TSS) ======\n")

repressed_annot <- repressed %>%
  mutate(
    has_RUNX2    = gene %in% runx2_prox_genes$SYMBOL,
    has_H3K27ac  = gene %in% h3k27ac_prox_genes$SYMBOL,
    has_H3K27me3 = gene %in% h3k27me3_prox_genes$SYMBOL
  ) %>%
  left_join(runx2_prox_genes    %>% select(SYMBOL, runx2_n_peaks   = n_peaks,
                                            runx2_max_signal = max_signal,
                                            runx2_closest_bp = closest_dist_bp),
            by = c("gene" = "SYMBOL")) %>%
  left_join(h3k27ac_prox_genes  %>% select(SYMBOL, ac_n_peaks      = n_peaks,
                                            ac_max_signal    = max_signal,
                                            ac_closest_bp    = closest_dist_bp),
            by = c("gene" = "SYMBOL")) %>%
  left_join(h3k27me3_prox_genes %>% select(SYMBOL, me3_n_peaks     = n_peaks,
                                            me3_max_signal   = max_signal,
                                            me3_closest_bp   = closest_dist_bp),
            by = c("gene" = "SYMBOL"))

cat(sprintf("  RUNX2 bound:               %d / %d  (%.1f%%)\n",
    sum(repressed_annot$has_RUNX2),    nrow(repressed_annot), 100*mean(repressed_annot$has_RUNX2)))
cat(sprintf("  H3K27ac:                   %d / %d  (%.1f%%)\n",
    sum(repressed_annot$has_H3K27ac),  nrow(repressed_annot), 100*mean(repressed_annot$has_H3K27ac)))
cat(sprintf("  H3K27me3:                  %d / %d  (%.1f%%)\n",
    sum(repressed_annot$has_H3K27me3), nrow(repressed_annot), 100*mean(repressed_annot$has_H3K27me3)))
cat(sprintf("  RUNX2 + H3K27me3:          %d / %d\n",
    sum(repressed_annot$has_RUNX2 & repressed_annot$has_H3K27me3), nrow(repressed_annot)))
cat(sprintf("  RUNX2 + H3K27me3, no ac:   %d / %d  (direct repressed)\n",
    sum(repressed_annot$has_RUNX2 & repressed_annot$has_H3K27me3 & !repressed_annot$has_H3K27ac),
    nrow(repressed_annot)))

write.csv(repressed_annot, file.path(OUT, "step6_repressed_DEG_cutandrun.csv"), row.names = FALSE)
cat("  -> step6_repressed_DEG_cutandrun.csv\n\n")

###############################################################################
# VENN DIAGRAMS
###############################################################################

cat("Generating Venn diagrams...\n")

pdf(file.path(OUT, "venn_diagrams.pdf"), width = 14, height = 7)

venn_act <- list(
  RNA_seq_activated = activated$gene,
  RUNX2_bound       = runx2_prox_genes$SYMBOL,
  H3K27ac           = h3k27ac_prox_genes$SYMBOL
)
venn_rep <- list(
  RNA_seq_repressed = repressed$gene,
  RUNX2_bound       = runx2_prox_genes$SYMBOL,
  H3K27me3          = h3k27me3_prox_genes$SYMBOL
)

p_venn_act <- ggvenn(venn_act,
  fill_color = c("#E8696B", CB["RUNX2"], CB["H3K27ac"]),
  stroke_size = 0.5, set_name_size = 4, text_size = 3.8) +
  ggtitle("Activated candidates: RNA-seq vs CUT&RUN (+-2kb TSS)") +
  theme(plot.title = element_text(face = "bold", hjust = 0.5))

p_venn_rep <- ggvenn(venn_rep,
  fill_color = c("#E8696B", CB["RUNX2"], CB["H3K27me3"]),
  stroke_size = 0.5, set_name_size = 4, text_size = 3.8) +
  ggtitle("Repressed candidates: RNA-seq vs CUT&RUN (+-2kb TSS)") +
  theme(plot.title = element_text(face = "bold", hjust = 0.5))

print(p_venn_act + p_venn_rep)
dev.off()
cat("  -> venn_diagrams.pdf\n\n")

###############################################################################
# CHROMATIN STATE SUMMARY BAR CHART
###############################################################################

cat("Generating chromatin state summary bar chart...\n")

chrom_bar <- tibble(
  Category = factor(c(
    "RUNX2\nbound", "H3K27ac\nonly", "H3K27me3\nonly", "Bivalent",
    "Act.DEG\n+ RUNX2", "Act.DEG\n+ H3K27ac", "Act.DEG\n+ H3K27me3",
    "Rep.DEG\n+ RUNX2", "Rep.DEG\n+ H3K27ac", "Rep.DEG\n+ H3K27me3"
  ), levels = c(
    "RUNX2\nbound", "H3K27ac\nonly", "H3K27me3\nonly", "Bivalent",
    "Act.DEG\n+ RUNX2", "Act.DEG\n+ H3K27ac", "Act.DEG\n+ H3K27me3",
    "Rep.DEG\n+ RUNX2", "Rep.DEG\n+ H3K27ac", "Rep.DEG\n+ H3K27me3"
  )),
  Count = c(
    nrow(runx2_prox_genes), nrow(h3k27ac_only_genes),
    nrow(h3k27me3_only_genes), length(bivalent_genes),
    sum(activated_annot$has_RUNX2),    sum(activated_annot$has_H3K27ac),
    sum(activated_annot$has_H3K27me3),
    sum(repressed_annot$has_RUNX2),    sum(repressed_annot$has_H3K27ac),
    sum(repressed_annot$has_H3K27me3)
  ),
  Group = c(rep("Genome-wide (+-2kb)", 4),
            rep("Activated DEGs", 3),
            rep("Repressed DEGs", 3)),
  Fill  = c(CB["RUNX2"], CB["H3K27ac"], CB["H3K27me3"], CB["bivalent"],
            CB["RUNX2"], CB["H3K27ac"], CB["H3K27me3"],
            CB["RUNX2"], CB["H3K27ac"], CB["H3K27me3"])
)

p_bar <- ggplot(chrom_bar, aes(x = Category, y = Count, fill = Category)) +
  geom_col(width = 0.7, show.legend = FALSE) +
  geom_text(aes(label = Count), vjust = -0.3, size = 3.8) +
  scale_fill_manual(values = setNames(chrom_bar$Fill, chrom_bar$Category)) +
  facet_wrap(~ Group, scales = "free_x", nrow = 1) +
  labs(
    title    = "Promoter-proximal (+-2kb TSS) CUT&RUN signal",
    subtitle = "Gene counts: all comparisons use peaks within +-2kb of any annotated TSS",
    x = NULL, y = "Number of genes"
  ) +
  theme_bw(base_size = 11) +
  theme(
    axis.text.x        = element_text(angle = 35, hjust = 1, size = 9),
    panel.grid.major.x = element_blank(),
    plot.title         = element_text(face = "bold"),
    strip.background   = element_rect(fill = "#E8E8E8"),
    strip.text         = element_text(face = "bold")
  )

pdf(file.path(OUT, "chromatin_state_summary.pdf"), width = 16, height = 7)
print(p_bar)
dev.off()
cat("  -> chromatin_state_summary.pdf\n\n")

###############################################################################
# FINAL SUMMARY
###############################################################################

cat("=================================================================\n")
cat("       PROMOTER-PROXIMAL ANALYSIS COMPLETE  (+-2kb TSS)\n")
cat("=================================================================\n")
cat(sprintf("  RUNX2 peaks total:              %d\n",   length(runx2_peaks)))
cat(sprintf("  RUNX2 peaks within +-2kb:       %d  (%.1f%%)\n",
            nrow(runx2_prox_peaks), 100*nrow(runx2_prox_peaks)/length(runx2_peaks)))
cat(sprintf("  RUNX2-bound genes (+-2kb):      %d\n",   nrow(runx2_prox_genes)))
cat(sprintf("  H3K27ac genes (+-2kb):          %d  -> H3K27ac-only: %d\n",
            nrow(h3k27ac_prox_genes), nrow(h3k27ac_only_genes)))
cat(sprintf("  H3K27me3 genes (+-2kb):         %d  -> H3K27me3-only: %d\n",
            nrow(h3k27me3_prox_genes), nrow(h3k27me3_only_genes)))
cat(sprintf("  Bivalent (both marks, +-2kb):   %d\n",   length(bivalent_genes)))
cat("  -------------------------------------------------------\n")
cat(sprintf("  Activated DEGs: %d total\n", nrow(activated_annot)))
cat(sprintf("    + RUNX2: %d   + H3K27ac: %d   + H3K27me3: %d\n",
    sum(activated_annot$has_RUNX2),
    sum(activated_annot$has_H3K27ac),
    sum(activated_annot$has_H3K27me3)))
cat(sprintf("  Repressed DEGs: %d total\n", nrow(repressed_annot)))
cat(sprintf("    + RUNX2: %d   + H3K27ac: %d   + H3K27me3: %d\n",
    sum(repressed_annot$has_RUNX2),
    sum(repressed_annot$has_H3K27ac),
    sum(repressed_annot$has_H3K27me3)))
cat("=================================================================\n")
cat(sprintf("Output: %s\n", OUT))
cat("  s0_peak_annotation_plots.pdf\n")
cat("  s0_peak_annotation_pies.pdf\n")
cat("  step1_runx2_proximal_peaks.csv / _genes.csv\n")
cat("  step2_h3k27ac_proximal_genes.csv / _only_genes.csv\n")
cat("  step3_h3k27me3_proximal_genes.csv / _only_genes.csv\n")
cat("  step4_*_reactome.csv / *_hallmark.csv\n")
cat("  step4_pathway_enrichment.pdf\n")
cat("  step5_activated_DEG_cutandrun.csv\n")
cat("  step6_repressed_DEG_cutandrun.csv\n")
cat("  venn_diagrams.pdf\n")
cat("  chromatin_state_summary.pdf\n")
cat("=================================================================\n")
cat("\nNEXT: run analyse_enhancers.R for distal peak / enhancer analysis\n")
