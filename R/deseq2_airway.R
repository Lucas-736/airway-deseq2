#!/usr/bin/env Rscript
# =============================================================================
# Differential expression analysis of the airway dataset (GSE52778) with DESeq2
# -----------------------------------------------------------------------------
# Experiment (Himes et al. 2014, PubMed 24926665):
#   Human airway smooth muscle (ASM) cell lines treated with dexamethasone
#   (a synthetic glucocorticoid) vs. untreated controls. Four cell lines, each
#   with a treated and an untreated sample -> 8 RNA-seq samples.
#
# Goal:
#   Run the full DESeq2 pipeline (size-factor normalization, dispersion
#   estimation, negative-binomial GLM, Wald test), identify differentially
#   expressed genes (DEGs), visualise the results (PCA, volcano, boxplots),
#   and run a quick pathway-enrichment analysis with enrichR.
#
# Run with:   Rscript R/deseq2_airway.R
# =============================================================================

suppressWarnings(suppressMessages({

# ---- 0. Dependencies --------------------------------------------------------
# Install anything missing. CRAN packages via install.packages, Bioconductor
# packages via BiocManager.
cran_pkgs <- c("ggplot2", "ggrepel", "pheatmap", "RColorBrewer", "enrichR")
bioc_pkgs <- c("DESeq2", "airway", "org.Hs.eg.db", "AnnotationDbi", "apeglm")

install_if_missing <- function(pkgs, bioc = FALSE) {
  for (p in pkgs) {
    if (!requireNamespace(p, quietly = TRUE)) {
      if (bioc) {
        if (!requireNamespace("BiocManager", quietly = TRUE))
          install.packages("BiocManager", repos = "https://cloud.r-project.org")
        BiocManager::install(p, update = FALSE, ask = FALSE)
      } else {
        install.packages(p, repos = "https://cloud.r-project.org")
      }
    }
  }
}
install_if_missing(cran_pkgs, bioc = FALSE)
install_if_missing(bioc_pkgs, bioc = TRUE)

library(DESeq2)
library(airway)
library(ggplot2)
library(ggrepel)
library(pheatmap)
library(RColorBrewer)
library(AnnotationDbi)
library(org.Hs.eg.db)

}))

# Output directories (relative to repo root)
dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

set.seed(1234)

# ---- 1. Load data -----------------------------------------------------------
# The `airway` Bioconductor package ships the count matrix + sample metadata
# for GSE52778 as a SummarizedExperiment, so no manual download is needed.
data("airway")
se <- airway

# `dex` is the treatment factor: "trt" (dexamethasone) vs "untrt" (control).
# Make "untrt" the reference level so log2FC > 0 means up-regulated by dex.
se$dex <- relevel(se$dex, ref = "untrt")

cat("Samples:", ncol(se), " | Genes (raw):", nrow(se), "\n")
print(as.data.frame(colData(se)[, c("cell", "dex")]))

# ---- 2. Build DESeqDataSet --------------------------------------------------
# Design ~ cell + dex: control for the paired cell-line effect while testing
# the dexamethasone effect (dex is the variable of interest).
dds <- DESeqDataSet(se, design = ~ cell + dex)

# Pre-filter low-count genes (keep genes with >= 10 reads across samples).
keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep, ]
cat("Genes after filtering:", nrow(dds), "\n")

# ---- 3. Run the DESeq2 pipeline --------------------------------------------
# DESeq() performs: size-factor estimation (normalization),
# dispersion estimation, and the negative-binomial GLM fit + Wald test.
dds <- DESeq(dds)

# Dispersion-estimate diagnostic plot
png("figures/dispersion_estimates.png", width = 1400, height = 1000, res = 150)
plotDispEsts(dds, main = "DESeq2 dispersion estimates")
dev.off()

# ---- 4. Extract DE results --------------------------------------------------
res <- results(dds, contrast = c("dex", "trt", "untrt"), alpha = 0.05)
# Shrink log2 fold changes for ranking / volcano (apeglm).
resLFC <- lfcShrink(dds, coef = "dex_trt_vs_untrt", type = "apeglm")

# Map Ensembl IDs -> gene symbols
res$symbol <- mapIds(org.Hs.eg.db, keys = rownames(res),
                     column = "SYMBOL", keytype = "ENSEMBL",
                     multiVals = "first")
resLFC$symbol <- res$symbol

resOrdered <- res[order(res$padj), ]

# Significant DEGs at padj < 0.05
sig <- subset(as.data.frame(resOrdered), padj < 0.05)
n_sig    <- nrow(sig)
n_up     <- sum(sig$log2FoldChange > 0, na.rm = TRUE)
n_down   <- sum(sig$log2FoldChange < 0, na.rm = TRUE)

cat("\n==== DE summary (padj < 0.05) ====\n")
cat("Significant DEGs:", n_sig, " | up:", n_up, " | down:", n_down, "\n")

# Save full + significant result tables
write.csv(as.data.frame(resOrdered), "results/DESeq2_all_genes.csv")
write.csv(sig, "results/DESeq2_significant_DEGs.csv")
writeLines(c(
  paste0("Dataset: airway (GSE52778)"),
  paste0("Design: ~ cell + dex"),
  paste0("Samples: ", ncol(dds)),
  paste0("Genes tested: ", nrow(dds)),
  paste0("Significant DEGs (padj < 0.05): ", n_sig),
  paste0("  up-regulated: ", n_up),
  paste0("  down-regulated: ", n_down)
), "results/summary.txt")

# ---- 5. Visualisation -------------------------------------------------------

## 5a. PCA on variance-stabilised counts
vsd <- vst(dds, blind = FALSE)
pcaData <- plotPCA(vsd, intgroup = c("dex", "cell"), returnData = TRUE)
percentVar <- round(100 * attr(pcaData, "percentVar"))
p_pca <- ggplot(pcaData, aes(PC1, PC2, color = dex, shape = cell)) +
  geom_point(size = 4) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  ggtitle("PCA of airway samples (VST counts)") +
  theme_bw(base_size = 13)
ggsave("figures/PCA.png", p_pca, width = 7, height = 5, dpi = 150)

## 5b. Volcano plot
volc <- as.data.frame(resLFC)
volc$sig <- ifelse(!is.na(volc$padj) & volc$padj < 0.05 &
                     abs(volc$log2FoldChange) > 1, "DEG", "ns")
top_lab <- head(volc[order(volc$padj), ], 15)
p_volc <- ggplot(volc, aes(log2FoldChange, -log10(padj), color = sig)) +
  geom_point(alpha = 0.5, size = 1) +
  scale_color_manual(values = c(DEG = "firebrick", ns = "grey70")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
  geom_text_repel(data = top_lab, aes(label = symbol), size = 3,
                  max.overlaps = 20, show.legend = FALSE) +
  labs(title = "Volcano plot: dexamethasone vs. control",
       x = "log2 fold change (shrunken)", y = "-log10 adjusted p-value",
       color = NULL) +
  theme_bw(base_size = 13)
ggsave("figures/volcano.png", p_volc, width = 8, height = 6, dpi = 150)

## 5c. MA plot
png("figures/MA_plot.png", width = 1400, height = 1000, res = 150)
plotMA(resLFC, ylim = c(-5, 5), main = "MA plot (shrunken LFC)")
dev.off()

## 5d. Boxplots (normalized counts) of the top differentially expressed genes
top_genes <- rownames(resOrdered)[1:6]
norm_counts <- counts(dds, normalized = TRUE)
box_df <- do.call(rbind, lapply(top_genes, function(g) {
  data.frame(gene   = ifelse(is.na(res[g, "symbol"]), g, res[g, "symbol"]),
             count  = norm_counts[g, ],
             dex    = colData(dds)$dex)
}))
p_box <- ggplot(box_df, aes(dex, count, fill = dex)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6) +
  geom_jitter(width = 0.15, size = 1.5) +
  facet_wrap(~ gene, scales = "free_y") +
  scale_y_log10() +
  labs(title = "Top DEGs: normalized counts by treatment",
       x = NULL, y = "normalized count (log10)") +
  theme_bw(base_size = 12) + theme(legend.position = "none")
ggsave("figures/top_DEG_boxplots.png", p_box, width = 9, height = 6, dpi = 150)

## 5e. Sample-distance heatmap
sampleDists <- dist(t(assay(vsd)))
sdm <- as.matrix(sampleDists)
rownames(sdm) <- paste(vsd$dex, vsd$cell, sep = "-")
colnames(sdm) <- NULL
colors <- colorRampPalette(rev(brewer.pal(9, "Blues")))(255)
png("figures/sample_distance_heatmap.png", width = 1400, height = 1100, res = 150)
pheatmap(sdm, clustering_distance_rows = sampleDists,
         clustering_distance_cols = sampleDists, col = colors,
         main = "Sample-to-sample distances")
dev.off()

# ---- 6. Pathway enrichment (enrichR) ---------------------------------------
# Enrichment of the significant DEGs against common gene-set libraries.
enrich_ok <- requireNamespace("enrichR", quietly = TRUE)
if (enrich_ok) {
  enr <- tryCatch({
    library(enrichR)
    deg_symbols <- na.omit(unique(sig$symbol))
    dbs <- c("GO_Biological_Process_2021",
             "KEGG_2021_Human",
             "MSigDB_Hallmark_2020")
    e <- enrichr(deg_symbols, dbs)
    for (db in names(e)) {
      write.csv(e[[db]],
                file = file.path("results", paste0("enrichr_", db, ".csv")),
                row.names = FALSE)
    }
    # Bar plot of top GO BP terms
    go <- e[["GO_Biological_Process_2021"]]
    go <- head(go[order(go$Adjusted.P.value), ], 12)
    go$Term <- factor(go$Term, levels = rev(go$Term))
    p_enr <- ggplot(go, aes(x = -log10(Adjusted.P.value), y = Term)) +
      geom_col(fill = "steelblue") +
      labs(title = "Top enriched GO Biological Process terms",
           x = "-log10 adjusted p-value", y = NULL) +
      theme_bw(base_size = 11)
    ggsave("figures/enrichment_GO_BP.png", p_enr, width = 9, height = 5, dpi = 150)
    TRUE
  }, error = function(err) {
    message("enrichR step skipped (needs internet): ", conditionMessage(err))
    FALSE
  })
}

cat("\nDone. Tables -> results/ , figures -> figures/\n")
