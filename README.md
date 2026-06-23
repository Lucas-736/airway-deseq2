# Airway RNA-seq differential expression with DESeq2

Differential expression analysis of the **airway** dataset (GEO **GSE52778**,
Himes *et al.* 2014) using the full **DESeq2** pipeline in R / Bioconductor.

Human airway smooth muscle (ASM) cell lines were treated with **dexamethasone**
(a synthetic glucocorticoid with anti-inflammatory effects) and compared against
untreated controls. Four cell lines, each with a treated and an untreated
sample → **8 RNA-seq samples**.

## Question

Which genes change expression in airway smooth muscle cells in response to
dexamethasone? (Design: `~ cell + dex`, with `dex` as the variable of interest
and the cell line included as a paired covariate.)

## Workflow

The pipeline in [`R/deseq2_airway.R`](R/deseq2_airway.R):

1. **Load data** — count matrix + sample metadata from the `airway` Bioconductor
   package (GSE52778).
2. **Build `DESeqDataSet`** with design `~ cell + dex`; pre-filter low-count genes.
3. **Run DESeq2** — size-factor normalization → dispersion estimation →
   negative-binomial GLM → **Wald test**.
4. **Extract DEGs** at `padj < 0.05` (with apeglm log2FC shrinkage for ranking).
5. **Annotate** Ensembl IDs → gene symbols (`org.Hs.eg.db`).
6. **Visualise** — PCA, volcano plot, MA plot, top-DEG boxplots,
   sample-distance heatmap, dispersion plot.
7. **Pathway enrichment** of the DEGs with `enrichR`
   (GO Biological Process, KEGG, MSigDB Hallmark).

## How to run

Requires R (≥ 4.2). The script auto-installs any missing packages (CRAN +
Bioconductor) on first run.

```bash
Rscript R/deseq2_airway.R
```

Outputs are written to:

- `results/` — `DESeq2_all_genes.csv`, `DESeq2_significant_DEGs.csv`,
  `summary.txt`, and `enrichr_*.csv`
- `figures/` — `PCA.png`, `volcano.png`, `MA_plot.png`,
  `top_DEG_boxplots.png`, `sample_distance_heatmap.png`,
  `dispersion_estimates.png`, `enrichment_GO_BP.png`

## Results

Of **22,369** tested genes (8 samples), DESeq2 identifies **4,030** significant
DEGs at `padj < 0.05` — **2,208 up-regulated** and **1,822 down-regulated** by
dexamethasone (see [`results/summary.txt`](results/summary.txt)). Full tables:
[`DESeq2_all_genes.csv`](results/DESeq2_all_genes.csv),
[`DESeq2_significant_DEGs.csv`](results/DESeq2_significant_DEGs.csv).

| PCA | Volcano |
|-----|---------|
| ![PCA](figures/PCA.png) | ![Volcano](figures/volcano.png) |

| Top-DEG boxplots | GO enrichment |
|------------------|---------------|
| ![Boxplots](figures/top_DEG_boxplots.png) | ![GO](figures/enrichment_GO_BP.png) |

Enrichment of the DEGs (enrichR) recovers cell-migration, receptor
tyrosine-kinase signalling, collagen/extracellular-matrix organisation and
inflammation-related pathways — consistent with the known anti-inflammatory and
remodelling effects of glucocorticoids on airway smooth muscle.

## Tech stack

R · Bioconductor (`DESeq2`, `airway`, `org.Hs.eg.db`, `apeglm`) ·
`ggplot2` · `enrichR`

## Data & credits

- Data: GEO [GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778),
  Himes *et al.* (2014), *PLoS ONE* (PubMed 24926665), distributed via the
  Bioconductor [`airway`](https://bioconductor.org/packages/airway/) package.
- The analysis design follows the standard Bioconductor RNA-seq workflow
  (Love *et al.* 2015) and was developed as a learning exercise inspired by the
  [statOmics SGA](https://github.com/statOmics/SGA) course material.
