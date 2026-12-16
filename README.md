# Comparative transcriptomics of porcine and human pluripotent stem cells

Analysis code for bulk RNA-seq comparisons of porcine and human pluripotent
stem cells (PSCs), with a focus on WNT signaling.

**Publication:** Neira JA<sup>#</sup>, Ramesh PS<sup>#</sup>, Hiles E, Rusteika M, Conrad JV,
Lo Vercio LD, Dardari R, Freeman J, Semper C, Stewart R, Chu LF\*. Differential
WNT signaling regulates porcine pluripotent stem cell maintenance and initiation
of a species-specific segmentation clock. *Manuscript in preparation.*  
<sup>#</sup>Equal contribution; \*corresponding author.

## Requirements

R ≥ 4.2 and the following packages:

```r
install.packages(c("BiocManager", "rmarkdown", "dplyr", "readxl", "writexl",
                   "ggplot2", "ggpubr", "ggrepel", "pheatmap", "RColorBrewer",
                   "viridis", "UpSetR"))
BiocManager::install(c("DESeq2", "apeglm", "AnnotationDbi", "org.Hs.eg.db",
                       "org.Ss.eg.db", "clusterProfiler", "enrichplot"))
```

## Input

- **Count tables:** tab-delimited, a `GeneID` column (gene symbols) followed by
  one column of raw counts per sample, placed under `data/`.
- **`config/data_sources_*.csv`:** one row per count table: `dataset_name`,
  `filepath`, and an optional `remove_pattern` regex for rows to drop
  (e.g. `^ENSSSCG` for unannotated pig genes).
- **`config/sample_metadata_*.txt`:** tab-delimited, one row per sample in the
  same order as the count columns; the first column is the sample ID, the
  others are covariates (e.g. `CellType`, `Dataset`).

Templates for both config files are in `config/`.

## Usage

Run from the repository root. Each notebook has a parameter chunk at the top:
copy the notebook (`*_local.Rmd` and `config/*_full.*` are git-ignored), set
the parameters, then run it chunk by chunk in RStudio or render it:

```r
rmarkdown::render("run_differential_expression.Rmd")
```

| Notebook | Does | Writes to `figures/<ANALYSIS_NAME>/` |
|---|---|---|
| `run_differential_expression.Rmd` | One two-group DESeq2 contrast | DE tables (`allGenes`, `sigGenes`, `normalized_counts`), PCA, sample correlation, MA plots, GO/KEGG enrichment, WNT gene table |
| `run_upset.Rmd` | Overlap of significant genes across contrasts | UpSet plot, gene lists and overlaps, summary table |
| `run_heatmap.Rmd` | Heatmap of selected genes from `normalized_counts.xlsx` | Heatmap PDF |

Each notebook also saves `sessionInfo()` with its outputs.

## Methods

- Count tables are merged on shared gene symbols (duplicate symbols summed).
- Differential expression: DESeq2 (Wald test) with apeglm log2 fold-change
  shrinkage; genes with Benjamini–Hochberg adjusted p < 0.05 are significant.
- QC: PCA and Pearson sample–sample correlation on variance-stabilized counts.
- Enrichment: clusterProfiler GO (biological process) and KEGG over-representation
  for up- and down-regulated genes (|log2FC| > 1, padj < 0.05) against all
  tested genes. Human annotations (`org.Hs.eg.db`, KEGG `hsa`) are used for pig
  samples as well, since gene symbols are human-standardized and pig annotation
  coverage is much sparser. KEGG is queried online, so results can change
  slightly as KEGG is updated.
- The WNT gene list (`config/WntSignalingPathway.txt`, used for the WNT gene
  table, UpSet plots and heatmaps) comprises human gene products annotated to
  GO:0016055 (Wnt signaling pathway), including its child terms, retrieved
  from AmiGO 2 on 25 March 2025 (GO release 2025-03-16); protein-complex and
  non-coding RNA entries were excluded.

## Data

Our samples: GEO accession pending. Public datasets: Choi et al. 2019, Choi et al.
2024, Yoshimatsu et al. 2021, Zhu et al. 2023, Xiang et al. 2024, Zhi et al.
2022, Selmi et al. 2021, Io et al. 2021, Secher et al. 2017 (accessions in
Supplementary Table 1 of the paper).

## License and contact

MIT (see `LICENSE`). Questions: open an issue, or contact Dr. Li-Fang Chu
(lifangjack.chu@ucalgary.ca), University of Calgary.
