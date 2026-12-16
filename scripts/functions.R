# Helper functions for the run_*.Rmd notebooks.

# ---- Plot output -------------------------------------------------------------

# Draw to a PDF, then again on screen when running interactively.
save_plot <- function(file, draw, width = 8, height = 8) {
  pdf(file, width = width, height = height, onefile = FALSE)
  dev <- dev.cur()
  on.exit(if (dev %in% dev.list()) dev.off(dev))
  draw()
  dev.off(dev)
  if (interactive()) draw()
  invisible(file)
}

draw_pheatmap <- function(h) function() {
  grid::grid.newpage()
  grid::grid.draw(h$gtable)
}

# One color per level (ColorBrewer Set2 + Set3); NULL past 20 levels so
# pheatmap falls back to its own colors.
annotation_colors <- function(annotation_df) {
  pool <- c(RColorBrewer::brewer.pal(8, "Set2"), RColorBrewer::brewer.pal(12, "Set3"))
  cols <- lapply(annotation_df, function(x) {
    lv <- unique(x)
    if (length(lv) > length(pool)) NULL else setNames(pool[seq_along(lv)], lv)
  })
  Filter(Negate(is.null), cols)
}

# ---- Data loading ------------------------------------------------------------

# Read a tab-delimited count table (GeneID + one column per sample), drop rows
# matching remove_pattern, strip "_suffix" from GeneIDs and sum duplicates.
read_counts <- function(filepath, remove_pattern = NULL) {
  df <- read.table(filepath, header = TRUE, sep = "\t", check.names = FALSE)
  if (!is.null(remove_pattern)) df <- df[!grepl(remove_pattern, df$GeneID), ]
  df$GeneID <- sub("_.*", "", df$GeneID)
  aggregate(. ~ GeneID, data = df, FUN = sum)
}

# Load every dataset in a data-sources CSV and inner-join on GeneID.
load_count_matrix <- function(config_file) {
  cfg <- read.csv(config_file, stringsAsFactors = FALSE)
  datasets <- lapply(seq_len(nrow(cfg)), function(i) {
    pattern <- cfg$remove_pattern[i]
    if (is.na(pattern) || pattern == "") pattern <- NULL
    read_counts(cfg$filepath[i], pattern)
  })
  merged <- Reduce(function(a, b) dplyr::inner_join(a, b, by = "GeneID"), datasets)
  rownames(merged) <- merged$GeneID
  merged$GeneID <- NULL
  merged[] <- lapply(merged, function(x) as.integer(round(x)))
  merged
}

read_metadata <- function(file) {
  read.table(file, header = TRUE, sep = "\t", row.names = 1, stringsAsFactors = FALSE)
}

# Gene symbols from a pathway file (GeneID column) or a one-per-line list
# (an optional header line is skipped).
read_gene_list <- function(file) {
  genes <- sub("[\t ,].*$", "", trimws(readLines(file, warn = FALSE)))
  genes <- genes[nzchar(genes)]
  if (tolower(genes[1]) %in% c("gene", "genes", "geneid", "gene_id", "symbol")) genes <- genes[-1]
  genes
}

read_normalized_counts <- function(file) {
  counts <- as.data.frame(readxl::read_excel(file))
  rownames(counts) <- counts[[1]]
  as.matrix(counts[, -1])
}

# ---- Annotation --------------------------------------------------------------

organism_db <- function(organism) {
  switch(tolower(organism),
    human = , hs = , hsa = list(org = org.Hs.eg.db::org.Hs.eg.db, kegg = "hsa"),
    pig = , ss = , ssc = list(org = org.Ss.eg.db::org.Ss.eg.db, kegg = "ssc"),
    stop("organism must be 'human' or 'pig'")
  )
}

# Add gene name, Ensembl and Entrez IDs to a DESeq2 result (rows = symbols).
annotate_results <- function(res, organism = "human") {
  db <- organism_db(organism)$org
  cols <- intersect(c("GENENAME", "ENSEMBL", "ENTREZID"), AnnotationDbi::columns(db))
  ann <- suppressMessages(AnnotationDbi::select(db, keys = rownames(res),
                                                keytype = "SYMBOL", columns = cols))
  ann <- ann[!duplicated(ann$SYMBOL), ]
  rownames(ann) <- ann$SYMBOL
  for (col in cols) res[[tolower(col)]] <- ann[rownames(res), col]
  res
}

# ---- Plots -------------------------------------------------------------------

plot_pca <- function(vsd, file, intgroup) {
  p <- DESeq2::plotPCA(vsd, intgroup = intgroup)
  save_plot(file, function() print(p), width = 8, height = 6)
}

plot_sample_correlation <- function(vsd, file) {
  cor_mat <- cor(SummarizedExperiment::assay(vsd))
  n <- ncol(cor_mat)
  meta <- as.data.frame(SummarizedExperiment::colData(vsd))
  meta <- meta[, setdiff(colnames(meta), c("sizeFactor", "replaceable")), drop = FALSE]
  meta <- meta[, order(sapply(meta, function(x) length(unique(x))), decreasing = TRUE), drop = FALSE]

  h <- pheatmap::pheatmap(
    cor_mat, silent = TRUE,
    color = colorRampPalette(c("white", "#DEEBF7", "#9ECAE1", "#4292C6", "#08519C"))(100),
    clustering_distance_rows = as.dist(1 - cor_mat),
    clustering_distance_cols = as.dist(1 - cor_mat),
    clustering_method = "ward.D2",
    cellwidth = 12, cellheight = 12,
    fontsize_row = max(5, min(8, 200 / n)), fontsize_col = max(5, min(8, 200 / n)),
    border_color = NA, main = "Sample Correlation (pearson)",
    annotation_col = meta, annotation_row = meta,
    annotation_colors = annotation_colors(meta),
    treeheight_row = 20, treeheight_col = 20
  )
  size <- n * 12 / 72 + 4
  save_plot(file, draw_pheatmap(h), width = max(10, size), height = max(8, size))
  writexl::write_xlsx(cbind(Sample = rownames(cor_mat), as.data.frame(cor_mat)),
                      sub("\\.pdf$", ".xlsx", file))
}

# MA plot. Without highlight: label the top genes. With highlight: mark those
# genes that pass the cutoffs in red (and label them if label = TRUE).
plot_ma <- function(res_df, file, title, highlight = NULL, label = FALSE,
                    fdr = 0.05, fc = 4, top = 20) {
  if (label) res_df <- res_df[complete.cases(res_df$log2FoldChange, res_df$baseMean, res_df$padj), ]
  hits <- res_df[res_df$Row.names %in% highlight &
                 abs(res_df$log2FoldChange) > log2(fc) & res_df$padj < fdr, ]

  p <- ggpubr::ggmaplot(
    res_df, main = title, fdr = fdr, fc = fc, size = 2,
    genenames = as.vector(res_df$Row.names), legend = "top",
    top = if (is.null(highlight)) top else 0,
    label.select = if (is.null(highlight) || label) NULL else hits$Row.names,
    font.label = c("bold", 12), label.rectangle = FALSE, alpha = 0.5,
    font.legend = "bold", font.main = "bold", ggtheme = ggpubr::theme_pubr()
  )
  if (!is.null(highlight)) {
    p <- p + ggplot2::geom_point(
      data = hits, ggplot2::aes(x = log2(baseMean), y = log2FoldChange),
      shape = 21, colour = "black", fill = "red", size = 3, stroke = 1)
  }
  if (label) {
    p <- p + ggrepel::geom_text_repel(
      data = hits, ggplot2::aes(x = log2(baseMean), y = log2FoldChange, label = Row.names),
      size = 4, fontface = "bold", box.padding = 1, point.padding = 1,
      segment.color = "black", segment.size = 1, max.overlaps = Inf)
  }
  save_plot(file, function() print(p))
}

# Gene heatmap. scale: "0to1" (x / max per gene), "row" (z-score) or "none".
plot_gene_heatmap <- function(counts, file, genes = NULL, samples = NULL,
                              metadata = NULL, annotation_cols = NULL, title = NA,
                              scale = "0to1", cluster_rows = TRUE, cluster_cols = FALSE,
                              sort_rows_alpha = FALSE, colors = viridis::viridis(100),
                              width = 10, height = 8) {
  if (!is.null(genes)) {
    missing <- setdiff(genes, rownames(counts))
    if (length(missing)) message(length(missing), " genes not found: ", paste(missing, collapse = ", "))
    counts <- counts[intersect(genes, rownames(counts)), , drop = FALSE]
  }
  if (!is.null(samples)) counts <- counts[, intersect(samples, colnames(counts)), drop = FALSE]
  if (sort_rows_alpha) {
    counts <- counts[order(rownames(counts)), , drop = FALSE]
    cluster_rows <- FALSE
  }

  mat <- switch(scale,
    "0to1" = t(apply(counts, 1, function(x) if (max(x) > 0) x / max(x) else x)),
    row    = t(scale(t(counts))),
    none   = counts,
    stop("scale must be '0to1', 'row' or 'none'")
  )

  ann <- if (!is.null(metadata) && !is.null(annotation_cols)) {
    metadata[colnames(mat), annotation_cols, drop = FALSE]
  }
  h <- pheatmap::pheatmap(
    mat, silent = TRUE, color = colors,
    clustering_distance_rows = "correlation", clustering_distance_cols = "correlation",
    clustering_method = "ward.D2",
    cluster_rows = cluster_rows, cluster_cols = cluster_cols,
    show_colnames = FALSE,
    fontsize_row = if (nrow(mat) > 100) 4 else if (nrow(mat) > 50) 6 else 8,
    fontsize_col = 8, border_color = NA, main = title,
    annotation_col = ann, annotation_colors = if (!is.null(ann)) annotation_colors(ann),
    treeheight_row = 20, treeheight_col = 20
  )
  save_plot(file, draw_pheatmap(h), width = width, height = height)
  message("Heatmap: ", nrow(mat), " genes x ", ncol(mat), " samples -> ", file)
}

# ---- Enrichment --------------------------------------------------------------

# GO (BP) and KEGG over-representation for up- and down-regulated genes.
# KEGG is queried live from rest.kegg.jp; if that fails, KEGG is skipped.
run_enrichment <- function(res_df, organism = "human", lfc = 1, padj = 0.05) {
  db <- organism_db(organism)
  sig <- !is.na(res_df$padj) & res_df$padj < padj
  gene_lists <- list(
    Upregulated   = res_df$entrezid[sig & res_df$log2FoldChange > lfc],
    Downregulated = res_df$entrezid[sig & res_df$log2FoldChange < -lfc]
  )

  go <- clusterProfiler::compareCluster(
    gene_lists, fun = "enrichGO", universe = res_df$entrezid, OrgDb = db$org,
    ont = "BP", keyType = "ENTREZID", pAdjustMethod = "BH", pvalueCutoff = 0.05)

  old <- options(timeout = max(300, getOption("timeout")))
  on.exit(options(old))
  kegg <- tryCatch(
    clusterProfiler::compareCluster(
      gene_lists, fun = "enrichKEGG", universe = res_df$entrezid, organism = db$kegg,
      keyType = "ncbi-geneid", pAdjustMethod = "BH", pvalueCutoff = 0.05),
    error = function(e) {
      message("KEGG skipped: ", conditionMessage(e))
      NULL
    })

  lapply(list(GO = go, KEGG = kegg), add_gene_symbols, org = db$org)
}

add_gene_symbols <- function(enr, org) {
  if (is.null(enr) || nrow(enr@compareClusterResult) == 0) return(enr)
  enr@compareClusterResult$GeneSymbol <- sapply(
    strsplit(enr@compareClusterResult$geneID, "/"), function(ids) {
      sym <- AnnotationDbi::mapIds(org, keys = ids, keytype = "ENTREZID",
                                   column = "SYMBOL", multiVals = "first")
      sym[is.na(sym)] <- ids[is.na(sym)]
      paste(sym, collapse = "/")
    })
  enr
}

plot_enrichment <- function(enr, file, title) {
  if (is.null(enr) || nrow(enr@compareClusterResult) == 0) return(invisible())
  p <- enrichplot::dotplot(enr, showCategory = 10, title = title) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  save_plot(file, function() print(p))
}

# ---- Pathway genes -----------------------------------------------------------

# Pathway genes split into up / not significant / down columns.
split_pathway_genes <- function(genes, res_df, padj = 0.05) {
  up     <- intersect(genes, res_df$Row.names[res_df$log2FoldChange > 0 & res_df$padj < padj])
  nonsig <- intersect(genes, res_df$Row.names[res_df$padj > padj])
  down   <- intersect(genes, res_df$Row.names[res_df$log2FoldChange < 0 & res_df$padj < padj])
  n <- max(length(up), length(nonsig), length(down))
  data.frame(Common_Symbols_Up     = c(up, rep(NA, n - length(up))),
             Common_Symbols_NonSig = c(nonsig, rep(NA, n - length(nonsig))),
             Common_Symbols_Down   = c(down, rep(NA, n - length(down))))
}

# Gene sets highlighted on the MA plots.
ma_gene_sets <- list(
  wnt_ligands = c("WNT1", "WNT2", "WNT2B", "WNT3", "WNT3A", "WNT4", "WNT5A",
                  "WNT5B", "WNT6", "WNT7A", "WNT7B", "WNT8A", "WNT8B", "WNT9A",
                  "WNT9B", "WNT10A", "WNT10B", "WNT11", "WNT16"),
  wnt_receptors = c("LRP5", "LRP6", "FZD1", "FZD2", "FZD3", "FZD4", "FZD5",
                    "FZD6", "FZD7", "FZD8", "FZD9", "FZD10", "FZR1", "SMO",
                    "PORCN", "WLS"),
  pluripotency = c("POU5F1", "NANOG", "SOX2", "LIN28A", "OTX2", "DNMT3A",
                   "DNMT3B", "PRDM14", "DPPA2", "DPPA4", "DPPA5", "ESRRB",
                   "ZIC2", "ZIC3", "ZFP42"),
  wnt_linked = c("ALPK2", "AMFR", "ANKRD6", "CAV1", "CPE", "CSNK1G1",
                 "CSNK2A2", "CTHRC1", "CTNND1", "DAAM1", "DACT1", "DACT3",
                 "DKKL1", "DRD2", "EDA", "EGFR", "FGF10", "FZD1", "FZD10",
                 "GRK5", "GSC", "GSK3B", "HHEX", "KANK1", "KLF4", "KREMEN1",
                 "LATS1", "LRRFIP2", "LRRK1", "LRRK2", "MITF", "MLLT3",
                 "NFKB1", "NID1", "NOTUM", "NR4A2", "PLCG2", "PRICKLE2",
                 "RNF146", "RNF43", "ROR2", "RSPO1", "SCYL2", "SFRP4",
                 "STK3", "SULF1", "TMEM67", "TMEM88", "TNFAIP3", "TTC21B",
                 "UBE2B", "USP47", "VPS35", "WNT2", "WNT2B", "WNT3",
                 "WNT3A", "WNT7A", "WNT8A", "WNT9A", "ZNF703")
)

# ---- Gene-set overlaps -------------------------------------------------------

# Significant genes from each allGenes.xlsx, optionally restricted to a gene set.
load_de_gene_lists <- function(files, lfc = 1, padj = 0.05, direction = "both",
                               gene_filter = NULL) {
  lapply(files, function(f) {
    res <- as.data.frame(readxl::read_excel(f))
    keep <- !is.na(res$padj) & !is.na(res$log2FoldChange) &
            res$padj < padj & abs(res$log2FoldChange) > lfc
    if (direction == "up")   keep <- keep & res$log2FoldChange > 0
    if (direction == "down") keep <- keep & res$log2FoldChange < 0
    genes <- res$Row.names[keep]
    if (!is.null(gene_filter)) genes <- intersect(genes, gene_filter)
    genes
  })
}

plot_upset <- function(gene_lists, file, n_intersects = 20) {
  p <- UpSetR::upset(
    UpSetR::fromList(gene_lists), sets = names(gene_lists),
    nintersects = n_intersects, order.by = "freq",
    mainbar.y.label = "Gene Intersection Size", sets.x.label = "Total Genes Per Set",
    text.scale = 1.5, main.bar.color = "#2166ac", sets.bar.color = "#b2182b")
  save_plot(file, function() print(p), width = 12, height = 7)
}

# Workbook: one sheet per list, plus all-way and (for <= 4 lists) pairwise overlaps.
export_gene_lists <- function(gene_lists, file) {
  n <- max(lengths(gene_lists))
  sheets <- lapply(gene_lists, function(g) data.frame(Gene = c(g, rep(NA, n - length(g)))))
  common <- Reduce(intersect, gene_lists)
  if (length(common)) sheets$All_Overlaps <- data.frame(Gene = common)
  if (length(gene_lists) <= 4) {
    for (pair in combn(names(gene_lists), 2, simplify = FALSE)) {
      shared <- intersect(gene_lists[[pair[1]]], gene_lists[[pair[2]]])
      if (length(shared)) sheets[[paste(pair, collapse = "_AND_")]] <- data.frame(Gene = shared)
    }
  }
  writexl::write_xlsx(sheets, file)
}

summarize_overlaps <- function(gene_lists) {
  common <- Reduce(intersect, gene_lists)
  unique_n <- sapply(names(gene_lists), function(nm) {
    length(setdiff(gene_lists[[nm]], unlist(gene_lists[names(gene_lists) != nm])))
  })
  total <- lengths(gene_lists)
  in_all <- sapply(gene_lists, function(g) sum(g %in% common))
  data.frame(Comparison = names(gene_lists), Total_Genes = total, In_All = in_all,
             Unique = unique_n, Percent_In_All = round(100 * in_all / total, 2))
}
