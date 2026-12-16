suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(jsonlite)
})

project <- "C:/Users/yunar/Desktop/1214/IS_endothelial_program"
outdir <- file.path(project, "results", "GSE273763_independent_bulk_v1")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
raw_counts <- read.delim(
  gzfile(file.path(project, "data", "raw", "GSE273763",
                   "GSE273763_countsmatrix_controlandDKDkidney.txt.gz")),
  header = TRUE, check.names = FALSE
)
gene_ids <- raw_counts[[1]]
counts <- as.matrix(raw_counts[, -1, drop = FALSE])
rownames(counts) <- gene_ids
storage.mode(counts) <- "double"
group <- factor(
  ifelse(grepl("_DKD$", colnames(counts)), "DKD", "Donor"),
  levels = c("Donor", "DKD")
)
design <- model.matrix(~ group)
colnames(design) <- c("Intercept", "DKD_vs_Donor")
y <- DGEList(counts = counts)
keep <- filterByExpr(y, design = design)
y <- y[keep, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y)
v <- voom(y, design = design)
fit <- lmFit(v, design)
fit <- eBayes(fit, trend = TRUE, robust = TRUE)
tab <- topTable(
  fit, coef = "DKD_vs_Donor", number = Inf,
  adjust.method = "BH", sort.by = "P"
)
tab$ensembl <- rownames(tab)
write.csv(
  tab, file.path(outdir, "GSE273763_limma_voom_all_genes.csv"),
  row.names = FALSE
)

symbol_map <- fromJSON(
  file.path(outdir, "GSE273763_ensembl_map.json")
)
target_symbols <- names(symbol_map)
target_ensembl <- unlist(symbol_map)
idx <- match(target_ensembl, rownames(v$E))
valid <- !is.na(idx)
target_expr <- v$E[idx[valid], , drop = FALSE]
rownames(target_expr) <- target_symbols[valid]
write.csv(
  target_expr,
  file.path(outdir, "GSE273763_target_voom_expression.csv"),
  row.names = TRUE
)
write_json(
  list(
    samples = colnames(counts),
    groups = as.list(table(group)),
    genes_after_filter = nrow(y),
    target_genes_included = sum(valid),
    missing_target_genes = target_symbols[!valid],
    design = colnames(design),
    method = "TMM + limma-voom + lmFit + eBayes(trend=TRUE, robust=TRUE)"
  ),
  file.path(outdir, "GSE273763_processing_summary.json"),
  pretty = TRUE, auto_unbox = TRUE
)
cat("Processed GSE273763:", sum(valid), "target genes\n")
