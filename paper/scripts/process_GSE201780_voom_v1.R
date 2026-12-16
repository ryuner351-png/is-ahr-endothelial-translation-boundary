suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(jsonlite)
})

project <- "C:/Users/yunar/Desktop/1214/IS_endothelial_program"
outdir <- file.path(project, "results", "human_endothelial_ahr_validation_v1")

counts <- read.csv(
  file.path(project, "data", "raw", "GSE201780", "GSE201780_Counts.csv.gz"),
  row.names = 1, check.names = FALSE
)
counts <- as.matrix(counts)
storage.mode(counts) <- "double"

symbol_map <- fromJSON(file.path(outdir, "ensembl_symbol_map.json"))
ensembl_to_symbol <- setNames(names(symbol_map), unlist(symbol_map))
sample_names <- colnames(counts)
measure <- factor(
  ifelse(grepl("^FICZ", sample_names), "FICZ", "DMSO"),
  levels = c("DMSO", "FICZ")
)
design <- model.matrix(~ measure)
colnames(design) <- c("Intercept", "FICZ_vs_DMSO")

y <- DGEList(counts = counts)
keep <- filterByExpr(y, design = design)
y <- y[keep, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y)
v <- voom(y, design = design)
fit <- lmFit(v, design)
fit <- eBayes(fit, trend = TRUE, robust = TRUE)
tab <- topTable(
  fit, coef = "FICZ_vs_DMSO", number = Inf,
  adjust.method = "BH", sort.by = "P"
)
tab$ensembl <- rownames(tab)
tab$symbol <- unname(ensembl_to_symbol[tab$ensembl])
write.csv(
  tab, file.path(outdir, "GSE201780_limma_voom_all_genes.csv"),
  row.names = FALSE
)

target_symbols <- names(symbol_map)
target_ensembl <- unlist(symbol_map)
target_idx <- match(target_ensembl, rownames(v$E))
valid <- !is.na(target_idx)
target_expression <- v$E[target_idx[valid], , drop = FALSE]
rownames(target_expression) <- target_symbols[valid]
write.csv(
  target_expression,
  file.path(outdir, "GSE201780_target_voom_expression.csv"),
  row.names = TRUE
)
write_json(
  list(
    samples = sample_names,
    groups = as.list(table(measure)),
    genes_after_filter = nrow(y),
    target_genes_in_voom = sum(valid),
    missing_target_genes = target_symbols[!valid],
    method = "TMM + limma-voom + lmFit + eBayes(trend=TRUE, robust=TRUE)"
  ),
  file.path(outdir, "GSE201780_processing_summary.json"),
  pretty = TRUE, auto_unbox = TRUE
)
cat("GSE201780 processed:", sum(valid), "target genes\n")
