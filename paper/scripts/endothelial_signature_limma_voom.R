suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(jsonlite)
})

project <- "C:/Users/yunar/Desktop/1214/IS_endothelial_program"
outdir <- file.path(project, "results", "virtual_perturbation_v1")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

infile <- file.path(outdir, "endothelial_pseudobulk_counts.csv.gz")
df <- read.csv(infile, check.names = FALSE)
donors <- df[[1]]
cov <- df[, c("disease", "age", "sex_male"), drop = FALSE]
counts <- t(as.matrix(df[, -(1:4), drop = FALSE]))
storage.mode(counts) <- "double"
colnames(counts) <- donors

# aggregate duplicate official symbols by sum
symbols <- rownames(counts)
keep_symbol <- !is.na(symbols) & symbols != "" & !grepl("^ENSG", symbols)
counts <- counts[keep_symbol, , drop = FALSE]
symbols <- symbols[keep_symbol]
if (anyDuplicated(symbols)) {
  counts <- rowsum(counts, group = symbols, reorder = TRUE)
  symbols <- rownames(counts)
}

design <- model.matrix(
  ~ disease + age + sex_male,
  data = cov
)
y <- DGEList(counts = counts)
keep <- filterByExpr(y, design = design)
y <- y[keep, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y)
v <- voom(y, design = design)
fit <- lmFit(v, design)
fit <- eBayes(fit, trend = TRUE, robust = TRUE)
tab <- topTable(
  fit, coef = "disease", number = Inf,
  adjust.method = "BH", sort.by = "P"
)
tab$gene <- rownames(tab)
write.csv(
  tab, file.path(outdir, "endothelial_DKD_limma_voom_all_genes.csv"),
  row.names = FALSE
)

eligible <- tab[
  abs(tab$logFC) >= 0.25 & tab$P.Value < 0.05,
  ,
  drop = FALSE
]
eligible <- eligible[order(-abs(eligible$t)), , drop = FALSE]
up <- eligible[eligible$logFC > 0, , drop = FALSE]
down <- eligible[eligible$logFC < 0, , drop = FALSE]
up <- head(up[order(-up$t), , drop = FALSE], 150)
down <- head(down[order(down$t), , drop = FALSE], 150)
writeLines(up$gene, file.path(outdir, "DKD_endothelial_up_top150.txt"))
writeLines(down$gene, file.path(outdir, "DKD_endothelial_down_top150.txt"))
write.csv(
  up, file.path(outdir, "DKD_endothelial_up_selected.csv"), row.names = FALSE
)
write.csv(
  down, file.path(outdir, "DKD_endothelial_down_selected.csv"), row.names = FALSE
)
summary <- list(
  method = "donor-level limma-voom with disease + age + sex",
  donors = ncol(counts),
  genes_after_filter = nrow(y),
  nominal_eligible = nrow(eligible),
  selected_up = nrow(up),
  selected_down = nrow(down),
  selection_rule = "abs(logFC)>=0.25, P<0.05, top 150 per direction by |moderated t|",
  fdr_bh_significant = sum(tab$adj.P.Val < 0.05),
  design = colnames(design)
)
write_json(
  summary, file.path(outdir, "endothelial_signature_summary.json"),
  pretty = TRUE, auto_unbox = TRUE, digits = 16
)
cat(toJSON(summary, pretty = TRUE, auto_unbox = TRUE))
