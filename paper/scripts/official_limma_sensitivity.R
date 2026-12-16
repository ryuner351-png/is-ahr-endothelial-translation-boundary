suppressPackageStartupMessages({
  library(limma)
  library(jsonlite)
})

project <- "C:/Users/yunar/Desktop/1214/IS_endothelial_program"
outdir <- file.path(project, "results", "official_limma_sensitivity_v1")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

expr <- read.csv(
  file.path(project, "results", "gse34259_raw_agilent_v1",
            "GSE34259_raw_quantile_gene_expression.csv"),
  row.names = 1, check.names = FALSE
)
expr <- as.matrix(expr)
storage.mode(expr) <- "double"
is_group <- as.integer(grepl("^IS", colnames(expr), ignore.case = TRUE))
if (sum(is_group) != 7 || length(is_group) != 14) {
  stop("Unexpected sample membership in quantile gene-expression matrix")
}
group <- factor(ifelse(is_group == 1, "IS", "KCl"), levels = c("KCl", "IS"))
design <- model.matrix(~ group)
colnames(design) <- c("Intercept", "IS_vs_KCl")

fit <- lmFit(expr, design)
fit_primary <- eBayes(fit, trend = FALSE, robust = FALSE)
tab_primary <- topTable(
  fit_primary, coef = "IS_vs_KCl", number = Inf,
  adjust.method = "BH", sort.by = "P"
)
tab_primary$gene <- rownames(tab_primary)

fit_robust <- eBayes(fit, trend = TRUE, robust = TRUE)
tab_robust <- topTable(
  fit_robust, coef = "IS_vs_KCl", number = Inf,
  adjust.method = "BH", sort.by = "P"
)
tab_robust$gene <- rownames(tab_robust)

array_weights <- arrayWeights(expr, design)
fit_weighted <- lmFit(expr, design, weights = array_weights)
fit_weighted <- eBayes(fit_weighted, trend = TRUE, robust = TRUE)
tab_weighted <- topTable(
  fit_weighted, coef = "IS_vs_KCl", number = Inf,
  adjust.method = "BH", sort.by = "P"
)
tab_weighted$gene <- rownames(tab_weighted)

write.csv(
  tab_primary, file.path(outdir, "GSE34259_official_limma_primary.csv"),
  row.names = FALSE
)
write.csv(
  tab_robust, file.path(outdir, "GSE34259_official_limma_robust_trend.csv"),
  row.names = FALSE
)
write.csv(
  tab_weighted, file.path(outdir, "GSE34259_official_limma_array_weights.csv"),
  row.names = FALSE
)

inmoose <- read.csv(
  file.path(project, "results", "gse34259_raw_agilent_v1",
            "GSE34259_raw_primary_limma.csv"),
  check.names = FALSE
)
merged <- merge(
  inmoose[, c("gene", "log2FoldChange", "stat", "pvalue", "adj_pvalue")],
  tab_primary[, c("gene", "logFC", "t", "P.Value", "adj.P.Val")],
  by = "gene", all = FALSE
)

markers <- c(
  "CYP1A1", "CYP1B1", "AHRR", "TIPARP", "NQO1", "F3",
  "ICAM1", "SELE", "CCL2", "CXCL8", "IL6", "PTGS2"
)
marker_rows <- list()
for (g in markers) {
  p <- tab_primary[tab_primary$gene == g, , drop = FALSE]
  r <- tab_robust[tab_robust$gene == g, , drop = FALSE]
  w <- tab_weighted[tab_weighted$gene == g, , drop = FALSE]
  marker_rows[[g]] <- data.frame(
    gene = g,
    official_logFC = p$logFC,
    official_t = p$t,
    official_P = p$P.Value,
    official_BH = p$adj.P.Val,
    robust_logFC = r$logFC,
    robust_P = r$P.Value,
    weighted_logFC = w$logFC,
    weighted_P = w$P.Value
  )
}
marker_comparison <- do.call(rbind, marker_rows)
write.csv(
  marker_comparison,
  file.path(outdir, "GSE34259_official_limma_module_markers.csv"),
  row.names = FALSE
)

top100_inmoose <- inmoose$gene[order(inmoose$pvalue)][1:100]
top100_official <- tab_primary$gene[order(tab_primary$P.Value)][1:100]
top1000_inmoose <- inmoose$gene[order(inmoose$pvalue)][1:1000]
top1000_official <- tab_primary$gene[order(tab_primary$P.Value)][1:1000]

summary <- list(
  analysis_id = "GSE34259_official_R_limma_sensitivity_v1",
  limma_version = as.character(packageVersion("limma")),
  samples = colnames(expr),
  groups = as.list(table(group)),
  array_weights = setNames(as.list(as.numeric(array_weights)), colnames(expr)),
  inmoose_vs_official = list(
    n_genes = nrow(merged),
    pearson_logFC = cor(merged$log2FoldChange, merged$logFC),
    spearman_logFC = cor(
      merged$log2FoldChange, merged$logFC, method = "spearman"
    ),
    sign_concordance = mean(sign(merged$log2FoldChange) == sign(merged$logFC)),
    max_abs_logFC_difference = max(abs(merged$log2FoldChange - merged$logFC)),
    top100_overlap = length(intersect(top100_inmoose, top100_official)) / 100,
    top1000_overlap = length(
      intersect(top1000_inmoose, top1000_official)
    ) / 1000
  ),
  module_markers = marker_comparison,
  interpretation = paste(
    "Technical sensitivity only; official limma was run on the locked",
    "quantile-normalized gene matrix and cannot replace the frozen primary."
  )
)
write_json(
  summary, file.path(outdir, "official_limma_sensitivity_summary.json"),
  pretty = TRUE, auto_unbox = TRUE, digits = 16
)
cat(jsonlite::toJSON(summary$inmoose_vs_official, pretty = TRUE, auto_unbox = TRUE))
