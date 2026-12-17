task_lib <- Sys.getenv("R_TASK_LIBS")
if (nzchar(task_lib)) {
  .libPaths(c(task_lib, .libPaths()))
}

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
})

project <- "C:/Users/yunar/Desktop/1214/IS_endothelial_program"
outdir <- file.path(project, "paper", "figures")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

theme_pub <- theme_classic(base_family = "Times New Roman", base_size = 10) +
  theme(
    text = element_text(colour = "black"),
    axis.text = element_text(colour = "black"),
    axis.title = element_text(colour = "black"),
    plot.title = element_text(face = "bold", colour = "black", size = 11),
    plot.tag = element_text(face = "bold", colour = "black", size = 12),
    legend.text = element_text(colour = "black"),
    legend.title = element_text(colour = "black", face = "bold"),
    strip.text = element_text(colour = "black", face = "bold"),
    panel.grid = element_blank()
  )

# Figure 1: technical roadmap
boxes <- data.frame(
  xmin = c(1, 5, 1, 5, 1, 5, 2.2, 1),
  xmax = c(4, 8, 4, 8, 4, 8, 7.0, 8),
  ymin = c(8.7, 8.7, 6.3, 6.3, 3.8, 3.8, 1.8, 0.2),
  ymax = c(9.8, 9.8, 7.6, 7.6, 5.2, 5.2, 3.0, 1.2),
  label = c(
    "GSE34259 raw Agilent scans\n7 IS vs 7 KCl HUVEC",
    "Gate 1: perturbation-only freeze\nM0 AHR core | M1 activation",
    "Heart-failure arm\nGSE116250 + GSE57338",
    "Kidney arm\nGSE195460 endothelial snRNA",
    "Gate 2: original positive hypothesis failed\nGSE55296 + GSE161472 post-development validation\nspecificity and direction failed",
    "Independent kidney contexts\nGSE209781 endothelium + GSE273763 bulk",
    "External human endothelial checks\nAHR ligands | NFKB1 | HIF1A | ARNT",
    "Translational boundary\ncontext-dependent submodule structure"
  ),
  fill = c("#D9E8F5", "#D9E8F5", "#E2EED8", "#E9E1F4", "#F5DFDD", "#E9E1F4", "#F3E5D8", "#DDECEF")
)
arrows <- data.frame(
  x = c(4.0, 6.5, 6.5, 2.5, 6.5, 2.5, 6.5, 4.6, 4.6),
  y = c(9.25, 8.7, 8.7, 6.3, 6.3, 3.8, 3.8, 1.8, 1.8),
  xend = c(5.0, 2.5, 6.5, 2.5, 6.5, 3.4, 5.8, 4.6, 4.6),
  yend = c(9.25, 7.6, 7.6, 5.2, 5.2, 3.0, 3.0, 1.2, 1.2)
)
p1 <- ggplot() +
  geom_rect(data = boxes, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill), colour = "black", linewidth = 0.45) +
  geom_text(data = boxes, aes(x = (xmin + xmax) / 2, y = (ymin + ymax) / 2, label = label), family = "Times New Roman", colour = "black", size = 3.1, lineheight = 0.95) +
  geom_segment(data = arrows, aes(x = x, y = y, xend = xend, yend = yend), arrow = arrow(length = unit(0.12, "inches")), colour = "black", linewidth = 0.45) +
  scale_fill_identity() +
  coord_cartesian(xlim = c(0.5, 8.5), ylim = c(0.0, 10.1), clip = "off") +
  labs(title = "Protocol-locked analytical workflow and translational boundaries") +
  theme_void(base_family = "Times New Roman") +
  theme(plot.title = element_text(face = "bold", colour = "black", size = 13, hjust = 0.5))
ggsave(file.path(outdir, "Figure1_study_flow_R.png"), p1, width = 9.0, height = 7.4, dpi = 300, bg = "white")

# Figure 2: perturbation evidence
markers <- read.csv(file.path(project, "results", "gse34259_raw_agilent_v1", "GSE34259_canonical_marker_results.csv"), check.names = FALSE)
markers <- subset(markers, present == "True" & module %in% c("AHR_core", "endothelial_activation"))
markers <- subset(
  markers,
  (module == "AHR_core" & gene %in% c("CYP1A1", "CYP1B1", "AHRR", "TIPARP", "NQO1", "F3")) |
    (module == "endothelial_activation" & gene %in% c("ICAM1", "SELE", "CCL2", "CXCL8", "IL6", "PTGS2"))
)
markers$module_label <- ifelse(markers$module == "AHR_core", "M0 AHR core", "M1 activation")
markers <- markers[order(markers$module_label, markers$log2FC), ]
markers$gene <- factor(markers$gene, levels = unique(markers$gene))
p2a <- ggplot(markers, aes(x = log2FC, y = gene, fill = module_label)) +
  geom_col(width = 0.65, colour = "black", linewidth = 0.25) +
  geom_vline(xintercept = 0, colour = "black", linewidth = 0.4) +
  geom_vline(xintercept = 0.5, linetype = 2, colour = "black", linewidth = 0.35) +
  scale_fill_manual(values = c("M0 AHR core" = "#5C84B2", "M1 activation" = "#D58A84")) +
  labs(x = expression(IS~vs~KCl~log[2]~fold~change), y = NULL, fill = "Frozen module", title = "Primary perturbation effect") +
  theme_pub + theme(legend.position = "bottom", axis.text.y = element_text(face = "italic"))
p2b <- ggplot(markers, aes(x = log2FC, y = no_quantile_log2FC, shape = module_label, fill = module_label)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, linewidth = 0.35) +
  geom_point(size = 2.8, colour = "black", stroke = 0.5) +
  geom_label_repel(
    aes(label = gene),
    family = "Times New Roman",
    fontface = "italic",
    size = 2.4,
    colour = "black",
    fill = "white",
    label.size = 0.12,
    label.padding = 0.1,
    box.padding = 0.75,
    point.padding = 0.35,
    force = 10,
    min.segment.length = 0,
    max.overlaps = Inf,
    max.time = 5,
    max.iter = 10000,
    seed = 20261216
  ) +
  scale_shape_manual(values = c("M0 AHR core" = 21, "M1 activation" = 22), guide = "none") +
  scale_fill_manual(values = c("M0 AHR core" = "#5C84B2", "M1 activation" = "#D58A84"), name = "Frozen module") +
  labs(x = "Quantile-normalized log2FC", y = "No-quantile sensitivity log2FC", fill = "Frozen module", title = "Technical sensitivity") +
  guides(fill = guide_legend(override.aes = list(shape = c(21, 22), fill = c("#5C84B2", "#D58A84"), colour = "black"))) +
  theme_pub + theme(legend.position = "bottom")
p2 <- (p2a | p2b) + plot_annotation(tag_levels = "A")
ggsave(file.path(outdir, "Figure2_perturbation_modules_R.png"), p2, width = 9.6, height = 5.6, dpi = 300, bg = "white")

# Figure 3: heart development and validation
dev_all <- read.csv(file.path(project, "results", "m0_development_bulk_v1", "development_effect_sizes_v1.csv"), check.names = FALSE)
dev <- dev_all
dev <- subset(dev, contrast == "HF_vs_NF" & outcome %in% c("M0_AHR_core", "M1_endothelial_activation"))
dev$module <- ifelse(dev$outcome == "M0_AHR_core", "M0 AHR", "M1 activation")
dev$cohort2 <- dev$cohort
parse_ci <- function(x) {
  parts <- strsplit(gsub("\\[|\\]", "", as.character(x)), ",", fixed = TRUE)
  matrix(as.numeric(unlist(parts)), ncol = 2, byrow = TRUE)
}
dev_ci <- parse_ci(dev$cohen_d_ci95)
dev$ci_low <- dev_ci[, 1]
dev$ci_high <- dev_ci[, 2]
dev$y_base <- ifelse(dev$cohort == "GSE57338", 2, 1)
dev$y_pos <- dev$y_base + ifelse(dev$module == "M0 AHR", -0.12, 0.12)
p3a <- ggplot(dev, aes(x = cohen_d, y = y_pos, shape = module)) +
  geom_vline(xintercept = 0, colour = "black", linewidth = 0.4) +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), orientation = "y", width = 0.12, colour = "black", linewidth = 0.45) +
  geom_point(size = 3.0, colour = "black", fill = "white", stroke = 0.9) +
  scale_shape_manual(values = c("M0 AHR" = 21, "M1 activation" = 22)) +
  scale_x_continuous(limits = c(-1.2, 1.2), breaks = c(-1, -0.5, 0, 0.5, 1)) +
  scale_y_continuous(breaks = c(1, 2), labels = c("GSE116250", "GSE57338")) +
  labs(x = "Cohen's d (HF minus NF)", y = NULL, shape = "Module", title = "Development cohorts") +
  theme_pub + theme(legend.position = "bottom")

val <- read.csv(file.path(project, "results", "dcm_ahr_suppression_validation_v1", "validation_effect_sizes_v1.csv"), check.names = FALSE)
val_m0 <- subset(val, outcome == "M0_AHR_core" & as.character(estimable) == "True")
heat <- subset(
  dev_all,
  outcome == "M0_AHR_core" &
    cohort %in% c("GSE116250", "GSE57338") &
    contrast %in% c("DCM_vs_NF", "ICM_vs_NF")
)[, c("cohort", "contrast", "cohen_d")]
heat_corrected <- read.csv(
  file.path(project, "results", "gse116250_subtype_correction_v1", "GSE116250_subtype_effects_v1.csv"),
  check.names = FALSE
)[, c("cohort", "contrast", "cohen_d")]
heat <- rbind(heat, heat_corrected)
heat$label <- paste(
  heat$cohort,
  ifelse(heat$contrast == "DCM_vs_NF", "DCM vs NF", "ICM vs NF")
)
heat$d <- heat$cohen_d
val_labels <- c(
  DCM_vs_Control = "GSE55296 DCM vs control",
  ICM_vs_Control = "GSE55296 ICM vs control",
  DCM_vs_ICM = "GSE55296 DCM vs ICM",
  HFrEF_vs_NF = "GSE161472 HFrEF vs NF"
)
heat2 <- data.frame(
  label = unname(val_labels[val_m0$contrast]),
  d = val_m0$cohen_d
)
heat_all <- rbind(heat[, c("label", "d")], heat2)
heat_order <- c(
  "GSE57338 DCM vs NF",
  "GSE57338 ICM vs NF",
  "GSE116250 DCM vs NF",
  "GSE116250 ICM vs NF",
  "GSE55296 DCM vs control",
  "GSE55296 ICM vs control",
  "GSE55296 DCM vs ICM",
  "GSE161472 HFrEF vs NF"
)
heat_all$label <- factor(heat_all$label, levels = rev(heat_order))
heat_all$text_colour <- ifelse(heat_all$d > 0.7, "black", ifelse(heat_all$d < -1.2, "white", "black"))
p3b <- ggplot(heat_all, aes(x = "M0 AHR core", y = label, fill = d)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.2f", d), colour = text_colour), family = "Times New Roman", size = 3.0) +
  scale_colour_identity() +
  scale_fill_gradient2(low = "#315B8A", mid = "white", high = "#B24A45", midpoint = 0, limits = c(-2, 1)) +
  labs(x = NULL, y = NULL, fill = "Cohen's d", title = "Effect-direction map") +
  theme_pub + theme(axis.text.x = element_text(angle = 0, hjust = 0.5))
p3 <- (p3a | p3b) + plot_layout(widths = c(0.9, 1.4)) + plot_annotation(tag_levels = "A")
ggsave(file.path(outdir, "Figure3_heart_effects_R.png"), p3, width = 9.2, height = 4.9, dpi = 300, bg = "white")

# Figure 4: kidney submodule decoupling and context
sn <- read.csv(file.path(project, "results", "module_decoupling_v1", "snrna_component_effects_v1.csv"), check.names = FALSE)
endo <- subset(sn, lineage == "Endothelial" & outcome %in% c("A_AHR_core", "A_endothelial_activation", "A_metabolic_ER_stress_reprogramming", "Module_A", "generic_inflammation", "generic_ECM_EMT", "endothelial_content_proxy"))
map <- c(
  A_AHR_core = "AHR core", A_endothelial_activation = "Activation",
  A_metabolic_ER_stress_reprogramming = "Metabolic/ER", Module_A = "Composite",
  generic_inflammation = "Generic inflammation", generic_ECM_EMT = "Generic ECM/EMT",
  endothelial_content_proxy = "Endothelial content proxy"
)
endo$label <- unname(map[endo$outcome])
endo$label <- factor(endo$label, levels = tail(endo$label[order(endo$cohen_d)], 7))
endo_ci <- parse_ci(endo$cohen_d_ci95)
endo$ci_low <- endo_ci[, 1]
endo$ci_high <- endo_ci[, 2]
p4a <- ggplot(endo, aes(x = cohen_d, y = label)) +
  geom_vline(xintercept = 0, colour = "black", linewidth = 0.4) +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), orientation = "y", width = 0.18, colour = "black", linewidth = 0.45) +
  geom_point(size = 3.0, shape = 21, fill = "black", colour = "black") +
  labs(x = "Cohen's d (DKD minus control)", y = NULL, title = "Endothelial donor pseudobulk") +
  theme_pub

comp <- subset(sn, outcome %in% c("A_AHR_core", "A_endothelial_activation", "A_metabolic_ER_stress_reprogramming", "Module_A") & lineage %in% c("Endothelial", "Fibroblast/stromal", "RTEC/PCT"))
comp$module <- unname(map[comp$outcome])
comp$text_colour <- ifelse(comp$cohen_d < -1.75, "white", "black")
p4b <- ggplot(comp, aes(x = module, y = lineage, fill = cohen_d)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.2f", cohen_d), colour = text_colour), family = "Times New Roman", size = 2.9) +
  scale_colour_identity() +
  scale_fill_gradient2(low = "#315B8A", mid = "white", high = "#B24A45", midpoint = 0) +
  labs(x = NULL, y = NULL, fill = "Cohen's d", title = "Cell-compartment profile") +
  theme_pub + theme(axis.text.x = element_text(angle = 35, hjust = 1))

bulk <- read.csv(file.path(project, "results", "module_decoupling_v1", "bulk_effect_sizes_v1.csv"), check.names = FALSE)
keep <- c(
  GSE30528_glomerulus_GPL571 = "GSE30528 glomerulus (GPL571)",
  GSE104948_glomerulus_GPL22945 = "GSE104948 glomerulus (GPL22945)",
  GSE104948_glomerulus_GPL24120 = "GSE104948 glomerulus (GPL24120)",
  GSE104954_tubule_GPL22945 = "GSE104954 tubule (GPL22945)",
  GSE104954_tubule_GPL24120 = "GSE104954 tubule (GPL24120)",
  GSE142025_whole_kidney = "GSE142025 whole kidney"
)
bb <- subset(bulk, context_id %in% names(keep) & case_label %in% c("DKD", "Advanced_DKD") & outcome %in% c("AHR_core", "endothelial_activation", "metabolic_ER_stress_reprogramming"))
bb$context <- unname(keep[bb$context_id])
bb$module <- c(AHR_core = "AHR", endothelial_activation = "ACT", metabolic_ER_stress_reprogramming = "MET")[bb$outcome]
indep <- read.csv(file.path(project, "results", "GSE273763_independent_bulk_v1", "GSE273763_module_effects.csv"), check.names = FALSE)
indep <- subset(indep, module %in% c("M0_AHR_core", "M1_endothelial_activation", "metabolic_ER_stress_reprogramming"))
indep_row <- data.frame(
  context = "GSE273763 independent bulk",
  module = c("AHR", "ACT", "MET")[match(indep$module, c("M0_AHR_core", "M1_endothelial_activation", "metabolic_ER_stress_reprogramming"))],
  cohen_d = indep$cohen_d
)
bb <- rbind(bb[, c("context", "module", "cohen_d")], indep_row)
bb$text_colour <- ifelse(bb$cohen_d < -1.2, "white", "black")
context_order <- c(
  "GSE30528 glomerulus (GPL571)",
  "GSE104948 glomerulus (GPL22945)",
  "GSE104948 glomerulus (GPL24120)",
  "GSE104954 tubule (GPL22945)",
  "GSE104954 tubule (GPL24120)",
  "GSE142025 whole kidney",
  "GSE273763 independent bulk"
)
bb$context <- factor(bb$context, levels = rev(context_order))
p4c <- ggplot(bb, aes(x = module, y = context, fill = cohen_d)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.2f", cohen_d), colour = text_colour), family = "Times New Roman", size = 2.9) +
  scale_colour_identity() +
  scale_fill_gradient2(low = "#315B8A", mid = "white", high = "#B24A45", midpoint = 0, limits = c(-2.2, 2.2), oob = scales::squish) +
  labs(x = NULL, y = NULL, fill = "Cohen's d", title = "External kidney tissue contexts") +
  theme_pub

rep4 <- read.csv(file.path(project, "results", "GSE209781_independent_replication_v1", "donor_endothelial_module_effects_v1.csv"), check.names = FALSE)
rep4 <- subset(rep4, module %in% c("M0_AHR_core", "M1_endothelial_activation", "paired_decoupling_activation_minus_AHR"))
rep4$label <- c(
  M0_AHR_core = "AHR core",
  M1_endothelial_activation = "Activation",
  paired_decoupling_activation_minus_AHR = "Activation - AHR"
)[rep4$module]
rep4$label <- factor(rep4$label, levels = c("Activation - AHR", "Activation", "AHR core"))
p4d <- ggplot(rep4, aes(x = mean_difference_dkd_minus_control, y = label, fill = hedges_g)) +
  geom_col(width = 0.58, colour = "black", linewidth = 0.25) +
  geom_errorbar(aes(xmin = welch_ci95_low, xmax = welch_ci95_high), orientation = "y", width = 0.16, colour = "black", linewidth = 0.55) +
  geom_vline(xintercept = 0, colour = "black", linewidth = 0.4) +
  geom_text(aes(x = 3.35, label = sprintf("g=%.2f", hedges_g)), family = "Times New Roman", size = 2.7) +
  scale_fill_gradient2(low = "#315B8A", mid = "white", high = "#B24A45", midpoint = 0, limits = c(-0.2, 0.9)) +
  scale_x_continuous(limits = c(-1.9, 3.9), breaks = c(-1.5, -1, 0, 1, 2, 3)) +
  labs(
    x = "Mean difference (DKD minus control; Welch 95% CI)",
    y = NULL,
    title = "GSE209781 independent endothelial replication (3 vs 3)"
  ) +
  theme_pub + theme(legend.position = "none")

p4 <- ((p4a | (p4b / p4c)) / p4d) +
  plot_layout(widths = c(1, 1.25), heights = c(2.4, 1)) +
  plot_annotation(tag_levels = "A")
ggsave(file.path(outdir, "Figure4_kidney_submodules_R.png"), p4, width = 9.4, height = 7.4, dpi = 300, bg = "white")

# Figure 5: external human endothelial candidate-node checks
ahr <- read.csv(file.path(project, "results", "human_endothelial_ahr_validation_v1", "AHR_ligand_module_effects.csv"), check.names = FALSE)
ahr <- subset(ahr, module %in% c("M0_AHR_core", "M1_endothelial_activation"))
ahr$module_label <- ifelse(ahr$module == "M0_AHR_core", "M0 AHR", "M1 activation")
ahr$cohort_label <- ifelse(ahr$cohort == "GSE250196", "ITE", "FICZ")
ahr$label <- paste(ahr$cohort_label, ahr$module_label, sep = " | ")
p5a <- ggplot(ahr, aes(x = cohen_d, y = label, fill = module_label)) +
  geom_col(width = 0.62, colour = "black", linewidth = 0.25) +
  geom_vline(xintercept = 0, colour = "black", linewidth = 0.4) +
  scale_fill_manual(values = c("M0 AHR" = "#5C84B2", "M1 activation" = "#D58A84")) +
  labs(x = "Cohen's d (ligand minus DMSO)", y = NULL, fill = "Module", title = "Human HUVEC AHR ligands") +
  theme_pub + theme(legend.position = "bottom")

nf <- read.csv(file.path(project, "results", "NFKB1_siRNA_panel_v1", "candidate_node_panel_effects.csv"), check.names = FALSE)
nf <- subset(nf, perturbation == "NFKB1_KD")
nf$module_label <- c(
  M0_AHR_core = "M0 (AHR core)",
  M1_endothelial_activation = "M1 (endothelial activation)",
  generic_inflammation = "Generic inflammation",
  generic_ECM_EMT = "Generic ECM/EMT",
  endothelial_content_proxy = "Endothelial content proxy"
)[nf$module]
nf$module <- factor(nf$module, levels = nf$module[order(nf$percentile)])
p5b <- ggplot(nf, aes(x = percentile, y = module_label)) +
  geom_vline(xintercept = 5, linetype = 2, colour = "black", linewidth = 0.4) +
  geom_segment(aes(x = 0, xend = percentile, y = module_label, yend = module_label), colour = "grey45", linewidth = 0.8) +
  geom_point(size = 3.0, shape = 21, fill = "black", colour = "black") +
  labs(x = "Percentile among random siRNA background", y = NULL, title = "NFKB1 knockdown") +
  theme_pub

hif <- read.csv(file.path(project, "results", "human_endothelial_ahr_validation_v1", "HIF1A_external_check", "HIF1A_shRNA_module_direction.csv"), check.names = FALSE)
hif <- subset(hif, module %in% c("M0_AHR_core", "M1_endothelial_activation"))
hif$module_label <- ifelse(hif$module == "M0_AHR_core", "M0 AHR", "M1 activation")
hif$context <- factor(hif$context, levels = c("normoxia", "hypoxia"))
p5c <- ggplot(hif, aes(x = context, y = delta_shHIF_minus_NS, fill = module_label)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.65, colour = "black", linewidth = 0.25) +
  geom_hline(yintercept = 0, colour = "black", linewidth = 0.4) +
  scale_fill_manual(values = c("M0 AHR" = "#5C84B2", "M1 activation" = "#D58A84")) +
  labs(x = NULL, y = "shHIF1A minus control (z)", fill = "Module", title = "HIF1A shRNA (single replicate)") +
  theme_pub + theme(legend.position = "bottom")

decision <- data.frame(
  node = factor(c("AHR", "NFKB1", "HIF1A", "ARNT"), levels = rev(c("AHR", "NFKB1", "HIF1A", "ARNT"))),
  evidence = c("M0 up; M1 up", "M1 high", "M1 up", "Targeted qPCR/IF only"),
  status = factor(c("Stopped", "Stopped", "Deprioritized", "Provisional"), levels = c("Stopped", "Deprioritized", "Provisional")),
  fill = c("#C95A57", "#C95A57", "#E2A65B", "#8CA6C4")
)
p5d <- ggplot(decision, aes(x = "Evidence status", y = node, fill = fill)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = paste(status, evidence, sep = "\n")), family = "Times New Roman", colour = "black", size = 2.8, lineheight = 0.95) +
  scale_fill_identity() +
  labs(x = NULL, y = NULL, title = "Candidate decision") +
  theme_pub +
  theme(
    axis.line.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.x = element_blank()
  )

p5 <- ((p5a | p5b) / (p5c | p5d)) + plot_layout(heights = c(1, 1)) + plot_annotation(tag_levels = "A")
ggsave(file.path(outdir, "Figure5_candidate_node_validation_R.png"), p5, width = 10.0, height = 7.0, dpi = 300, bg = "white")
