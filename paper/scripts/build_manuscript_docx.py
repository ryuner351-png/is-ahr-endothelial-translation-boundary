#!/usr/bin/env python3
"""Build the formatted Word manuscript and supporting submission documents."""

from __future__ import annotations

import re
import ast
from pathlib import Path

import pandas as pd
from docx import Document
from docx.enum.section import WD_SECTION
from docx.enum.table import WD_CELL_VERTICAL_ALIGNMENT, WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Inches, Pt


PROJECT = Path(r"C:\Users\yunar\Desktop\1214\IS_endothelial_program")
WORKDIR = Path(r"C:\Users\yunar\Desktop\1214")
FIG = PROJECT / "paper/figures"
REFS = PROJECT / "paper/references_formatted.txt"
OUTDIR = PROJECT / "paper/outputs"
OUTDIR.mkdir(parents=True, exist_ok=True)

MANUSCRIPT = WORKDIR / "IS_AhR_endothelial_translation_manuscript_word.docx"
SUPPLEMENT = WORKDIR / "IS_AhR_endothelial_translation_supplement.docx"
COVER = WORKDIR / "IS_AhR_endothelial_translation_cover_letter.docx"


def set_cell_font(cell, size=8.5, bold=False):
    for p in cell.paragraphs:
        p.paragraph_format.space_after = Pt(0)
        p.paragraph_format.line_spacing = 1
        for run in p.runs:
            run.font.name = "Times New Roman"
            run._element.rPr.rFonts.set(qn("w:eastAsia"), "Times New Roman")
            run.font.size = Pt(size)
            run.bold = bold


def configure_style(style, size, bold=False, italic=False, align=WD_ALIGN_PARAGRAPH.JUSTIFY,
                    before=None, after=6, line=1.5, left_indent=None, first_line=None):
    style.font.name = "Times New Roman"
    style.font.size = Pt(size)
    style.font.bold = bold
    style.font.italic = italic
    style.font.color.rgb = None
    rpr = style.element.get_or_add_rPr()
    rfonts = rpr.find(qn("w:rFonts"))
    if rfonts is None:
        rfonts = OxmlElement("w:rFonts")
        rpr.append(rfonts)
    for attr in ["ascii", "hAnsi", "eastAsia", "cs"]:
        rfonts.set(qn(f"w:{attr}"), "Times New Roman")
    pf = style.paragraph_format
    pf.alignment = align
    if before is not None:
        pf.space_before = Pt(before)
    pf.space_after = Pt(after)
    pf.line_spacing = line
    if left_indent is not None:
        pf.left_indent = Inches(left_indent)
    if first_line is not None:
        pf.first_line_indent = Inches(first_line)


def setup_document():
    doc = Document()
    sec = doc.sections[0]
    sec.page_width = Inches(8.5)
    sec.page_height = Inches(11)
    sec.left_margin = sec.right_margin = Inches(1)
    sec.top_margin = sec.bottom_margin = Inches(1)
    sec.header_distance = Inches(0.5)
    sec.footer_distance = Inches(0.5)
    styles = doc.styles
    spec = {
        "Normal": dict(size=12, align=WD_ALIGN_PARAGRAPH.JUSTIFY, after=6, line=1.5),
        "Title": dict(size=18, bold=True, align=WD_ALIGN_PARAGRAPH.CENTER, after=12, line=1.5),
        "Author": dict(size=12, align=WD_ALIGN_PARAGRAPH.CENTER, after=12, line=1.5),
        "Abstract Title": dict(size=14, bold=True, align=WD_ALIGN_PARAGRAPH.LEFT, before=6, after=6, line=1.5),
        "Abstract": dict(size=12, align=WD_ALIGN_PARAGRAPH.JUSTIFY, after=4, line=1.5),
        "Keywords": dict(size=12, align=WD_ALIGN_PARAGRAPH.LEFT, before=4, after=10, line=1.5),
        "Heading 1": dict(size=14, bold=True, align=WD_ALIGN_PARAGRAPH.LEFT, before=12, after=6, line=1.5),
        "Heading 2": dict(size=12, bold=True, align=WD_ALIGN_PARAGRAPH.LEFT, before=10, after=4, line=1.5),
        "Body Text": dict(size=12, align=WD_ALIGN_PARAGRAPH.JUSTIFY, after=6, line=1.5),
        "Image Caption": dict(size=10, align=WD_ALIGN_PARAGRAPH.JUSTIFY, before=4, after=8, line=1.25),
        "Table Caption": dict(size=11, bold=True, align=WD_ALIGN_PARAGRAPH.CENTER, before=6, after=6, line=1.5),
        "Table Note": dict(size=10, align=WD_ALIGN_PARAGRAPH.JUSTIFY, after=6, line=1.0),
        "References Title": dict(size=14, bold=True, align=WD_ALIGN_PARAGRAPH.LEFT, before=12, after=6, line=1.5),
        "Bibliography": dict(size=10, align=WD_ALIGN_PARAGRAPH.LEFT, after=3, line=1.25, left_indent=0.5, first_line=-0.5),
    }
    # Create style helpers without relying on an external template.
    aliases = {
        "Author": "Author",
        "Abstract Title": "Abstract Title",
        "Abstract": "Abstract",
        "Keywords": "Keywords",
        "Image Caption": "Image Caption",
        "Table Caption": "Table Caption",
        "Table Note": "Table Note",
        "References Title": "References Title",
        "Bibliography": "Bibliography",
    }
    from docx.enum.style import WD_STYLE_TYPE

    for name, kwargs in spec.items():
        if name in [s.name for s in styles]:
            st = styles[name]
        else:
            st = styles.add_style(name, WD_STYLE_TYPE.PARAGRAPH)
            if name in {"Author", "Abstract Title", "Abstract", "Keywords", "Image Caption",
                        "Table Caption", "Table Note", "References Title", "Bibliography"}:
                try:
                    st.base_style = styles["Normal"]
                except Exception:
                    pass
        configure_style(st, **kwargs)
    return doc


def add_paragraph(doc, text, style="Body Text", bold_prefix=None):
    p = doc.add_paragraph(style=style)
    if bold_prefix and text.startswith(bold_prefix):
        p.add_run(bold_prefix).bold = True
        p.add_run(text[len(bold_prefix):])
    else:
        p.add_run(text)
    return p


def add_heading(doc, text, level=1):
    return doc.add_paragraph(text, style="Heading 1" if level == 1 else "Heading 2")


def add_figure(doc, png, caption, interpretation, width=6.4):
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_after = Pt(0)
    p.add_run().add_picture(str(png), width=Inches(width))
    cp = doc.add_paragraph(style="Image Caption")
    cp.add_run(caption.split(".", 1)[0] + ".").bold = True
    cp.add_run(caption.split(".", 1)[1])
    ip = doc.add_paragraph(style="Table Note")
    ip.add_run("Interpretation: ").bold = True
    ip.add_run(interpretation)


def set_table_three_line(table):
    tbl = table._tbl
    tblPr = tbl.tblPr
    old = tblPr.find(qn("w:tblBorders"))
    if old is not None:
        tblPr.remove(old)
    borders = OxmlElement("w:tblBorders")
    for edge, val, sz in [
        ("top", "single", "12"),
        ("bottom", "single", "12"),
        ("left", "nil", "0"),
        ("right", "nil", "0"),
        ("insideH", "nil", "0"),
        ("insideV", "nil", "0"),
    ]:
        el = OxmlElement(f"w:{edge}")
        el.set(qn("w:val"), val)
        el.set(qn("w:sz"), sz)
        el.set(qn("w:space"), "0")
        el.set(qn("w:color"), "000000")
        borders.append(el)
    tblPr.append(borders)
    # Header bottom line.
    for cell in table.rows[0].cells:
        tcPr = cell._tc.get_or_add_tcPr()
        tcBorders = tcPr.find(qn("w:tcBorders"))
        if tcBorders is None:
            tcBorders = OxmlElement("w:tcBorders")
            tcPr.append(tcBorders)
        bottom = OxmlElement("w:bottom")
        bottom.set(qn("w:val"), "single")
        bottom.set(qn("w:sz"), "8")
        bottom.set(qn("w:space"), "0")
        bottom.set(qn("w:color"), "000000")
        tcBorders.append(bottom)


def add_table(doc, caption, headers, rows, interpretation, widths=None, font_size=8.5):
    cp = doc.add_paragraph(caption, style="Table Caption")
    table = doc.add_table(rows=1, cols=len(headers))
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    table.autofit = True
    for i, h in enumerate(headers):
        table.rows[0].cells[i].text = str(h)
        table.rows[0].cells[i].vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
        set_cell_font(table.rows[0].cells[i], size=font_size, bold=True)
    for row in rows:
        cells = table.add_row().cells
        for i, value in enumerate(row):
            cells[i].text = str(value)
            cells[i].vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
            set_cell_font(cells[i], size=font_size, bold=False)
    set_table_three_line(table)
    note = doc.add_paragraph(style="Table Note")
    note.add_run("Table interpretation: ").bold = True
    note.add_run(interpretation)
    return table


def ci_text(value):
    if isinstance(value, str):
        try:
            value = ast.literal_eval(value)
        except Exception:
            nums = [float(x) for x in re.findall(r"-?\d+(?:\.\d+)?", value)]
            value = nums[:2]
    return f"{float(value[0]):.2f} to {float(value[1]):.2f}"


ABSTRACT = [
    ("Background: ", "Indoxyl sulfate (IS) activates the aryl hydrocarbon receptor (AhR) in endothelial cells. Transferability of acute perturbation modules to chronic human kidney and heart disease remains relatively uncertain."),
    ("Methods: ", "We reanalyzed 14 raw Agilent scans from GSE34259. A six-gene AhR-core module (M0) and a six-gene activation module (M1) were frozen using perturbation data and prior biology. M0 was tested for positive associations in GSE116250 and GSE57338. A post-development DCM-specific hypothesis was tested in GSE55296 and GSE161472. Donor-level pseudobulk and tissue-level models evaluated kidney endothelial submodules."),
    ("Results: ", "IS induced M0 genes, including CYP1B1 (log2 fold change 5.94) and CYP1A1 (3.18). In heart development, M0 associations were relatively negative in GSE116250 (d=-0.21) and GSE57338 (d=-0.16; meta-analysis d=-0.17). The DCM hypothesis was partly replicated in GSE55296 (DCM vs control, d=-1.76), although DCM differed little from ICM (d=-0.09). GSE161472 showed the opposite direction (d=0.56). Kidney endothelial composite scores were near zero, whereas AHR core decreased and activation increased. Paired contrasts supported activation-AHR separation."),
    ("Conclusion: ", "Acute IS/AhR modules display context-dependent translation. Composite endpoints may mask opposing subaxes. The findings support a boundary between acute perturbation and chronic human disease."),
]


def write_manuscript():
    abstract_text = " ".join(a + b for a, b in ABSTRACT)
    abstractions = len(re.findall(r"\b[\w'-]+\b", abstract_text))
    if abstractions > 250:
        raise RuntimeError(f"Abstract exceeds 250 words: {abstractions}")

    doc = setup_document()
    doc.add_paragraph(
        "Context-Dependent Translation of an Acute Indoxyl Sulfate-Induced AhR-Core Endothelial Module in Human Chronic Kidney and Heart Disease",
        style="Title",
    )
    doc.add_paragraph("Author names and affiliations to be completed", style="Author")
    doc.add_paragraph("Abstract", style="Abstract Title")
    for prefix, text in ABSTRACT:
        p = doc.add_paragraph(style="Abstract")
        p.add_run(prefix).bold = True
        p.add_run(text)
    doc.add_paragraph(
        "Keywords: Indoxyl Sulfate; Aryl Hydrocarbon Receptor; Endothelial Activation; Diabetic Kidney Disease; Heart Failure",
        style="Keywords",
    )

    add_heading(doc, "1. Introduction", 1)
    intro = [
        "Indoxyl sulfate (IS) is a protein-bound uremic solute that accumulates with declining kidney function. IS engages endothelial AhR signaling and promotes tissue factor, adhesion molecules, and inflammatory responses [1,2]. These processes are comparatively relevant to microvascular injury in chronic kidney disease. Acute endothelial exposure to IS also induces oxidative stress and cell-adhesion pathways [3,4]. Chronic IS exposure impairs angiogenesis and may reinforce endothelial dysfunction [5]. Reviews have summarized this endotheliotoxic profile as a potentially modifiable cardiorenal interface [6].",
        "AhR biology extends beyond acute vascular inflammation. Experimental renal injury links AhR activation with senescence, mitochondrial dysfunction, and fibrosis [7]. CKD-associated vasculopathy and cardiorenal uremic toxins may share endothelial injury programs [8,9]. IS also impairs neovascularization and alters endothelial drug responses [10]. Pharmacologic mitigation partly restores endothelial function in experimental models [11]. Microvascular injury has been observed in retinal and systemic vascular contexts [12,13]. These findings support a plausible link between uremic endothelial signaling and organ injury.",
        "Cardiac and renal consequences of circulating uremic products have gained attention. Indole sulfate can promote heart-failure phenotypes in experimental CKD [14]. Thrombospondin-1 has been linked to cardiac remodeling during CKD [15]. Gut-derived aromatic metabolites are associated with cardiovascular morbidity risk [16]. TMAO has been used to explore trained-like inflammatory reprogramming in endothelial cells [17]. In the kidney, EZH2 and H3K27me3 remodeling has been connected with epithelial fibrosis and metabolic memory [18,19]. These studies together motivate a focused, externally testable endothelial module.",
        "We therefore reconstructed an IS-responsive AhR-core module from raw Agilent perturbation scans. We separated a focused AhR-core score (M0) from an endothelial-activation score (M1). We then tested M0 in heart-failure development cohorts and in a new etiology-stratified validation hypothesis. We additionally examined endothelial submodules in donor-level kidney single-nucleus pseudobulk data. The design aimed to distinguish acute perturbation biology from chronic-disease translation.",
    ]
    add_paragraph(doc, intro[0], "Body Text")
    for text in intro[1:]:
        add_paragraph(doc, text, "Body Text")

    add_heading(doc, "2. Methods", 1)
    add_heading(doc, "2.1 Data sources and analytical roles", 2)
    add_paragraph(
        doc,
        "The study used public human datasets with prespecified analysis roles (Table 1). GSE34259 raw Agilent scans defined the perturbation modules. GSE116250 and GSE57338 served as heart-failure development cohorts. GSE55296 and GSE161472 served as two independent heart-failure contexts. GSE195460 supplied donor-level kidney single-nucleus RNA sequencing data. External kidney tissue contexts included GSE30528, GSE104948, GSE104954, and GSE142025.",
        "Body Text",
    )
    add_table(
        doc,
        "Table 1. Data resources, analytical units, and prespecified roles.",
        ["Dataset", "Modality and tissue", "Unit", "Size", "Role"],
        [
            ["GSE34259", "Raw Agilent HUVEC perturbation", "Culture", "7 IS; 7 KCl", "Module discovery"],
            ["GSE116250", "Left-ventricular bulk RNA-seq", "Heart", "14 NF; 37 DCM; 13 ICM", "Development"],
            ["GSE57338", "Left-ventricular bulk transcriptome", "Heart", "136 NF; 82 DCM; 95 ICM", "Development"],
            ["GSE55296", "Left-ventricular bulk RNA-seq", "Heart", "12 DCM; 11 ICM; 10 control", "Primary validation"],
            ["GSE161472", "Left-ventricular bulk RNA-seq", "Heart", "12 HFrEF; 9 NF", "External context"],
            ["GSE195460", "Kidney cortex snRNA-seq", "Donor x lineage", "11 donors; 39,176 nuclei", "Cell context"],
            ["GSE30528/GSE142025", "Kidney bulk", "Sample", "22 + 36 samples", "Tissue context"],
            ["GSE104948/GSE104954", "Kidney bulk platforms", "Sample", "DKD and controls", "Platform context"],
        ],
        "The table separates perturbation discovery, heart-failure development, independent validation, and kidney context. Sample counts reflect the locked analysis sets.",
    )

    add_heading(doc, "2.2 Raw Agilent reconstruction of GSE34259", 2)
    add_paragraph(
        doc,
        "Raw Agilent one-color scan files were parsed with their native Feature Extraction fields. We retained non-control probes with unambiguous GPL6480 symbols. Valid values required gIsFound, gIsWellAboveBG, and no non-uniform or saturation flag. Signals were transformed as log2(max(signal,1)). Probes detected in at least seven arrays were retained, and invalid values were imputed from the within-probe median. Between-array quantile normalization used average ranks. Probes for the same symbol were averaged before limma analysis [20].",
        "Body Text",
    )

    add_heading(doc, "2.3 Perturbation-only module freeze", 2)
    add_paragraph(
        doc,
        "Two compact modules were defined before heart-failure scoring. M0 included canonical AhR-core genes that were present after quality control and positive for IS versus KCl. M1 included canonical endothelial-activation genes with the same criteria. The frozen M0 contained CYP1A1, CYP1B1, AHRR, TIPARP, NQO1, and F3. Frozen M1 contained ICAM1, SELE, CCL2, CXCL8, IL6, and PTGS2. Directions, gene membership, and equal weights were recorded with a SHA-256 checksum.",
        "Body Text",
    )

    add_heading(doc, "2.4 Heart-failure development analysis", 2)
    add_paragraph(
        doc,
        "GSE116250 RPKM values were transformed as log2(RPKM+1). GSE57338 values were analyzed on their provided normalized scale. Each module gene was standardized across samples within cohort. Module scores were equal means of available gene z-scores. The primary HF-versus-NF effect used Cohen's d with donor-resampling 95% confidence intervals. Random-effect summaries used DerSimonian-Laird estimation. Age- and sex-adjusted models standardized the outcome before ordinary least-squares regression.",
        "Body Text",
    )
    add_paragraph(
        doc,
        "Hallmark TNFA signaling and epithelial-mesenchymal transition sets were used as generic-injury controls [21]. Genes overlapping M0 or M1 were removed from these controls. An eight-gene endothelial-content proxy provided a composition context score. Gate 2 required a positive M0 effect in both cohorts and a random-effect d of at least 0.30. It also required a confidence interval excluding zero, P<0.05, I2 no greater than 50%, and at least 25% independent variance.",
        "Body Text",
    )

    add_heading(doc, "2.5 Post-development etiology hypothesis and external validation", 2)
    add_paragraph(
        doc,
        "After Gate 2, an etiology-stratified hypothesis was registered as post-development. The hypothesis stated that M0 would be lower in DCM than in controls and lower in DCM than in ICM. GSE55296 provided the primary etiology-stratified test. The locked set included 12 DCM, 11 ICM, and 10 control samples. Three matrix columns lacked a unique public sample mapping and were excluded before scoring.",
        "Body Text",
    )
    add_paragraph(
        doc,
        "GSE161472 left-ventricular samples provided external HFrEF context. Its public metadata did not separate cardiomyopathy cause. Both co-primary DCM contrasts required d of at most -0.30, a confidence interval below zero, P<0.05, and Holm q<0.05. GSE161472 required only directional external support. M1 and the M0-M1 composite remained secondary.",
        "Body Text",
    )

    add_heading(doc, "2.6 Donor-level kidney single-nucleus analysis", 2)
    add_paragraph(
        doc,
        "GSE195460 raw counts were summed within donor and lineage. Eligible groups contained at least 20 nuclei. Endothelial, fibroblast/stromal, myeloid, and proximal-tubule lineages followed the locked annotation rules. Pseudobulk expression was log2(CPM+1). Each available module gene was standardized within lineage across donors. Submodule scores used equal-weight means, and the composite was the mean of three submodules.",
        "Body Text",
    )
    add_paragraph(
        doc,
        "Endothelial paired contrasts were formed within donor before disease-versus-control comparison. The contrasts were activation-AHR, activation-metabolic/ER, and AHR-metabolic/ER. Welch tests and Benjamini-Hochberg correction were used for descriptive inference. The dataset contained insufficient myeloid labels for a dedicated myeloid comparison.",
        "Body Text",
    )

    add_heading(doc, "2.7 External kidney tissue contexts", 2)
    add_paragraph(
        doc,
        "Kidney single-nucleus resources include early diabetic kidney disease profiles and multimodal disease atlases [22,23]. Glomerular bulk cohorts include GSE30528 and GSE142025 [24,25]. Human and cross-species kidney atlases provide cellular context [26,27]. EZH2 has been associated with tubular injury and fibrosis [28]. Experimental and human diabetic kidney datasets support compartment-aware interpretation [29,30].",
        "Body Text",
    )
    add_paragraph(
        doc,
        "External kidney bulk matrices were scored with the same gene-standardization rule. GSE30528 and GSE104948 represented glomerular contexts. GSE142025 represented whole-kidney advanced DKD. GSE104954 supplied tubulointerstitial context. Platform strata were analyzed separately. Generic inflammation, ECM/EMT, and endothelial-content controls were reported for every context.",
        "Body Text",
    )

    add_heading(doc, "2.8 Reproducibility and interpretation boundaries", 2)
    add_paragraph(
        doc,
        "Protocols were hashed before their corresponding disease outcomes were opened. The analytic flow is summarized in Figure 1. Every negative, opposing, or null result was retained. Associations were interpreted as tissue-level or cell-context evidence. The design did not treat expression signatures as measured toxin exposure or causal mediators.",
        "Body Text",
    )
    add_figure(
        doc,
        FIG / "Figure1_study_flow_R.png",
        "Figure 1A-1H. Protocol-locked analytical workflow and translational boundaries.",
        "The roadmap links the raw perturbation reconstruction to frozen modules, heart-failure development, etiology validation, and kidney single-nucleus context. It shows where positive-direction criteria were met or missed and separates exploratory interpretation from causal inference.",
        width=6.3,
    )

    add_heading(doc, "3. Results", 1)
    add_heading(doc, "3.1 Raw perturbation reconstruction establishes compact M0 and M1 modules", 2)
    add_paragraph(
        doc,
        "The raw Agilent reconstruction retained 23,379 probes and 15,066 unique genes. The quantile-normalized and no-quantile genome-wide log2 fold changes were highly concordant (Pearson r=0.99). Canonical AhR genes were consistently higher after IS exposure. CYP1B1 showed the largest effect (log2 fold change 5.94), followed by CYP1A1 (3.18), AHRR (2.03), TIPARP (1.82), F3 (1.66), and NQO1 (0.54). All six M1 genes were also positive.",
        "Body Text",
    )
    add_paragraph(
        doc,
        "The M0 and M1 modules were frozen from perturbation evidence and prior biology. No heart or kidney disease label entered module membership or direction. The compact six-gene definitions avoided the dilution that can occur in broad transcriptome rankings. Figure 2 summarizes marker effects and technical sensitivity.",
        "Body Text",
    )
    add_figure(
        doc,
        FIG / "Figure2_perturbation_modules_R.png",
        "Figure 2A-2B. Raw perturbation support for the frozen M0 and M1 modules.",
        "Panel A shows positive IS-versus-KCl effects for all frozen genes. CYP1B1 and CYP1A1 display the largest AhR-core shifts. Panel B shows close agreement between quantile-normalized and no-quantile pipelines. The modules are perturbation-supported and comparatively stable to normalization.",
        width=6.5,
    )
    m = pd.read_csv(PROJECT / "results/gse34259_raw_agilent_v1/GSE34259_canonical_marker_results.csv")
    m = m.loc[
        m["present"].eq(True)
        & m["gene"].isin(["CYP1A1", "CYP1B1", "AHRR", "TIPARP", "NQO1", "F3", "ICAM1", "SELE", "CCL2", "CXCL8", "IL6", "PTGS2"])
    ].copy()
    order = ["CYP1A1", "CYP1B1", "AHRR", "TIPARP", "NQO1", "F3", "ICAM1", "SELE", "CCL2", "CXCL8", "IL6", "PTGS2"]
    m["order"] = m["gene"].map({g: i for i, g in enumerate(order)})
    m = m.sort_values("order")
    rows = []
    for _, r in m.iterrows():
        q = r["q_value"]
        qtext = "<0.001" if q < 0.001 else f"{q:.3f}"
        rows.append([
            "M0" if r["module"] == "AHR_core" else "M1",
            r["gene"],
            f"{r['log2FC']:.2f}",
            f"{r['no_quantile_log2FC']:.2f}",
            qtext,
        ])
    add_table(
        doc,
        "Table 2. Frozen M0 and M1 genes and raw perturbation effects.",
        ["Module", "Gene", "IS log2FC", "Sensitivity log2FC", "BH q"],
        rows,
        "Both modules show positive perturbation effects. Several genes have modest module-level q values, so membership reflects canonical prior direction rather than significance filtering.",
    )

    add_heading(doc, "3.2 Heart-failure development shows a relatively negative M0 association", 2)
    add_paragraph(
        doc,
        "M0 was positive in the perturbation system but relatively negative in both heart-failure development cohorts. GSE116250 showed an HF-versus-NF d of -0.21 (95% CI -0.82 to 0.28; P=0.431). GSE57338 showed d=-0.16 (95% CI -0.40 to 0.06; P=0.153). The random-effect estimate was -0.17 (95% CI -0.38 to 0.04; P=0.110) with I2=0%.",
        "Body Text",
    )
    add_paragraph(
        doc,
        "Age and sex adjustment retained negative M0 coefficients in GSE116250 (beta=-0.24) and GSE57338 (beta=-0.11). The secondary M1 axis was mixed. M1 was positive in GSE116250 (d=0.46) and negative in GSE57338 (d=-0.19). M0 retained 73.55% and 74.00% independent variance after three generic controls. These properties supported score distinctiveness while the prespecified positive direction remained unmet (Figure 3; Table 3).",
        "Body Text",
    )

    add_heading(doc, "3.3 Post-development DCM hypothesis receives partial but insufficient validation", 2)
    add_paragraph(
        doc,
        "Development subtyping suggested lower M0 in DCM than in ICM. GSE57338 showed DCM-versus-NF d=-0.42 (P=0.001) and ICM-versus-NF d=0.03 (P=0.829). GSE116250 showed the same directional pattern. This post-development hypothesis was locked before GSE55296 and GSE161472 scoring.",
        "Body Text",
    )
    add_paragraph(
        doc,
        "In GSE55296, DCM-versus-control contrast was strong (d=-1.76; 95% CI -3.01 to -1.08; P=0.002; Holm q=0.003). ICM-versus-control was similar (d=-1.48; 95% CI -2.75 to -0.69; P=0.004). DCM-versus-ICM was near zero (d=-0.09; P=0.829). GSE161472 showed a positive HFrEF effect (d=0.56; P=0.244). Etiology specificity and external direction were therefore unmet despite the large within-cohort decrease.",
        "Body Text",
    )
    add_figure(
        doc,
        FIG / "Figure3_heart_effects_R.png",
        "Figure 3A-3B. Heart-failure development and validation effects.",
        "Panel A compares M0 and M1 development effects across GSE116250 and GSE57338. Panel B maps M0 effects across development subtypes and locked validation contrasts. Strong negative effects in GSE55296 appear for both DCM and ICM, while GSE161472 is positive. The heatmap explains why etiology specificity and external replication both failed.",
        width=6.5,
    )
    heart_rows = [
        ["GSE116250", "HF vs NF", "M0", "-0.21", "-0.82 to 0.28", "0.431"],
        ["GSE116250", "HF vs NF", "M1", "0.46", "0.11 to 0.83", "0.028"],
        ["GSE57338", "HF vs NF", "M0", "-0.16", "-0.40 to 0.06", "0.153"],
        ["GSE57338", "HF vs NF", "M1", "-0.19", "-0.43 to 0.03", "0.089"],
        ["GSE57338", "DCM vs NF", "M0", "-0.42", "-0.66 to -0.18", "0.001"],
        ["GSE57338", "ICM vs NF", "M0", "0.03", "-0.23 to 0.29", "0.829"],
        ["GSE55296", "DCM vs control", "M0", "-1.76", "-3.01 to -1.08", "0.002"],
        ["GSE55296", "ICM vs control", "M0", "-1.48", "-2.75 to -0.69", "0.004"],
        ["GSE55296", "DCM vs ICM", "M0", "-0.09", "-0.94 to 0.81", "0.829"],
        ["GSE161472", "HFrEF vs NF", "M0", "0.56", "-0.32 to 1.89", "0.244"],
    ]
    add_table(
        doc,
        "Table 3. Heart-failure development and validation effect sizes.",
        ["Cohort", "Contrast", "Module", "Cohen's d", "95% CI", "P"],
        heart_rows,
        "Original positive HF associations failed in both development cohorts. The post-development DCM hypothesis was strong versus controls in GSE55296 but did not differ from ICM and was opposite in GSE161472.",
    )

    add_heading(doc, "3.4 Kidney endothelial nuclei show submodule decoupling", 2)
    add_paragraph(
        doc,
        "The locked kidney endothelial composite was near zero (d=-0.43; 95% CI -2.94 to 0.78; P=0.523). Its component directions were comparatively discordant. AHR core decreased (d=-1.20), activation increased (d=1.10), and metabolic/ER signaling trended downward (d=-0.80). Generic inflammation and ECM/EMT controls were near zero.",
        "Body Text",
    )
    add_paragraph(
        doc,
        "Within-donor contrasts localized the separation. Activation-AHR showed d=1.70 (95% CI 0.71 to 4.18; P=0.033; q=0.050). Activation-metabolic/ER showed d=2.31 (95% CI 1.69 to 4.49; P=0.004; q=0.011). AHR-metabolic/ER was near zero (d=-0.19; P=0.772). Fibroblast/stromal and tubular cells also showed negative AHR and positive activation point estimates. The two-axis pattern was therefore relatively shared across compartments (Figure 4A-4B; Table 4).",
        "Body Text",
    )
    add_figure(
        doc,
        FIG / "Figure4_kidney_submodules_R.png",
        "Figure 4A-4C. Kidney submodule decoupling across endothelial and tissue contexts.",
        "Panel A shows contrasting endothelial AHR and activation effects behind a near-zero composite. Panel B places the modules across kidney cell compartments. Panel C displays external glomerular and whole-kidney contexts. AHR suppression with activation elevation recurs in tissue data, while the metabolic direction varies by context.",
        width=6.5,
    )
    table4 = [
        ["Endothelial", "AHR core", "-1.20", "-3.39 to -0.18", "0.077"],
        ["Endothelial", "Activation", "1.10", "0.17 to 2.63", "0.158"],
        ["Endothelial", "Metabolic/ER", "-0.80", "-3.86 to 0.43", "0.257"],
        ["Endothelial", "Composite", "-0.43", "-2.94 to 0.78", "0.523"],
        ["Endothelial", "Generic inflammation", "-0.22", "-2.80 to 1.04", "0.739"],
        ["Endothelial", "Generic ECM/EMT", "-0.53", "-2.41 to 0.69", "0.427"],
        ["Paired", "Activation-AHR", "1.70", "0.71 to 4.18", "0.033"],
        ["Paired", "Activation-metabolic/ER", "2.31", "1.69 to 4.49", "0.004"],
        ["Paired", "AHR-metabolic/ER", "-0.19", "-1.39 to 1.68", "0.772"],
    ]
    add_table(
        doc,
        "Table 4. Endothelial submodule effects and paired decoupling contrasts.",
        ["Level", "Outcome", "Cohen's d", "95% CI", "P"],
        table4,
        "The equal-weight composite obscures opposing component directions. Paired contrasts support relative activation retention alongside lower AHR and metabolic/ER scores.",
    )

    add_heading(doc, "3.5 External kidney tissue contexts show a conditional two-axis pattern", 2)
    add_paragraph(
        doc,
        "Three glomerular sources and advanced whole-kidney data shared lower AHR and higher activation point estimates. GSE30528 showed AHR d=-2.16 and activation d=0.52. GSE104948 strata showed AHR d=-1.70 and -0.64 with activation d=1.54 and 0.93. GSE142025 advanced DKD showed AHR d=-1.00 and activation d=0.30.",
        "Body Text",
    )
    add_paragraph(
        doc,
        "Metabolic/ER effects were context-dependent. Glomerular estimates ranged from 0.14 to 0.93, whereas GSE142025 showed d=-0.10. The strict three-axis pattern appeared in one of four primary sources. Bulk inflammation and ECM controls varied considerably. These tissue-level findings supported a recurrent AHR-activation separation without establishing endothelial specificity.",
        "Body Text",
    )

    add_heading(doc, "4. Discussion", 1)
    discussion = [
        "Chronic kidney and heart failure retain substantial molecular heterogeneity across tissues and etiologies. This study linked a raw acute IS perturbation to frozen endothelial modules and multiple chronic disease contexts. A focused AhR-core module was clearly induced by IS in HUVEC scans. Heart-failure development cohorts showed a relatively negative association, and a post-development DCM hypothesis failed specificity and external direction tests. Kidney endothelial nuclei revealed a contrasting composite pattern. AHR core was lower, activation was higher, and paired contrasts separated the two axes. Additional glomerular and whole-kidney tissues partly reproduced this two-axis structure. The main value is a quantitative boundary map for translating acute toxin-response signatures into chronic human disease.",
        "The perturbation findings agree broadly with previous endothelial AhR studies. IS increased tissue factor and AhR-dependent inflammatory responses in earlier experiments. Adhesion markers and oxidative pathways were also reported across endothelial models. Our raw Agilent reconstruction adds probe-level quality control, normalization sensitivity, and effect sizes. The two-gene extrema, CYP1B1 and CYP1A1, have strong support in canonical AhR biology. Tissue-factor and TIPARP induction also aligns with AhR activation. The compact M0 definition therefore has high biological face validity for the acute perturbation phase.",
        "The heart-failure results highlight a substantial acute-to-chronic gap. GSE55296 and GSE161472 added etiological and cohort heterogeneity [31,32]. GSE116250 and GSE57338 captured broader HF signatures [33,34]. Their M0 effects were small and negative. GSE55296 showed lower M0 in both DCM and ICM, while GSE161472 showed a positive direction. Comparisons with consensus end-stage HF and HFpEF signatures underscore etiology and stage dependence [35,36]. Single-cell and single-nucleus studies likewise show cell-composition changes in failing myocardium [37,38]. Ischemic cardiomyopathy adds a distinct immune and stress profile [39]. Bulk M0 scores therefore combine disease biology, tissue composition, and platform effects.",
        "The kidney findings suggest that composite failure can coexist with biologically structured submodules. Human kidney atlases show extensive compartment-specific responses in diabetic disease. Bulk glomerular studies have long shown complement and inflammatory shifts. Our donor pseudobulk analysis identified an AHR-low and activation-high pattern across endothelial nuclei. The same direction appeared in fibroblast/stromal and tubular point estimates. Cell-type specificity was therefore limited. The external glomerular and whole-kidney contexts partially reproduced the two-axis structure. A recent spatial and single-cell literature emphasizes microvascular heterogeneity in DKD. Additional single-cell recovery and fibroblast studies support context differences in HF [40,41]. Spatial heart-failure data further reinforce regional fibroblast and immune programs [42].",
        "These results have practical implications for signature design. Equal-weight composite scores can cancel opposing axes. Endothelial activation and AHR-core markers moved in different directions in kidney nuclei. The composite was near zero despite relatively large component effects. AHR-specific scores also retained high independent variance after generic controls. This pattern favors explicit submodule reporting over single composite endpoints. It also supports prespecified direction checks and null-result retention. Endothelial AHR has protective barrier functions in other vascular contexts [43]. Reduced AHR activity may therefore indicate homeostatic disturbance rather than a uniform toxin effect. Such hypotheses remain tentative and require perturbation-resolved designs.",
        "Discrepancies with prior literature probably reflect several factors. First, acute HUVEC stimulation differs from chronic heart or kidney tissue exposure. Second, bulk myocardium mixes cardiomyocytes, endothelial cells, fibroblasts, and immune cells. Third, cohorts differ in etiology, age, sex, treatment, platform, and disease stage. Integrated multi-omic comparisons of DCM and ICM already demonstrate etiology-specific transcriptional and metabolic programs [44,45]. Platform mapping created additional differences in this study. GSE57338 lacked AHRR in the retained feature set, and GSE55296 required three unmapped columns to be excluded. These limitations make modest effect estimates comparatively plausible.",
        "Three limitations define the scope of this study. First, the public datasets did not include measured IS concentrations or longitudinal exposure histories. Second, sample sizes, etiology information, and covariates differed across heart cohorts, and bulk data provided limited cell-type resolution. Third, computational scores support association and design boundaries rather than direct causal mechanism. Future work may use donor-matched endothelial isolation in larger heart cohorts. Chronic low-dose IS exposure with washout and rechallenge could test persistence and secondary responses. CRISPR or pharmacologic AhR perturbation, paired endothelial-macrophage co-culture, and chromatin assays would clarify mechanism. Such experiments could also distinguish reversible activation from lasting epigenetic memory.",
    ]
    if len(discussion) != 7:
        raise RuntimeError("Discussion must contain exactly seven paragraphs")
    for text in discussion:
        add_paragraph(doc, text, "Body Text")

    add_heading(doc, "5. Conclusion", 1)
    add_paragraph(
        doc,
        "A raw Agilent-derived AhR-core module captures acute IS perturbation but does not translate as a uniform chronic heart-failure score. Kidney endothelial nuclei exhibit stronger evidence for submodule decoupling, with AHR suppression and activation retention behind a near-zero composite. The results support a context-dependent translational boundary. They provide a defined starting point for focused chronic-exposure and endothelial-specific studies.",
        "Body Text",
    )

    add_heading(doc, "6. Declarations", 1)
    declarations = [
        ("Data availability", "The analysis uses public, de-identified datasets available through GEO and CELLxGENE. Accessions include GSE34259, GSE116250, GSE57338, GSE55296, GSE161472, GSE195460, GSE30528, GSE142025, GSE104948, and GSE104954. Aggregate scores, effect-size tables, and figure source data are included in the code repository."),
        ("Code availability", "Analysis scripts, protocols, figure code, verification records, and aggregate results are available in the public GitHub repository: https://github.com/ryuner351-png/is-ahr-endothelial-translation-boundary. Manuscript files are not included in the code repository."),
        ("Ethics approval and consent to participate", "All input datasets were de-identified public resources. This secondary analysis involved no new participants, interventions, or patient contact."),
        ("Authors' contributions", "To be completed by the author team before submission."),
        ("Funding", "Funding information is to be completed by the author team before submission."),
        ("Declaration of generative AI and AI-assisted technologies in the writing process", "During preparation, OpenAI Codex was used to support code development, analysis documentation, figure production, and language editing. The authors reviewed and retain responsibility for the manuscript content."),
        ("Consent for publication", "Not applicable."),
        ("Clinical trial number", "Not applicable."),
        ("Competing interests", "The authors declare no competing interests."),
    ]
    for heading, text in declarations:
        add_heading(doc, heading, 2)
        add_paragraph(doc, text, "Body Text")

    add_heading(doc, "References", 1)
    ref_lines = REFS.read_text(encoding="utf-8").strip().splitlines()
    if len(ref_lines) != 45:
        raise RuntimeError(f"Expected 45 verified references, found {len(ref_lines)}")
    for line in ref_lines:
        doc.add_paragraph(line, style="Bibliography")

    doc.save(MANUSCRIPT)
    return abstractions


def build_supplement():
    doc = setup_document()
    doc.add_paragraph("Supplementary Material", style="Title")
    doc.add_paragraph(
        "Context-Dependent Translation of an Acute Indoxyl Sulfate-Induced AhR-Core Endothelial Module in Human Chronic Kidney and Heart Disease",
        style="Author",
    )

    qc = pd.read_csv(PROJECT / "results/gse34259_raw_agilent_v1/GSE34259_raw_scan_qc.csv")
    rows = []
    for _, r in qc.iterrows():
        rows.append([
            r["gsm"], r["sample"], r["group"],
            f"{r['valid_fraction']:.2f}",
            f"{r['median_log2_valid']:.2f}",
            f"{r['iqr_log2_valid']:.2f}",
        ])
    add_table(
        doc,
        "Table S1. Sample-level quality metrics for the 14 raw GSE34259 Agilent scans.",
        ["GSM", "Sample", "Group", "Valid fraction", "Median log2", "IQR log2"],
        rows,
        "Quality metrics show comparable distributions across IS and KCl arrays.",
        font_size=7.8,
    )

    markers = pd.read_csv(PROJECT / "results/gse34259_raw_agilent_v1/GSE34259_canonical_marker_results.csv")
    rows = []
    for _, r in markers.iterrows():
        if r["present"]:
            q = r["q_value"]
            qtext = "<0.001" if q < 0.001 else f"{q:.3f}"
            rows.append([
                r["module"], r["gene"], f"{r['log2FC']:.2f}",
                f"{r['moderated_t']:.2f}", qtext,
                f"{r['no_quantile_log2FC']:.2f}",
            ])
        else:
            rows.append([r["module"], r["gene"], "Not retained", "-", "-", "-"])
    add_table(
        doc,
        "Table S2. Complete canonical marker audit before module selection.",
        ["Prespecified module", "Gene", "IS log2FC", "Moderated t", "BH q", "Sensitivity log2FC"],
        rows,
        "Present positive genes were retained for M0 or M1. Absent or non-positive markers were excluded under the locked rule.",
        font_size=7.7,
    )

    sn = pd.read_csv(PROJECT / "results/module_decoupling_v1/snrna_component_effects_v1.csv")
    rows = []
    for _, r in sn.iterrows():
        if not bool(r["estimable"]):
            continue
        p = r["welch_p_two_sided"]
        rows.append([
            r["lineage"], r["outcome"], f"{r['difference_disease_minus_control']:.2f}",
            f"{r['cohen_d']:.2f}",
            ci_text(r["cohen_d_ci95"]),
            "X",
        ])
    add_table(
        doc,
        "Table S3. Kidney single-nucleus module effects across cell compartments.",
        ["Lineage", "Outcome", "Difference", "Cohen's d", "95% CI", "Available"],
        [[r[0], r[1], r[2], r[3], r[4], "Yes"] for r in rows],
        "Component effects are shown for available compartments. The myeloid compartment was below the locked representation threshold.",
        font_size=7.4,
    )

    bulk = pd.read_csv(PROJECT / "results/module_decoupling_v1/bulk_effect_sizes_v1.csv")
    rows = []
    for _, r in bulk.iterrows():
        if r["case_label"] not in {"DKD", "Advanced_DKD"}:
            continue
        if r["outcome"] not in {"AHR_core", "endothelial_activation", "metabolic_ER_stress_reprogramming", "Module_A", "generic_inflammation", "generic_ECM_EMT", "endothelial_content_proxy"}:
            continue
        rows.append([
            r["context_id"], r["case_label"], r["outcome"],
            f"{r['difference_disease_minus_control']:.2f}",
            f"{r['cohen_d']:.2f}",
            ci_text(r["cohen_d_ci95"]),
        ])
    add_table(
        doc,
        "Table S4. External kidney tissue-context effect sizes for all modules and controls.",
        ["Context", "Case", "Outcome", "Difference", "Cohen's d", "95% CI"],
        rows,
        "Platforms remain separate. Generic-injury and endothelial-content controls are shown alongside primary modules.",
        font_size=7.2,
    )
    doc.save(SUPPLEMENT)


def build_cover_letter():
    doc = setup_document()
    doc.add_paragraph("Dear Editor,", style="Body Text")
    paragraphs = [
        "We are pleased to submit our manuscript entitled Context-Dependent Translation of an Acute Indoxyl Sulfate-Induced AhR-Core Endothelial Module in Human Chronic Kidney and Heart Disease for consideration as a research article.",
        "The study combines raw Agilent perturbation reconstruction, frozen endothelial modules, heart-failure development and validation cohorts, and donor-level kidney single-nucleus pseudobulk analysis. It directly compares acute IS/AhR biology with chronic human kidney and heart tissue contexts.",
        "The main contribution is a quantitative translational boundary. A focused AhR-core module is clearly induced by IS in endothelial perturbation data. Its direction is comparatively negative in heart-failure development data. A post-development DCM-specific hypothesis shows partial within-cohort replication but limited etiology specificity. Kidney endothelial data reveal submodule decoupling behind a near-zero composite.",
        "The manuscript emphasizes transparent reporting of negative and discordant findings. Protocols, module definitions, negative controls, analysis code, and aggregate source data are publicly documented. We believe the work offers a useful framework for evaluating toxin-response signatures in chronic human disease.",
        "The manuscript is original, has not been published elsewhere, and is not under simultaneous consideration by another journal. All authors have approved the submission and declare no competing interests.",
        "Thank you for your consideration.",
    ]
    for text in paragraphs:
        add_paragraph(doc, text, "Body Text")
    add_paragraph(doc, "Sincerely,", "Body Text")
    add_paragraph(doc, "The authors", "Body Text")
    doc.save(COVER)


if __name__ == "__main__":
    abstract_words = write_manuscript()
    build_supplement()
    build_cover_letter()
    print(
        f"Built manuscript, supplement and cover letter. Abstract words: {abstract_words}"
    )
