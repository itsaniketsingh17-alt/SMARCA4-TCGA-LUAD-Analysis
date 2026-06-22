# Integrative Genomic and Transcriptomic Analysis of SMARCA4 Mutations in TCGA-LUAD


## Project Overview

This repository contains all R analysis scripts, result tables, and documentation for an integrative multi-omics characterization of **SMARCA4 somatic mutations** in **lung adenocarcinoma (LUAD)** using publicly available data from The Cancer Genome Atlas (TCGA). The project spans somatic mutation profiling, genome-wide differential expression analysis, functional pathway enrichment, chromosomal distribution mapping, Kaplan-Meier survival analysis, and hotspot pathogenicity assessment.

SMARCA4 (BRG1) is the catalytic ATPase subunit of the SWI/SNF chromatin remodeling complex. It is mutated in approximately 8–10% of LUAD cases, making it one of the most frequently mutated epigenetic regulators in this cancer type. Currently, no SMARCA4-specific targeted therapy has been approved, although several therapeutic strategies are under investigation.


## Objectives

1. Characterize the somatic mutation landscape of SMARCA4 in TCGA-LUAD — frequency, variant type distribution, and hotspot identification.
2. Construct a genome-wide expression matrix from 540 TCGA-LUAD RNA-seq samples and stratify into SMARCA4-mutated vs. wild-type cohorts.
3. Identify differentially expressed genes (DEGs) associated with SMARCA4 mutation status using DESeq2.
4. Visualize transcriptomic patterns via volcano plots, PCA, and hierarchical heatmap clustering.
5. Annotate DEGs via GO (BP, CC, MF) and KEGG pathway enrichment using DAVID and ClusterProfiler.
6. Map chromosomal distribution of dysregulated genes using circular genomic ideograms.
7. Assess the prognostic impact of SMARCA4 mutation status through Kaplan-Meier survival analysis.
8. Identify recurrent SMARCA4 mutation hotspots and assess the pathogenic potential of the most frequent hotspot (p.R1192C).



## Dataset Information

| Dataset | Source | Data Type | Scope |
|---------|--------|-----------|-------|
| TCGA-LUAD STAR Count Files | GDC Portal | RNA-seq raw counts (unstranded) | 540 samples, 60,664 features |
| mc3.v0.2.8.PUBLIC.maf.gz | TCGA PanCancer Atlas MC3 | Multi-caller somatic variants | 10,295 samples, 33 cancer types Mutation cohort: 514 samples|
| nationwidechildrens.org_clinical_patient_luad.txt | GDC BCR Biotab | Patient clinical & survival metadata | matched survival cohort: 497 patients |
| gdc_sample_sheet.tsv | GDC Portal data cart | UUID-to-TCGA barcode mapping | 540 samples |

All datasets are publicly available through the [NCI Genomic Data Commons](https://portal.gdc.cancer.gov/) and the [TCGA PanCancer Atlas](https://www.synapse.org/#!Synapse:syn23285911).

---

## Workflow Summary

TCGA-LUAD Data (GDC Portal)
        │
        ▼
1. Mutation Profiling (MAF → maftools)
   └── Mutation frequency, type distribution, hotspot identification
        │
        ▼
2. Expression Matrix Construction (540 STAR count files → data.table)
   └── 60,664 genes × 540 samples; UUID-to-TCGA mapping
        │
        ▼
3. Cohort Stratification
   └── 50 SMARCA4-mutated | 490 Wild-type
        │
        ▼
4. Differential Expression Analysis (DESeq2)
   └── 9,567 DEGs (adj. p < 0.05); 4,067 at |LFC| > 1; 2,049 at |LFC| > 1.5
        │
        ▼
5. Visualization
   └── PCA, Volcano Plot, Hierarchical Heatmap (top 50 DEGs)
        │
        ▼
6. Functional Enrichment (DAVID + ClusterProfiler)
   └── GO BP / CC / MF + KEGG pathway analysis
        │
        ▼
7. Chromosomal Distribution (biomaRt + circlize)
   └── Circular ideogram of upregulated and downregulated DEGs
        │
        ▼
8. Survival Analysis (survival + survminer)
   └── Kaplan-Meier; log-rank test; n = 497 matched patients


---

## Key Analyses Performed

- **Somatic mutation profiling** — SMARCA4 frequency, variant classification, and top hotspot identification from MC3 (224,085 variant calls across 514 samples)
- **Mutation landscape visualization** — LUAD oncoprint (maftools) across 13 frequently mutated genes
- **Expression matrix construction** — Merging 540 individual STAR count TSV files into a unified integer count matrix
- **DESeq2 differential expression** — Negative binomial GLM with Benjamini-Hochberg FDR correction; tested at three fold-change stringency levels
- **PCA** — Variance-stabilized counts (VST) used for dimensionality reduction
- **Volcano plot** — Genome-wide fold-change vs. significance visualization
- **Heatmap** — Top 50 stringent DEGs (|LFC| > 1.5, padj < 0.05) with hierarchical clustering
- **GO enrichment** — Biological Process, Cellular Component, Molecular Function (clusterProfiler + DAVID comparison)
- **KEGG enrichment** — Pathway-level analysis with concordance check between DAVID and ClusterProfiler
- **Chromosomal distribution** — Circular ideograms (hg38) for upregulated and downregulated DEG gene sets separately
- **Kaplan-Meier survival** — Overall survival by SMARCA4 mutation status; log-rank test

---

## Major Findings

| # | Finding |
|---|---------|
| 1 | SMARCA4 is mutated in **9.26%** of the TCGA-LUAD cohort (50/540 matched samples). |
| 2 | Primary recurrent somatic hotspot: **p.R1192C** (chr19:11143993, c.3574C>T, Exon 27) in the Helicase C-terminal/SNF2 ATPase domain; PolyPhen-2 = 1.00 (Probably Damaging); SIFT = 0.00 (Deleterious). Observed in 9/50 mutated patients (18%). |
| 3 | DESeq2 identified **9,567 DEGs** (adj. p < 0.05); **4,067** at \|log₂FC\| > 1.0; **2,049** at \|log₂FC\| > 1.5. |
| 4 | PCA reveals substantial transcriptomic overlap (PC1 = 11%, PC2 = 10%), reflecting high within-group genomic heterogeneity and partial separation with considerable overlap between SMARCA4-mutated and wild-type samples, suggesting substantial biological heterogeneity. |
| 5 | Four major dysregulated pathway themes: neuroendocrine lineage plasticity (KEGG padj = 3.83 × 10⁻¹⁰), ECM remodeling and proteolysis, innate immune/mucosal dysregulation, and CYP450-mediated xenobiotic metabolism. |
| 6 | Kaplan-Meier analysis (n = 497): SMARCA4 mutation does not independently alter overall survival (log-rank p = 0.4, χ² = 0.7); numerically shorter median OS in mutated cases (1,043 vs. 1,357 days). |
| 7 | Chromosomal mapping confirms broad genome-wide distribution of dysregulated genes, consistent with global chromatin remodeling rather than focal cis-regulatory effects. |

---

## Repository Structure


.
├── README.md
├── LICENSE
├── .gitignore
├── PROJECT_METADATA.txt
├── workflow_description.md
├── results_summary.md
│
├── scripts/
│   └── SMARCA4_LUAD_analysis.Rmd        # Full annotated analysis pipeline
│
├── figures/
│   ├── figure_legends.md
│   ├── PCA_SMARCA4.png
│   ├── Volcano_SMARCA4.png
│   ├── Heatmap_Top50_DEGs.png
│   ├── LUAD_Oncoprint.png
│   ├── GO_BP_dotplot.png
│   ├── KEGG_dotplot.png
│   ├── KM_survival_SMARCA4.png
│   ├── Upregulated_DEG_Chromosomal_Distribution.png
│   └── Downregulated_DEG_Chromosomal_Distribution.png
│
└── tables/
    ├── table_descriptions.md
    ├── expression_matrix.csv
    ├── clusterProfiler_GO_BP.csv
    ├── clusterProfiler_GO_CC.csv
    ├── clusterProfiler_GO_MF.csv
    └── clusterProfiler_KEGG.csv


---

## Tools and Packages Used

### R Packages

| Package | Repository | Function |
|---------|-----------|----------|
| DESeq2 | Bioconductor | Differential expression (negative binomial GLM) |
| data.table | CRAN | High-performance data ingestion and matrix construction |
| maftools | Bioconductor | Somatic mutation loading, summarization, oncoprint |
| clusterProfiler | Bioconductor | GO and KEGG overrepresentation analysis |
| enrichplot | Bioconductor | Enrichment result visualization |
| org.Hs.eg.db | Bioconductor | Human gene annotation (Ensembl → Entrez/Symbol) |
| AnnotationDbi | Bioconductor | Gene identifier mapping |
| survival | CRAN | Survival object construction, Kaplan-Meier fitting |
| survminer | CRAN | Kaplan-Meier visualization |
| biomaRt | Bioconductor | Chromosomal coordinate retrieval from Ensembl |
| circlize | CRAN | Circular genomic ideogram visualization |
| pheatmap | CRAN | Hierarchical clustering heatmap |
| ggplot2 | CRAN | Volcano plots, boxplots, PCA plots |

### External Tools

| Tool | Purpose |
|------|---------|
| GDC Data Transfer Tool (gdc-client) | Batch download of TCGA manifest-specified files |
| DAVID | GO/KEGG enrichment (Fisher's Exact + BH correction) |

---

## Skills Demonstrated

- Large-scale multi-omics data retrieval and processing (GDC, TCGA)
- Somatic mutation analysis and landscape visualization
- RNA-seq count matrix construction from raw STAR output files
- Differential gene expression analysis (DESeq2 workflow)
- Functional enrichment analysis and cross-tool validation (DAVID vs. ClusterProfiler)
- Survival analysis (Kaplan-Meier, log-rank test)
- Circular genomic visualization (circlize)
- Reproducible analysis in R Markdown
- Publication-quality visualization with ggplot2, pheatmap, survminer

---

## Reproducibility Statement

All analyses were conducted in R using the packages listed above. The complete analysis pipeline is contained in a single annotated R Markdown document (`scripts/SMARCA4_LUAD_analysis.Rmd`) that can be re-run from the raw GDC downloads.

To reproduce:

1. Download input files from GDC using the provided manifest (`gdc_manifest_2026-03-18_124747.txt`) and the GDC Data Transfer Tool.
2. Update file paths in Section 2.1 (`file-paths` chunk) to match your local directory structure.
3. Knit the R Markdown document or run chunks sequentially in RStudio.

All intermediate outputs (expression matrix, sample mapping, DEG tables) are saved as CSV files during the pipeline run.

---

## Data Availability Statement

This project uses exclusively publicly available data:

- **TCGA-LUAD** genomic and transcriptomic data are available through the [NCI Genomic Data Commons](https://portal.gdc.cancer.gov/) (project: TCGA-LUAD).
- **MC3 somatic mutation data** are available from the TCGA PanCancer Atlas (Ellrott et al., *Cell Systems*, 2018).
- Clinical data are available through the GDC BCR Biotab clinical supplement.

No patient-level data are distributed in this repository. All identifiers conform to TCGA de-identification standards.

---

## Author

**Aniket Singh**  
M.Sc. Bioinformatics  


---

## Acknowledgements

Data were sourced from The Cancer Genome Atlas (TCGA) consortium and the NCI Genomic Data Commons. The TCGA PanCancer Atlas MC3 somatic mutation dataset (Ellrott et al., 2018) and the harmonized LUAD RNA-sequencing repository provided the primary analytical inputs for this work.
