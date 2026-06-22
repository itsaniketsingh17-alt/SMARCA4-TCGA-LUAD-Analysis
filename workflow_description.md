# Workflow Description

## Multi-Omics Analysis of SMARCA4 Mutations in Lung Adenocarcinoma (TCGA-LUAD)

---

### Step 1 — Data Collection

**Objective:** Retrieve all required raw data from the NCI Genomic Data Commons (GDC) and TCGA PanCancer Atlas.

**Inputs:**
- GDC Data Transfer Tool (`gdc-client`) with project-level manifests
- GDC Portal data cart for sample sheet export

**Data acquired:**
- **RNA-seq count files:** 540 per-sample STAR unstranded count TSV files (TCGA-LUAD project, GDC Portal)
- **MuTect2 MAF:** `TCGA.LUAD.mutect2.maf.gz` — LUAD-specific somatic variant calls
- **MC3 MAF:** `mc3.v0.2.8.PUBLIC.maf.gz` — 224,085 variant calls across 514 LUAD samples from the TCGA PanCancer Atlas multi-caller compendium (Ellrott et al., *Cell Systems*, 2018)
- **Clinical data:** BCR Biotab clinical supplement (`nationwidechildrens.org_clinical_patient_luad.txt`)
- **Sample sheet:** `gdc_sample_sheet.tsv` — UUID-to-TCGA barcode mapping for 540 samples

**Download command (bash):**
```bash
gdc-client download --manifest <manifest_file.txt> --dir <output_dir/> --n-processes 8
```

---

### Step 2 — Mutation Analysis

**Objective:** Profile SMARCA4 somatic mutations in the TCGA-LUAD cohort and identify recurrent hotspots.

**Tools:** `data.table`, `maftools`

**Steps:**
1. Load MC3 MAF into R using `data.table::fread()` (skip version header line).
2. Filter records where `Hugo_Symbol == "SMARCA4"` to extract SMARCA4-specific mutations.
3. Calculate SMARCA4 mutation frequency: unique mutated samples / total samples × 100.
4. Tabulate `Variant_Classification` to characterize the mutation type distribution (missense, nonsense, frameshift, splice site, etc.).
5. Identify recurrent mutation hotspots by tabulating genomic positions (`Chromosome:Start_Position`); retrieve domain and pathogenicity annotations (`DOMAINS`, `PolyPhen`, `SIFT`, `HGVSp_Short`) for the top hotspot.
6. Generate a LUAD mutation landscape oncoprint for the 13 most frequently mutated genes using `maftools::oncoplot()` and `plotmafSummary()`.

**Key output:** SMARCA4 mutation frequency = 9.26% (50/540); primary hotspot = p.R1192C at chr19:11143993.

---

### Step 3 — Expression Matrix Construction and Cohort Stratification

**Objective:** Build a unified genome-wide count matrix and assign SMARCA4 mutation status to each sample.

**Tools:** `data.table`

**Steps:**
1. Locate all STAR count TSV files recursively within the RNA-seq download directory.
2. Read each file, extracting `gene_id` and `unstranded` count columns; rename count column with the file UUID.
3. Merge all 540 individual sample data.tables into a single matrix using `Reduce(merge, ...)` on `gene_id`.
4. Load `gdc_sample_sheet.tsv`; map UUID column names to TCGA Case IDs; extract 12-character patient barcodes.
5. Classify each sample as `Mutated` or `Wildtype` by matching 12-character barcodes against SMARCA4-mutated patients from the MAF.
6. Export expression matrix (`expression_matrix.csv`) and sample mapping table (`sample_mapping.csv`).

**Key output:** 60,664 features × 540 samples; 50 SMARCA4-mutated, 490 wild-type.

---

### Step 4 — Differential Expression Analysis

**Objective:** Identify genes with statistically significant expression differences between SMARCA4-mutated and wild-type LUAD samples.

**Tool:** `DESeq2`

**Steps:**
1. Convert the count matrix to an integer matrix; construct a `DESeqDataSetFromMatrix` object with design `~ condition`.
2. Pre-filter: retain genes with ≥10 total counts across all samples.
3. Run `DESeq()` (negative binomial GLM with size-factor normalization and Wald test).
4. Extract results using `results(contrast = c("condition", "Mutated", "Wildtype"), alpha = 0.05)`.
5. Apply Benjamini-Hochberg FDR correction; filter DEGs at three stringency thresholds:
   - padj < 0.05 → 9,567 DEGs
   - padj < 0.05 AND |log₂FC| > 1.0 → 4,067 DEGs
   - padj < 0.05 AND |log₂FC| > 1.5 → 2,049 DEGs (used for enrichment)
6. Map Ensembl IDs to gene symbols using `org.Hs.eg.db` via `AnnotationDbi::select()`.
7. Export full DEG table (`DEG_results_SMARCA4_mutant_vs_wildtype.csv`).

**Key output:** 9,567 significant DEGs; PCA variance PC1 = 11%, PC2 = 10%.

---

### Step 5 — Visualization

**Objective:** Produce publication-quality figures summarizing the transcriptomic analysis.

**Tools:** `ggplot2`, `pheatmap`, `DESeq2::plotPCA()`

**Figures generated:**
- **PCA plot:** Variance-stabilizing transformation (VST) applied blind = FALSE; samples colored by SMARCA4 status.
- **Volcano plot:** log₂FC vs. −log₁₀(padj); DEGs colored as upregulated (red), downregulated (blue), or not significant (grey); threshold lines at |LFC| = 1 and padj = 0.05.
- **Heatmap:** Top 50 stringent DEGs (|LFC| > 1.5, padj < 0.05) extracted from VST-normalized matrix; z-score scaled per gene; unsupervised hierarchical clustering of rows and columns; column annotation by SMARCA4 status.

---

### Step 6 — Functional Enrichment Analysis

**Objective:** Identify enriched biological processes, cellular components, molecular functions, and signaling pathways among DEGs.

**Tools:** `clusterProfiler`, `enrichplot`, `org.Hs.eg.db`; external: DAVID (online)

**Steps:**
1. Extract Ensembl IDs from the stringent DEG set (|LFC| > 1.5, padj < 0.05; n = 2,049).
2. Convert Ensembl IDs to Entrez IDs and gene symbols using `clusterProfiler::bitr()`.
3. Export HGNC symbols to `DAVID_GO_Input.txt` for DAVID analysis.
4. Run GO enrichment for all three ontologies (BP, CC, MF) using `enrichGO()` with BH FDR correction (pvalueCutoff = qvalueCutoff = 0.05).
5. Run KEGG pathway enrichment using `enrichKEGG(organism = "hsa", pvalueCutoff = 0.05)`.
6. Cross-validate results between DAVID (Fisher's Exact + BH) and ClusterProfiler (hypergeometric + BH) to identify shared and tool-specific enriched terms.
7. Visualize top 15 GO BP and KEGG terms as dotplots (`dotplot()` from `enrichplot`).
8. Export enrichment tables: `clusterProfiler_GO_BP.csv`, `_CC.csv`, `_MF.csv`, `_KEGG.csv`.

**Key output:** Top KEGG pathway: Neuroactive ligand-receptor interaction (39 genes, FE = 3.7×, padj = 3.83 × 10⁻¹⁰).

---

### Step 7 — Chromosomal Distribution Analysis

**Objective:** Map the genomic locations of dysregulated DEGs to visualize their chromosomal distribution.

**Tools:** `biomaRt`, `circlize`

**Steps:**
1. Annotate the DESeq2 results data frame with Ensembl IDs and gene symbols; remove non-biological features (snoRNAs, miRNAs, lncRNAs, pseudogenes) using regex filters.
2. Extract top 50 biologically meaningful DEGs ranked by adjusted p-value after filtering.
3. Separate into upregulated (log₂FC > 0) and downregulated (log₂FC < 0) subsets.
4. Retrieve chromosomal coordinates (chromosome name, start, end position) for each gene from Ensembl BioMart using `biomaRt::getBM()` with the `hsapiens_gene_ensembl` dataset.
5. Restrict to standard human chromosomes (1–22, X, Y).
6. Generate separate circular ideogram plots for upregulated and downregulated DEGs using `circlize::circos.initializeWithIdeogram(species = "hg38")` with gene labels placed outside the ideogram ring.

---

### Step 8 — Survival Analysis

**Objective:** Determine whether SMARCA4 mutation status associates with differential overall survival in TCGA-LUAD patients.

**Tools:** `survival`, `survminer`

**Steps:**
1. Load the BCR Biotab clinical data; extract patient IDs, vital status (`status`), days to death, and days to last follow-up.
2. Match clinical records to the expression cohort patient IDs; retain only primary tumor samples; remove patients with unavailable or discrepant survival data.
3. Define survival time: `days_to_death` if deceased; `days_to_last_followup` if censored.
4. Define event indicator: 1 = Dead, 0 = censored.
5. Merge clinical survival data with SMARCA4 mutation status group assignments.
6. Construct a `Surv` object; fit Kaplan-Meier curves using `survfit(Surv(time, event) ~ condition)`.
7. Perform log-rank test using `survdiff()`.
8. Plot Kaplan-Meier curves using `ggsurvplot()` with risk table, p-value, and time breaks at 1,000-day intervals (x-axis capped at 5,000 days).
9. Final matched cohort: 497 patients (46 SMARCA4-mutated, 451 wild-type).

**Key output:** Log-rank p = 0.40 (χ² = 0.70); median OS mutated = 1,043 days; median OS wild-type = 1,357 days.

---

### Step 9 — Biological Interpretation

The integrated findings were interpreted within the following framework:

- **Neuroendocrine plasticity:** Loss of SMARCA4 ATPase function in the SNF2 domain is hypothesized to derepress REST/CoREST-regulated neuronal gene programs, enabling upregulation of neuroactive receptor networks (ASCL1, NEUROD1, GABAergic and glutamatergic receptor genes).
- **ECM remodeling:** Dysregulation of proteolytic and matrix remodeling genes is consistent with impaired epithelial identity maintenance mediated by SWI/SNF activity.
- **Immune microenvironment:** Enrichment of innate immune and mucosal response terms suggests alterations in the tumor immune microenvironment.
- **Metabolic reprogramming:** CYP450 xenobiotic metabolism pathway dysregulation has potential implications for drug sensitivity in SMARCA4-mutant LUAD.
- **Broad chromatin impact:** The genome-wide chromosomal distribution of dysregulated DEGs (rather than focal clustering) is consistent with the global chromatin remodeling role of SWI/SNF, as opposed to a locally acting cis-regulatory factor.
- **Survival:** The absence of a significant survival difference suggests that SMARCA4 mutation alone is insufficient to independently stratify prognosis in an unselected LUAD cohort, and that confounding clinical variables (stage, co-mutations) warrant multivariate modeling.
