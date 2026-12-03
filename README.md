# Ancestry aging ADRD risk - GTEx colocalization

This directory is for colocalization analysis linking BrainSeq ancestry x aging results upstream analysis (HEART-GeN Lab) to GTEx brain QTLs and ADRD GWAS (Bellinguez, et al.2023). This is a work in progress made available for internship application content review.

The code written here was created by the the author under the mentorship and guidance of Dr. Kynon J.M. Benjamin and with assistance from generative AI (Claude.ai) using author and mentors prompts and queries, without direct access to or input from data, and without access to the personal working area in VSC or Quest (Northwestern University HPC). ALL generative AI-assisted draft code was meticulously reviewed, revised and amended by the author.

## Purpose

Test whether genes and loci prioritized by differential expression and ASE show **GTEx brain cis-eQTL/sQTL fine-mapping support and overlap ADRD GWAS loci**, supporting genetically anchored cis-regulatory prioritization beyond gene-set overlap. 

---

## Biomedical Strategy (summary)

Full rational and reviewer framing.

### 1. Biological claim

Aging- and ancestry-associated regulatory changes in BrainSeq are expected to concentrate at loci with independent cis-genetic regulation in GTEx brain tissue and, for a subset, evidence consistent with shared regulatory and ADRD GWAS locus architecture under explicit fine-mapping assumptions. 

### 2. Primary hypothesis

Among ***pre-specified priority genes**, GTEx brain cis-eQTL or cis-sQTL credible-set support is enriched relative to matched background, and AD GWAS overlap or valid colocalization evidence is more frequent at loci with study + GTEx QTL support. 

### 3. Statistical unit

Gene-colucs-tissue-trait (one coloc test per prioritized gene in its cis window, GTEx-matched brain tissue).

| BrainSeq region | GTEx v11 tissue |
|---|---|
| Caudate | `Brain_Caudate_basal_ganglia` |
| DLPFC | `Brain_Frontal_Cortex_BA9` |
| Hippocampus | `Brain_Hippocampus` |

### 4. Analysis 

| ID | Module | Question |
|---|---|---|
| **A** | `02_eqtl_gwas_coloc/` | GTEx cis-eQTL fine-mapping support x AD GWAS for priority set and background genes |

### 5. Priority set

| Source | Rule |
|---|---|
| ASE cis imbalance | BH FDR < 0.05 or mash lfsr < 0.05 (every row of the ASE locus summary) |
| DE age x ancestry | the gene hosts a feature at mash lfsr < 0.05 in that region, any layer | 
| DE shortlist | listed in the manuscript shortlist | 

6,258 loci (2,159 / 2,112 / 1,987). Stringency (`support`, `hc_region`, `hc_cross_region`) and the source tags are carried as columns for reporting within strata. Columns that describe GTEx or GWAS support are never selection criteria. 

** Design ** Tier 1 (priority set) = ASE dissection targets, top-100 ASE locus priority, DE manuscript shortlist, ASEnDE shared (primary coloc); Tier 2 = MAGMA interaction sets, WGCNA high-priority modules; Tier 3 = full ASE / DE PSI significant sets (exploratory). Paths and counts of that run: 
[`01_gene_prioritization/README.md`](01_gene_prioritization/README.md). 

### 6. Methods note (GTEx v11)
