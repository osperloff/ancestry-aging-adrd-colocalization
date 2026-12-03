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
| **B** | `03_sqtl_gwas_coloc/` | GTEx cis-sQTL fine-mapping support x AD GWAS for PSI/usage-host genes |

### 5. Priority set

| Source | Rule |
|---|---|
| ASE cis imbalance | BH FDR < 0.05 or mash lfsr < 0.05 (every row of the ASE locus summary) |
| DE age x ancestry | the gene hosts a feature at mash lfsr < 0.05 in that region, any layer | 
| DE shortlist | listed in the manuscript shortlist | 

6,258 loci (2,159 / 2,112 / 1,987). Stringency (`support`, `hc_region`, `hc_cross_region`) and the source tags are carried as columns for reporting within strata. Columns that describe GTEx or GWAS support are never selection criteria. 

**Design.** Tier 1 (priority set) = ASE dissection targets, top-100 ASE locus priority, DE manuscript shortlist, ASEnDE shared (primary coloc); Tier 2 = MAGMA interaction sets, WGCNA high-priority modules; Tier 3 = full ASE / DE PSI significant sets (exploratory). Paths and counts of that run: 
[`01_gene_prioritization/README.md`](01_gene_prioritization/README.md). 

### 6. Methods note (GTEx v11)

The GTEx v11 files are SuSiE **summary** parquets with credible-set membership/PIP columns, not full SuSiE model objects. The default analysis is therefore framed as GTEx credible-set overlap/fine-mapping support. Running full `coloc.susie` will only be possible once full SuSiE objects or LD-compatible full summary statistics are available and documented. 

Valid color-ready input objects are constructed from full GTEx tissue- and chromosome-specific allpairs parquet files, allowing for `coloc.abf` to identify PP.H4 for module 02 cis-eQTL colocalization support. GTEx genotypes are not available, thus preventing `coloc.susie` against GTEx. 

### 7. Interpretation limits
- GTEx is predominantly EUR and age-agnostic → **orthogonal validation**, not replication of ancestry-specific age interaction.
- Method-specific evidence reported in module specific README.md results: credible-set overlap/PIP support for the default workflow, or PP.H4 ≥ 0.80/≥ 0.90 only for a valid full-color workflow.
- Causal mediation **cannot** be claimed from coloc alone.  

---

## Module map and run order 


```
common/          Shared config, paths, reference snippets
00_inputs/       Validate GTEx assets; prep GTEx + sQTL gene map
01_gene_prioritization/     Build the priority set and matched background
02_ewtl_gaws_coloc/         Analysis A (primary)
03_sqtl_gwas_coloc/         Analysis B (splicing)
06_manuscript_figures/      Figure-ready panels (if hits warrant)
```

**Paths included in directory are only those completed at this stage or directly in the workflow. The directory `common` belongs to HEART-GeN workflow and is in a separate directory. Modules 04 through 05 are in draft mode and not published here. Module 03 is in progress.** 

--- 

## Repo conventions
**(scaffolds provided by mentor via `# TODO` blocks, supporting uniform structure for all lab code)**
- `_h/` - scripts written 
- `_m/` - outputs generated (schemas provided by mentor in template directory)
- SLURM jobs submitted from `_m/` so logs land in `_m/logs/` (not git logged)
- Conda env included in README.md module specific reports

--- 
