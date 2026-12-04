# GTEx Colocalization — Student-Guided Module

This directory is a **guided workbook** for colocalization analyses linking BrainSeq
ancestry × aging results to GTEx brain QTLs and ADRD GWAS. It is **not** a finished
pipeline: students implement each step using the module READMEs, scaffold scripts,
and templates provided here.

## Purpose

Test whether genes and loci prioritized by differential expression, ASE, and WGCNA
show **GTEx brain cis-eQTL/sQTL fine-mapping support and overlap ADRD GWAS loci**,
supporting genetically anchored cis-regulatory prioritization beyond gene-set overlap.

**Start here:** [`STUDENT_GUIDE.md`](STUDENT_GUIDE.md)

---

## Biomedical Strategy (summary)

Full rationale and reviewer framing. Implement analyses in the order below; do not
skip the strategy sections in each module README.

### 1. Biological claim

Aging- and ancestry-associated regulatory changes in BrainSeq are expected to
concentrate at loci with independent cis-genetic regulation in GTEx brain tissue and,
for a subset, evidence consistent with shared regulatory and ADRD GWAS locus
architecture under explicit fine-mapping assumptions.

### 2. Primary hypothesis

Among **pre-specified priority genes**, GTEx brain cis-eQTL or cis-sQTL credible-set
support is enriched relative to matched background, and AD GWAS overlap or valid
colocalization evidence is more frequent at loci with study + GTEx QTL support.

### 3. Statistical unit

Gene–locus–tissue–trait (one coloc test per prioritized gene in its cis window,
GTEx-matched brain tissue).

| BrainSeq region | GTEx v11 tissue |
|---|---|
| Caudate | `Brain_Caudate_basal_ganglia` |
| DLPFC | `Brain_Frontal_Cortex_BA9` |
| Hippocampus | `Brain_Hippocampus` |

### 4. Analyses

| ID | Module | Question |
|---|---|---|
| **A** | `02_eqtl_gwas_coloc/` | GTEx cis-eQTL fine-mapping support × AD GWAS for Tier-1 and background genes |
| **B** | `03_sqtl_gwas_coloc/` | GTEx cis-sQTL fine-mapping support × AD GWAS for PSI/usage-host genes |
| **C** | `04_ase_gtex_variant_coloc/` | ASE lead variants vs GTEx SuSiE credible sets |

### 5. Gene tiers (pre-specified)

| Tier | Sources | Use |
|---|---|---|
| **1** | ASE dissection targets, DE manuscript shortlist, ASE∩DE shared | Primary coloc |
| **2** | MAGMA interaction sets, WGCNA high-priority modules | Secondary + enrichment |
| **3** | Full ASE sig / full DE PSI sig | Exploratory only |

See [`01_gene_prioritization/README.md`](01_gene_prioritization/README.md) for exact paths.

### 6. Methods note (GTEx v11)

The GTEx v11 files under [`inputs/gtex/`](../inputs/gtex/) are SuSiE **summary**
parquets with credible-set membership/PIP columns, not full SuSiE model objects.
The default student analysis should therefore be framed as GTEx credible-set
overlap/fine-mapping support. Run full `coloc.susie` only if full SuSiE objects or
LD-compatible full summary statistics are available and documented.

Do **not** run `coloc.abf` on `signif_pairs.parquet` alone, and do **not** treat
PIP/credible-set overlap as equivalent to PP.H4 unless a valid coloc-ready input
object has been constructed.

### 7. Interpretation limits

- GTEx is predominantly EUR and age-agnostic → **orthogonal validation**, not
  replication of ancestry-specific age interaction.
- Report method-specific evidence clearly: credible-set overlap/PIP support for the
  default workflow, or PP.H4 ≥ 0.80/≥ 0.90 only for a valid full-coloc workflow.
- Do **not** claim causal mediation from coloc alone.

---

## Module map and run order

```
common/          Shared config, paths, reference snippets
00_inputs/       Validate GTEx assets; prep GWAS + sQTL gene map
01_gene_prioritization/   Build Tier 1/2/3 target lists
02_eqtl_gwas_coloc/       Analysis A (primary)
03_sqtl_gwas_coloc/       Analysis B (splicing)
04_ase_gtex_variant_coloc/ Analysis C (ASE × GTEx variants)
05_cross_omic_integration/ Merge + enrichment
06_manuscript_figures/    Figure-ready panels (if hits warrant)
```

### Prerequisites (upstream repo outputs)

| Prerequisite | Path |
|---|---|
| ASE locus priority | `ase_analysis/tissue_comparison/06_locus_dissection/_m/locus_priority.tsv.gz` |
| ASE variant dissection (Analysis C) | `ase_analysis/.../06_locus_dissection/_m/variant_dissection.*.tsv.gz` |
| DE manuscript shortlist | `differential_expression/.../07_joint_usage_abundance/_m/prioritization/manuscript_shortlist.tsv` |
| ASE∩DE concordance | `ase_analysis/.../03_cross_model_de/_m/ase_vs_de.by_gene_tissue.tsv.gz` |
| GTEx gene overlap (reference) | `ase_analysis/.../07_gtex_overlap/_m/gtex_ase_intersection.tsv.gz` |
| GWAS trait catalog | `differential_expression/.../13_gwas_magma/_h/gwas_traits.tsv` |
| GTEx brain QTL | `inputs/gtex/*.SuSiE_summary.parquet` |

---

## Repo conventions

- `_h/` — scripts you write (scaffolds provided with `# TODO` blocks)
- `_m/` — outputs you generate (schemas in [`templates/`](templates/))
- Submit SLURM jobs from `_m/` so logs land in `_m/logs/`
- Conda env: `/projects/p32505/opt/envs/rnaseq` (add `coloc`, `arrow` if missing)

---

## Related work in this repo

| Module | Relationship |
|---|---|
| `ase_analysis/.../07_gtex_overlap/` | Gene-level overlap only; Analysis C extends at variant level |
| `differential_expression/.../13_gwas_magma/` | Gene-set enrichment; coloc is locus-resolved complement |
| `network_analysis/wgcna/.../gwas_integration/` | Stub only; coloc lives here |

---

## Out of scope (document only)

- BrainSeq local QTL (`eqtl_analysis/` placeholder)
- TWAS/FUSION genome scan
- 1000G cis-AFD enrichment (future AGENTS.md extension)
- Non-brain GTEx tissues (sensitivity if reviewer-requested)

---

## Recommended manuscript placement

- **Supplement (primary):** Tier-1 fine-mapping support + enrichment vs evaluated background
- **Main figure extension:** 1–3 exemplar loci with AD locus support + ASE + GTEx support
- **Exploratory:** Tier 3 full scans

After completing each module, update its README **Results** section using
[`templates/module_readme_checklist.md`](templates/module_readme_checklist.md).
