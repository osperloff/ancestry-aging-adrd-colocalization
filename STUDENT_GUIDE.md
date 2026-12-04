# Student Guide: GTEx Colocalization Workbook

Welcome. This module teaches locus-level genetic integration using GTEx v11 brain
QTLs and external GWAS, grounded in this project's differential expression, ASE,
and network analyses.

## What you will learn

1. How to define **pre-specified gene tiers** for coloc (avoid circular discovery).
2. How GTEx v11 **SuSiE summary parquets** differ from classic eQTL summary stats.
3. How to evaluate GTEx credible-set overlap/fine-mapping support, and when full
   **`coloc.susie`** is valid.
4. How to interpret credible-set/PIP evidence and optional **PP.H0–H4** without overclaiming causality.
5. How locus-level QTL support complements (does not replace) MAGMA and gene-level GTEx overlap.

## Before you start

### Read first

1. [`README.md`](README.md) — strategy summary
2. [`ase_analysis/tissue_comparison/07_gtex_overlap/README.md`](../ase_analysis/tissue_comparison/07_gtex_overlap/README.md) — prior GTEx overlap results
3. [`differential_expression/README.md`](../differential_expression/README.md) — PSI/splicing-first manuscript framing

### Environment

```bash
source /projects/p32505/opt/miniforge3/etc/profile.d/conda.sh
conda activate /projects/p32505/opt/envs/rnaseq
# Verify packages (install if missing):
Rscript -e 'stopifnot(requireNamespace("coloc", quietly=TRUE))'
Rscript -e 'stopifnot(requireNamespace("arrow", quietly=TRUE))'
```

### External references (required reading)

| Resource | URL / location |
|---|---|
| coloc package vignette | `vignette("coloc", package="coloc")` in R |
| GTEx v11 QTL README | `/projects/b1213/resources/public_data/gtex_v11/README_eQTL_v11.txt` |
| GWAS sumstats catalog | [`common/gwas_traits.tsv`](common/gwas_traits.tsv) (symlink to DE MAGMA) |

---

## Workflow checklist

Complete modules **in order**. Check off each box before moving on.

### Phase 0 — Setup

- [ ] Read strategy sections in root [`README.md`](README.md)
- [ ] Review [`common/coloc_config.yaml`](common/coloc_config.yaml) and [`common/region_tissue_map.yaml`](common/region_tissue_map.yaml)
- [ ] Skim scaffold scripts in each `_h/` directory (look for `# TODO` blocks)

### Phase 1 — Inputs (`00_inputs/`)

- [ ] Run GTEx manifest QC; confirm all 78 brain symlinks resolve
- [ ] Extract or link sQTL phenotype→gene map for matched tissues
- [ ] Harmonize AD GWAS (primary) to GRCh38 `variant_id` format with effect allele, beta/SE, EAF/MAF, and case-control metadata
- [ ] Document sample sizes and build in module README

**Deliverable:** `00_inputs/_m/gtex_manifest.tsv`, `sqtl_gene_map.tsv.gz`, `gwas_coloc/ad.*`

### Phase 2 — Gene lists (`01_gene_prioritization/`)

- [ ] Build Tier 1/2/3 tables from upstream paths (do not tune thresholds post hoc)
- [ ] Add gene coordinates from `inputs/brainseq/counts/gene-annotation.tsv`
- [ ] Create length-matched background set for enrichment (Tier 1 vs background)
- [ ] Write both `coloc_target_loci.tsv.gz` and `background_target_loci.tsv.gz`

**Deliverable:** tier tables + target loci with evidence flags

### Phase 3 — Primary eQTL Locus Support (`02_eqtl_gwas_coloc/`)

- [ ] For each Tier-1 and matched background gene × matched tissue: extract SuSiE credible-set variants
- [ ] Harmonize GWAS variants in cis window (±1 Mb primary)
- [ ] Default: quantify credible-set coverage, shared variants, and top shared GTEx PIP
- [ ] Optional: run `coloc.susie` only with full SuSiE objects or LD-compatible full summary statistics
- [ ] Record method-specific evidence; reserve PP.H0–H4 for valid full-coloc results

**Deliverable:** `coloc_eqtl_gwas_full.tsv.gz`, summary table, exemplar candidates

### Phase 4 — Splicing coloc (`03_sqtl_gwas_coloc/`)

- [ ] Restrict to PSI/usage-host genes (DLPFC-first per manuscript plan)
- [ ] Map sQTL phenotypes to host genes via `sqtl_gene_map.tsv.gz`
- [ ] Repeat credible-set/fine-mapping workflow for sQTL SuSiE summary parquets
- [ ] Compare sQTL vs eQTL support rates among same gene set (interpretation only)

**Deliverable:** `coloc_sqtl_gwas_full.tsv.gz`

### Phase 5 — ASE variant support (`04_ase_gtex_variant_coloc/`)

- [ ] **Prerequisite:** ASE `06_locus_dissection` step 2 (`variant_dissection`) complete
- [ ] Test whether ASE lead variants fall in GTEx SuSiE credible sets
- [ ] Assess allelic-direction concordance at matched variants (extends `07_gtex_overlap`)

**Deliverable:** `ase_gtex_cs_overlap.tsv.gz`, concordance summary

### Phase 6 — Integration (`05_cross_omic_integration/`)

- [ ] Merge fine-mapping/optional coloc results with DE/ASE/WGCNA/MAGMA flags
- [ ] Test enrichment: supported loci in Tier 1 vs evaluated background using the same method
- [ ] Cross-link with `gtex_ase_intersection.tsv.gz`

**Deliverable:** `integrated_coloc_master.tsv.gz`, `coloc_enrichment.tsv`

### Phase 7 — Figures (`06_manuscript_figures/`)

- [ ] Only if Tier-1 supported loci exist: locus panel + enrichment summary
- [ ] Use Nature Neuroscience dimensions from DE `15_manuscript_figures/_h/nn_manuscript_theme.R`
- [ ] Label primary vs exploratory in figure legends

---

## How to use scaffold scripts

Each `_h/*.R` file contains:

- **Header comment** — biological question and I/O paths
- **`# TODO:` blocks** — what you must implement
- **`# HINT:` blocks** — pointers to functions, columns, or repo examples
- **`# CHECKPOINT:` blocks** — sanity checks before proceeding

Do **not** delete TODO blocks until the step passes its checkpoint. Commit working
code to `_h/` following existing repo style (`here::here()`, `data.table`, optparse).

---

## Review criteria (for mentors)

A complete submission should demonstrate:

1. **Pre-specification** — gene tiers frozen before inspecting GTEx/AD locus support
2. **Correct method** — credible-set support by default; full coloc only with valid inputs
3. **Harmonization QC** — variant ID format, strand, allele alignment documented
4. **Conservative language** — "supports", "consistent with"; no causal claims
5. **Traceability** — every table traceable to script + log in `_m/logs/`
6. **Updated README** — each module README filled per checklist template

---

## Common pitfalls

| Pitfall | Fix |
|---|---|
| Treating GTEx SuSiE summary parquets as full SuSiE objects | Use them for credible-set overlap, or obtain valid full-coloc inputs |
| Using `coloc.abf` on GTEx signif_pairs only | Incomplete locus coverage; use SuSiE summaries for CS support |
| Testing Tier 3 then reporting as primary | Tier 3 is exploratory; primary inference = Tier 1 |
| Expecting GTEx to replicate ASE direction | GTEx is age-agnostic; frame as cis-architecture support |
| Ignoring EUR LD reference | Document limitation; do not over-interpret for admixed cohort |
| Circular gene lists | Tiers must come from independent upstream modules |

---

## Getting help

1. Check module README **Troubleshooting** section
2. Compare your output columns to [`templates/`](templates/) schemas
3. Review existing overlap logic: `ase_analysis/.../07_gtex_overlap/_h/01.gtex_allelic_concordance.R`
4. Ask mentor to review checkpoint outputs before scaling to full gene lists
