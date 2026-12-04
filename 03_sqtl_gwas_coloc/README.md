# 03_sqtl_gwas_coloc: GTEx cis-sQTL × GWAS (Analysis B)

**Status:** Student workbook — **secondary splicing-focused fine-mapping support**.

## Biological Question

Among DE PSI/usage-host genes (DLPFC-first), do GTEx brain **cis-sQTL** credible sets
provide fine-mapping support near AD GWAS loci more often than expected, supporting
a splicing-mechanism layer for disease-genetic prioritization?

## Learning objectives

1. Map sQTL phenotypes to host genes via `sqtl_gene_map.tsv.gz`.
2. Quantify SuSiE credible-set support for sQTL (not eQTL) credible sets.
3. Compare sQTL vs eQTL support rates among the same gene set (interpretation only).

## Prerequisites

- `00_inputs/_m/sqtl_gene_map.tsv.gz`
- `01_gene_prioritization/_m/gene_tiers.tsv.gz`
- DE interaction results with PSI/usage features
- GTEx sQTL SuSiE: `inputs/gtex/{tissue}.v11.sQTLs.SuSiE_summary.parquet`

## Gene selection (pre-specified)

**Primary:** Tier-1 genes that are PSI or usage hosts in **DLPFC** with proj3win LFSR < 0.05.

**Secondary:** Same criteria in Caudate and Hippocampus.

Do not restrict to genes that already show eQTL coloc (avoid double-dipping for enrichment).

## Methods (`_h/`)

Mirror module 02 structure:

| Script | Your task |
|---|---|
| `01.run_coloc_susie.R` | sQTL SuSiE summary × AD GWAS support per host gene × sQTL phenotype |
| `02.summarize_results.R` | CS-support + optional PP.H4 flags |
| `03.exemplar_loci.R` | sQTL-specific exemplars for figures |

## Step-by-step instructions

1. Join Tier-1/2 PSI genes to `sqtl_gene_map` for `Brain_Frontal_Cortex_BA9`.
2. For each host gene, identify sQTL phenotype_ids in cis window.
3. Evaluate credible-set support per phenotype; run full coloc only with valid full-coloc inputs.
4. **Gene-level summary:** choose a primary phenotype rule before running. A max-over-phenotypes
   summary is exploratory unless paired with an explicit multiplicity adjustment.

## Expected outputs

| File | Description |
|---|---|
| `_m/coloc_sqtl_gwas_full.tsv.gz` | Per phenotype coloc |
| `_m/coloc_sqtl_gwas_summary.tsv` | Gene-level summary |
| `_m/exemplar_splicing_loci.tsv` | Figure candidates |

## Run

```bash
cd colocalization/03_sqtl_gwas_coloc/_m
sbatch ../_h/step_1.sh
sbatch ../_h/step_2.sh
```

## Interpretation

- sQTL credible-set support is consistent with an **isoform/splicing mechanism** layer aligned with manuscript PSI story.
- Null sQTL coloc with positive eQTL coloc suggests expression vs splicing divergence.

## Results

_[Fill after completion]_

## Recommended manuscript placement

Main text or supplement depending on strength; pair with DE PSI panels in Fig 3/4.
