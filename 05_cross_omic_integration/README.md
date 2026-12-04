# 05_cross_omic_integration: Merge Coloc with Upstream Evidence

**Status:** Student workbook — synthesis module (run after 02–04).

## Biological Question

Are fine-mapping-supported loci **enriched** among Tier-1 priority genes vs matched
background, and do they intersect coherently with DE, ASE, WGCNA, and prior GTEx overlap?

## Learning objectives

1. Build a single master table linking CS support/optional PP.H4 to upstream evidence flags.
2. Test enrichment of supported loci (Tier 1 vs evaluated background).
3. Interpret results in context of null MAGMA AD gene-set enrichment.

## Prerequisites

- Modules 02–03 summaries (04 optional but recommended)
- `01_gene_prioritization/_m/background_genes.tsv.gz`
- `ase_analysis/.../07_gtex_overlap/_m/gtex_ase_intersection.tsv.gz`

## Methods (`_h/`)

| Script | Your task |
|---|---|
| `01.merge_coloc_with_upstream.R` | Join eQTL + sQTL coloc with DE/ASE/WGCNA/MAGMA flags |
| `02.coloc_enrichment.R` | Fisher test: supported loci in Tier 1 vs evaluated background |

## Step-by-step instructions

### Step 1 — Master table

Merge on `gene_id_base` + `tissue`:

| Flag source | Columns to add |
|---|---|
| ASE | ase_sig, ase_lfsr, dissection_target |
| DE | de_sig, feature_type (PSI/usage), peak_pm |
| ASE∩DE | ase_de_class |
| GTEx overlap | gtex_egene_overlap |
| WGCNA | wgcna_module, high_priority_module |
| Coloc A/B | CS support metrics, optional PP.H4 eqtl/sqtl, support flags |

### Step 2 — Enrichment

For eQTL and sQTL separately:

```
Contingency table:
                supported      not supported
Tier 1 query          a               b
Background            c               d
```

Report Fisher exact OR and rate difference.

## Expected outputs

| File | Description |
|---|---|
| `_m/integrated_coloc_master.tsv.gz` | Unified table |
| `_m/coloc_enrichment.tsv` | Enrichment statistics |

## Run

```bash
cd colocalization/05_cross_omic_integration/_m
sbatch ../_h/step_1.sh
```

## Interpretation

- Enrichment supports **prior-informed** locus prioritization; absence does not invalidate single strong loci.
- Cross-link null MAGMA AD result: locus coloc is complementary evidence.

## Results

_[Fill after completion]_

## Recommended manuscript placement

Supplement table + integration paragraph in Discussion.
