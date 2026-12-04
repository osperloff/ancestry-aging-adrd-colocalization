# 04_ase_gtex_variant_coloc: ASE Lead Variants × GTEx SuSiE (Analysis C)

**Status:** Student workbook — variant-level extension of `07_gtex_overlap`.

## Biological Question

Do ASE **lead phased variants** fall within GTEx brain eQTL **SuSiE credible sets**,
and does allelic direction concordance improve over gene-level eGene overlap (~50%)?

## Learning objectives

1. Link ASE variant dissection outputs to GTEx SuSiE PIPs and credible set IDs.
2. Test credible-set membership (not full coloc) for ASE top loci.
3. Assess allelic-direction concordance at harmonized variants.

## Prerequisites

**Required:** ASE variant dissection complete:
```
ase_analysis/tissue_comparison/06_locus_dissection/_m/variant_dissection.{caudate,dlpfc,hippocampus}.tsv.gz
```

If missing, run `ase_analysis/.../06_locus_dissection/_h/step_2.sh` first.

Also read prior overlap results:
[`ase_analysis/.../07_gtex_overlap/README.md`](../../ase_analysis/tissue_comparison/07_gtex_overlap/README.md)

## Methods (`_h/`)

| Script | Your task |
|---|---|
| `01.lead_variant_credible_set_overlap.R` | lead_variant ∈ GTEx cs_id? |
| `02.allelic_direction_concordance.R` | Compare ASE AFR fraction direction vs GTEx aFC/slope |

## Step-by-step instructions

### Step 1 — Credible set overlap

1. Load lead variants (`lead_variant == TRUE`) from variant_dissection per tissue.
2. Map variant IDs to GTEx `variant_id` format (may need chr/pos/ref/alt parsing).
3. Join to SuSiE summary on variant_id + matched gtex_tissue + gene.
4. Record `in_credible_set` using non-missing `cs_id` plus the pre-specified PIP/CS rule;
   do not use `pip > 0` alone as evidence.

### Step 2 — Direction concordance

1. For overlapping variants, align alleles first: document the ASE tested allele/local
   ancestry direction, GTEx ALT/ref effect orientation, strand, and any sign flips.
2. For harmonized variants, compare sign(ASE effect) vs sign(GTEx afc or slope).
3. Report concordance rate overall and among credible-set hits only.
4. Compare to gene-level ~0.50 from `07_gtex_overlap` — interpret cautiously.

## Expected outputs

| File | Description |
|---|---|
| `_m/ase_gtex_cs_overlap.tsv.gz` | Variant-level overlap table |
| `_m/ase_gtex_allelic_concordance.tsv` | Summary rates by tissue |

## Run

```bash
cd colocalization/04_ase_gtex_variant_coloc/_m
sbatch ../_h/step_1.sh
sbatch ../_h/step_2.sh
```

## Interpretation limits

- GTEx is age-agnostic; ASE tests age × local-ancestry interaction.
- Concordance > 0.5 supports shared cis variant; ~0.5 does not invalidate ASE.

## Results

_[Fill after completion]_

## Recommended manuscript placement

Supplement (extends ST8 / Fig S3 GTEx overlap); cite as orthogonal variant-level check.
