#!/usr/bin/env Rscript
## 04_ase_gtex_variant_coloc/02.allelic_direction_concordance.R
## STUDENT WORKBOOK — allelic direction at matched ASE × GTEx variants.
## Fulfills deferred check from 07_gtex_overlap/01.gtex_allelic_concordance.R

suppressPackageStartupMessages({
    library(here)
    # TODO: library(data.table)
})

overlap_file <- here("colocalization/04_ase_gtex_variant_coloc/_m/ase_gtex_cs_overlap.tsv.gz")

# TODO: fread overlap table
# TODO: for variants with both ASE and GTEx effect estimates:
#   align ASE tested allele/local ancestry direction to GTEx ALT/ref effect orientation
#   record any sign flips, unresolved strand/allele mismatches, and palindromic exclusions
#   concordant = sign(aligned_ase_effect) == sign(gtex_afc or gtex_slope)
# TODO: summarize rate by tissue, by in_credible_set

# HINT: compare to gene-level concordance in 07_gtex_overlap README (~0.50)

# TODO: fwrite ase_gtex_allelic_concordance.tsv

message("Concordance summary written.")
