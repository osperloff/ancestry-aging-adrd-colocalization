#!/usr/bin/env Rscript
## 05_cross_omic_integration/02.coloc_enrichment.R
## STUDENT WORKBOOK — Tier 1 vs background locus-support enrichment.

suppressPackageStartupMessages({
    library(here)
    # TODO: library(data.table)
})

# TODO: fread integrated_coloc_master and background_genes
# TODO: for qtl_type in c("eqtl", "sqtl"):
#   build 2×2 table supported vs not_supported among tier1/background,
#   using the same support rule for both groups
#   fisher.test; record OR, p, rates

# TODO: fwrite coloc_enrichment.tsv

message("Enrichment table written.")
