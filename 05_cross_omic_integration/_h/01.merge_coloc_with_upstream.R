#!/usr/bin/env Rscript
## 05_cross_omic_integration/01.merge_coloc_with_upstream.R
## STUDENT WORKBOOK — unified coloc master table.

suppressPackageStartupMessages({
    library(here)
    # TODO: library(data.table)
})

# TODO: fread eqtl and sqtl CS-support / optional coloc summaries
# TODO: fread gene_tiers, ase_vs_de, gtex_ase_intersection, locus_priority
# TODO: left_join upstream flags by gene_id_base + tissue

# CHECKPOINT: nrow master >= n Tier-1 and evaluated background tests attempted

# TODO: fwrite integrated_coloc_master.tsv.gz

message("Master table written.")
