#!/usr/bin/env Rscript
## 03_sqtl_gwas_coloc/01.run_coloc_susie.R
## STUDENT WORKBOOK — Analysis B: GTEx sQTL SuSiE summary × GWAS support.

suppressPackageStartupMessages({
    library(here)
    # TODO: library(data.table), arrow, coloc
})

# TODO: load sqtl_gene_map, gene_tiers, de_interaction_results (PSI/usage, DLPFC-first)
# TODO: define gene set per README (pre-specified before coloc)

# TODO: for each host gene × gtex_tissue:
#   open sQTL SuSiE parquet: {tissue}.v11.sQTLs.SuSiE_summary.parquet
#   filter phenotype_ids mapped to gene
#   harmonize GWAS in cis window
#   compute CS coverage, shared variants, and top shared PIP per phenotype_id
#   run coloc.susie only if full SuSiE objects or LD-compatible full summary stats exist

# HINT: multiple sQTL phenotypes per gene — document aggregation rule in README before running;
#   max-over-phenotypes is exploratory unless multiplicity is handled explicitly

# TODO: fwrite coloc_sqtl_gwas_full.tsv.gz

message("sQTL coloc pilot on 1 DLPFC PSI gene before full loop.")
