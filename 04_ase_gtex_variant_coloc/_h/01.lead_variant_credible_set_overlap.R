#!/usr/bin/env Rscript
## 04_ase_gtex_variant_coloc/01.lead_variant_credible_set_overlap.R
## STUDENT WORKBOOK — ASE lead variants vs GTEx SuSiE credible sets.

suppressPackageStartupMessages({
    library(here)
    # TODO: library(data.table), arrow
})

tissue_map <- c(caudate = "Brain_Caudate_basal_ganglia",
                dlpfc = "Brain_Frontal_Cortex_BA9",
                hippocampus = "Brain_Hippocampus")

# TODO: for each region in names(tissue_map):
#   fread variant_dissection.{region}.tsv.gz
#   filter lead_variant == TRUE (or equivalent column)
#   parse variantID → GTEx variant_id format
#   read SuSiE parquet for gtex_tissue
#   join on variant_id; record pip, cs_id, cs_size
#   define in_credible_set from non-missing cs_id plus pre-specified PIP/CS rule,
#     not pip > 0 alone

# CHECKPOINT: if variant dissection files missing, stop with message to run ASE step 2

# TODO: fwrite ase_gtex_cs_overlap.tsv.gz

message("Variant overlap complete.")
