#!/usr/bin/env Rscript
## 06_manuscript_figures/02.enrichment_summary.R
## STUDENT WORKBOOK — Tier 1 vs background enrichment plot.

suppressPackageStartupMessages({
    library(here)
    # TODO: library(ggplot2), data.table
})

figdir <- here("colocalization/06_manuscript_figures/_m/figures")

# TODO: fread coloc_enrichment.tsv
# TODO: bar or point plot of supported rate_query vs rate_background with Fisher p annotation

# TODO: ggsave PDF + PNG

message("Enrichment figure saved.")
