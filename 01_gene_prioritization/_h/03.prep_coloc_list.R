#!/usr/bin/env Rscript
## 01_gene_prioritization/_h/03.prep_coloc_list.R
## STUDENT WORKBOOK — Prepare lists for module 02 coloc array job.
##
## Outputs (01_gene_prioritization/_m): 
##  tier1_list.txt 
##  background_list.txt
##  coloc_run_list.tsv
## Output will provide the simple text list of Tier 1 genes for colocalization array slurm job and one row per gene x tissue locus to evaluate (Tier 1 + background) numbered by locus_index for one row per gene x tissue locus.
## The arrays run per gene from two list files. 
##

suppressPackageStartupMessages({
  library(here)
  library(data.table)
})

outdir <- here("colocalization/01_gene_prioritization/_m")

run_cols <- c("gene_id_base", "gene_name", "tissue", "gtex_tissue", "target_class", "chrom", "start", "end", "cis_start", "cis_end")

target_loci <- fread(file.path(outdir, "coloc_target_loci.tsv.gz"))
background_loci <- fread(file.path(outdir, "background_target_loci.tsv.gz"))
status_tbl <- fread(file.path(outdir, "tier1_match_status.tsv.gz"), select = c("tier1_gene_id_base", "tissue", "match_status"))

# Guardrails for input check:
stopifnot(
    "tier" %in% names(target_loci),
    all(target_loci$tier == 1L), 
    all(target_loci$target_class == "tier1"),
    all(background_loci$target_class == "background")
    )

# Gene x tissue run list for coloc array:
tier1_runs <- target_loci[, ..run_cols]

stopifnot(!anyDuplicated(status_tbl, by = c("tier1_gene_id_base", "tissue")))

tier1_runs[
  status_tbl, on = .(gene_id_base = tier1_gene_id_base, tissue), match_status := i.match_status
]

n_no_status <- tier1_runs[is.na(match_status), .N]
if (n_no_status > 0L) {
  warning(n_no_status, " Tier 1 gene-tissue rows have no match_status; they will be excluded from enrichment.")
}

# All Tier 1 loci are run, but matched loci used for enrichment.

tier1_runs[
  , in_enrichment := !is.na(match_status) & match_status %like% "^matched"]

background_runs <- background_loci[, ..run_cols]

n_before_dedupe <- nrow(background_runs)
if (nrow(unique(background_runs)) != uniqueN(background_runs, by = c("gene_id_base", "tissue"))) {
    stop("Repeated background gene x tissue rows disagree on locus definition -- check background_target_loci_tsv.gz.")
}
background_runs <- unique(background_runs, by = c("gene_id_base", "tissue"))
message("Background gene x tissue rows: ", n_before_dedupe, " before dedupe, ", nrow(background_runs), " after.")

background_runs[, `:=`(match_status = NA_character_, in_enrichment = TRUE) ]

run_list <- rbindlist(list(tier1_runs, background_runs), use.names = TRUE)

# Given Tier 1 exclusion from background pools, each gene x tissue should only appear once across both sets.
stopifnot(!anyDuplicated(run_list, by = c("gene_id_base", "tissue")))
stopifnot(!anyNA(run_list[, .(gene_id_base, tissue, gtex_tissue, cis_start, cis_end)]))

# Unique Tier 1 first, then tissue and position
setorder(run_list, -target_class, tissue, chrom, start)
run_list[, locus_index := seq_len(.N)]
setcolorder(run_list, "locus_index")

# Gene lists for arrays (one task per gene)
gene_lists <- lapply(c(tier1 = "tier1", background = "background"), function(cl)
  sort(unique(run_list[target_class == cl, gene_id_base])))

# Gene in both lists would be prepped and counted twice
overlap <- intersect(gene_lists$tier1, gene_lists$background)

if (length(overlap) > 0L) {
  stop(length(overlap), " genes appear in both Tier 1 and background lists, e.g. ", paste(head(overlap, 5), collapse = ", "))
}

run_list_file <- file.path(outdir, "coloc_run_list.tsv")
fwrite(run_list, run_list_file, sep = "\t", na = "NA")

message("Coloc run list by target class and tissue:")
print(run_list[, .(n_loci = .N, n_in_enrichment = sum(in_enrichment)), by = .(target_class, tissue)])
message("Wrote ", nrow(run_list), " loci to ", run_list_file)

for (cl in names(gene_lists)) {
  genes <- gene_lists[[cl]]
  stopifnot(length(genes) > 0L, all(grepl("^ENSG[0-9]+$", genes)))
  list_file <- file.path(outdir, paste0(cl, "_list.txt"))
  writeLines(genes, list_file)
  message("Wrote ", length(genes), " unique ", cl, " genes to ", list_file, ". Use --array=1-", length(genes), "%25 for this class.")
}

sessionInfo()