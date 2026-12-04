#!/usr/bin/env Rscript
## Combine per-gene coloc.abf outputs from the tier1 or background array run into single tables.
##
## Run this after full 03.run_coloc_abf.R array has finished for all genes.
##
## Usage:
##      Rscript 04.combine_coloc_abf.R [tier1|background]
##
## Inputs (one set per gene, written by 03.run_coloc_abf.R):
##  _m/abf/<target_class>/<gene_id_base>__coloc_abf_summary.tsv    (one row per gene-tissue, including skipped loci)
##  01_gene_prioritization/_m/coloc_target_loci.tsv.gz or background_target_loci.tsv.gz
##
## Outputs: 
##  _m/abf/<target_class>_coloc_abf_summary_combined.tsv     (all coloc.abf results across all genes/tissues)
##  _m/abf/<target_class>_coloc_abf_missing_loci.tsv          (expected loci with no summary row; written only if missing)
##

suppressPackageStartupMessages({
    library(here)
    library(data.table)
    library(yaml)
})

args <- commandArgs(trailingOnly = TRUE)
target_class_arg <- if (length(args) >= 1L) trimws(args[[1]]) else "tier1"
if (!target_class_arg %chin% c("tier1", "background")) {
    stop("target_class must be tier1 or background. Got: ", target_class_arg)
}

message("Combining coloc.abf summaries for target class: ", target_class_arg)

# Paths from the shared registry
paths <- read_yaml(here("colocalization/common/paths.yaml"))

required_paths <- c("eqtl_gwas_abf_dir", "coloc_targets", "background_targets")
missing_paths <- setdiff(required_paths, names(paths$colocalization))
if (length(missing_paths) > 0L) {
    stop("Missing paths.yaml key under colocalization: ", paste(missing_paths, collapse = ", "))
}

abf_dir <- here(paths$colocalization$eqtl_gwas_abf_dir)
run_dir <- file.path(abf_dir, target_class_arg)
targets_file <- switch(target_class_arg,
    tier1 = here(paths$colocalization$coloc_targets),
    background = here(paths$colocalization$background_targets))

if (!dir.exists(run_dir)) {
    stop("Run directory does not exist: ", run_dir)
}

if (!file.exists(targets_file)) {
    stop("Target loci file does not exist: ", targets_file)
}

message("Scanning for per-gene summary files in: ", run_dir)

summary_files <- list.files(run_dir, pattern = "__coloc_abf_summary\\.tsv$", full.names = TRUE)

message("Found ", length(summary_files), " per-gene summary files.")

if (length(summary_files) == 0L) {
    stop("No summary files found. Check that the 03.run_coloc_abf.R array has completed for class: ", target_class_arg)
}

# Read every per-gene summary. Collect failed files and script stops. 
summary_list <- vector("list", length(summary_files))
failed_files <- character(0)

for (i in seq_along(summary_files)) {
    current_file <- summary_files[[i]]
    current_summary <- tryCatch(fread(current_file), error = function(e) {
        message("Failed to read: ", current_file, " -- ", conditionMessage(e))
        NULL
    })
    if (is.null(current_summary)) {
        failed_files <- c(failed_files, current_file)
    } else {
        summary_list[[i]] <- current_summary
    }
}

if (length(failed_files) > 0L) {
    stop(length(failed_files), " summary file(s) could not be read. First: ", failed_files[[1]])
}

combined_summary <- rbindlist(summary_list, use.names = TRUE, fill = TRUE)

required_summary_cols <- c("gene_id_base", "gene_name", "target_class", "tissue", "coloc_status", "pp80", "PP.H4.abf")
missing_summary_cols <- setdiff(required_summary_cols, names(combined_summary))
if (length(missing_summary_cols) > 0L) {
    stop("Combined summary is missing columns: ", paste(missing_summary_cols, collapse = ", "))
}

if (!all(combined_summary$target_class == target_class_arg)) {
    stop("Summary files in ", run_dir, " contain a target_class other than: ", target_class_arg)
}

if (anyDuplicated(combined_summary, by = c("gene_id_base", "tissue"))) {
    stop("Combined summary has more than one row for at least one gene x tissue locus.")
}

# All per-gene files must come from one run configuration (same trait, priors and PP.H4 threshold)
setting_cols <- intersect(c("trait_id", "prior_p1", "prior_p2", "prior_p12", "pp_h4_strong_threshold"), names(combined_summary))
run_settings <- unique(combined_summary[, ..setting_cols])
if (nrow(run_settings) != 1L) {
    print(run_settings)
    stop("Per-gene summaries were produced with more than one set of priors/thresholds. Rerun the array so all genes use the current config.")
}

message("Combined summary rows: ", nrow(combined_summary), 
" across ", uniqueN(combined_summary$gene_id_base), " genes.")

# Completeness check against module 01 target loci
expected_loci <- unique(fread(targets_file, select = c("gene_id_base", "tissue")))

missing_loci <- expected_loci[!combined_summary, on = c("gene_id_base", "tissue")]
unexpected_loci <- combined_summary[!expected_loci, on = c("gene_id_base", "tissue"), .(gene_id_base, tissue)]

message("Expected loci: ", nrow(expected_loci), 
    " | missing: ", nrow(missing_loci), 
    " | not in target file: ", nrow(unexpected_loci))

if (nrow(unexpected_loci) > 0L) {
    print(unexpected_loci[1:min(.N, 20L)])
    stop("Combined summary contains loci that are not in the target file.")
}

missing_file <- file.path(abf_dir, paste0(target_class_arg, "_coloc_abf_missing_loci.tsv"))
if (nrow(missing_loci) > 0L) {
    fwrite(missing_loci, missing_file, sep = "\t", na = "NA")
    stop(nrow(missing_loci), " expected loci (", uniqueN(missing_loci$gene_id_base), " genes) have no summary row. List written to: ", missing_file, 
    " -- rerun array tasks and recombine.")
}
if (file.exists(missing_file)) {
    file.remove(missing_file)
    message("Removed missing-loci list from an earlier run: ", missing_file)
}

# Write combined table: strongest colocalization first x tissue
setorder(combined_summary, tissue, -PP.H4.abf, na.last = TRUE)

combined_summary_file <- file.path(abf_dir, paste0(target_class_arg, "_coloc_abf_summary_combined.tsv"))
fwrite(combined_summary, combined_summary_file, sep = "\t", na = "NA")
message("Combined summary written: ", combined_summary_file)

# Report 
message("\nLoci by tissue and coloc_status:")
print(combined_summary[, .N, keyby = .(tissue, coloc_status)])

message("\nLoci that ran coloc.abf, by tissue and pp80:")
print(combined_summary[coloc_status == "ok", .N, keyby = .(tissue, pp80)])

n_coloc_error <- combined_summary[coloc_status == "coloc_error", .N]
if (n_coloc_error > 0L) {
    message("\nWARNING: ", n_coloc_error, " loci have coloc_status = coloc_error. Messages:")
    if ("coloc_error_message" %in% names(combined_summary)) {
        print(combined_summary[coloc_status == "coloc_error", .N, by = coloc_error_message])
    }
}

message("\nLoci passing the PP.H4 threshold:")
print(combined_summary[coloc_status == "ok" & pp80 == TRUE,
.(gene_name, gene_id_base, tissue, nsnps, PP.H3.abf, PP.H4.abf, top_snp)])

sessionInfo()
message("\nAggregation complete for class: ", target_class_arg)