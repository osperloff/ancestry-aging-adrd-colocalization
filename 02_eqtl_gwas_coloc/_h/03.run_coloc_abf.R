#!/usr/bin/env Rscript
## Run coloc.abf for one gene across the three primary brain regions.
##
## Usage: 
##  Rscript 03.run_coloc_abf.R <gene_id_base> [tier1|background]
##
## Inputs (Written by 02.prep_coloc_abf.R):
##   _m/abf/<target_class>/<gene_id_base>__manifest.tsv
##   _m/abf/<target_class>/<gene_id_base>__<tissue>__ad_eqtl_shared.tsv.gz
##   00_inputs/_m/gtex_manifest.tsv (GTEx sample size per tissue, n_samples)
##
## Outputs:
##    _m/abf/<target_class>/<gene_id_base>__coloc_abf_summary.tsv
##      one row per manifest gene x tissue, always written; coloc_status = ok or skip
##    _m/abf/<target_class>/<gene_id_base>__coloc_abf_variant_results.tsv.gz
##      per-variant coloc results, written if at least one tissue passed

suppressPackageStartupMessages({
  library(here)
  library(data.table)
  library(yaml)
  library(coloc)
})

strip_ver <- function(x) sub("\\.[0-9]+$", "", x)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L || args[[1]] == "") {
  stop("Usage: Rscript 03.run_coloc_abf.R <gene_id_base> [tier1|background]")
}

gene_id_arg <- strip_ver(trimws(args[[1]]))
target_class_arg <- if (length(args) >= 2L) trimws(args[[2]]) else "tier1"
if (!target_class_arg %chin% c("tier1", "background")) {
  stop("target_class must be tier1 or background. Got: ", target_class_arg)
}

message("Gene: ", gene_id_arg, " | target class: ", target_class_arg)

# Configuration and paths:
paths <- read_yaml(here("colocalization/common/paths.yaml"))
config <- read_yaml(here("colocalization/common/coloc_config.yaml"))

required_paths <- c("eqtl_gwas_abf_dir", "gtex_manifest")
missing_paths <- setdiff(required_paths, names(paths$colocalization))
if (length(missing_paths) > 0L) {
  stop("Missing paths.yaml keys under colocalization: ", paste(missing_paths, collapse = ", "))
}

required_config <- c("abf_p1", "abf_p2", "abf_p12", "primary_trait", "pp_h4_strong")

missing_config <- setdiff(required_config, names(config))
if (length(missing_config) > 0L) {
  stop("Missing coloc_config.yaml keys: ", paste(missing_config, collapse = ", "))
}

p1 <- as.numeric(config$abf_p1)
p2 <- as.numeric(config$abf_p2)
p12 <- as.numeric(config$abf_p12)

pp_h4_strong <- as.numeric(config$pp_h4_strong)
trait_id <- as.character(config$primary_trait)

config_numbers <- c(abf_p1 = p1, abf_p2 = p2, abf_p12 = p12, pp_h4_strong = pp_h4_strong)
bad_numbers <- names(config_numbers)[!is.finite(config_numbers)]
if (length(bad_numbers) > 0L) {
    stop("coloc_config.yaml values are missing or not numeric: ", paste(bad_numbers, collapse = ", "))
}

message("Priors: p1 = ", p1, ", p2 = ", p2, ", p12 = ", p12, " | PP.H4 threshold: ", pp_h4_strong)

run_dir <- here(paths$colocalization$eqtl_gwas_abf_dir, target_class_arg)
manifest_file <- file.path(run_dir, paste0(gene_id_arg, "__manifest.tsv"))
if (!file.exists(manifest_file)) {
  stop("Manifest does not exist (check manifest path name for successful prep run): ", manifest_file)
}

# Check that only eQTL rows are used from manifest.
gtex_manifest_file <- here(paths$colocalization$gtex_manifest)
if (!file.exists(gtex_manifest_file)) {
  stop("GTEx manifest not found: ", gtex_manifest_file)
}

gtex_n_tbl <- fread(gtex_manifest_file, select = c("tissue", "file_type", "n_samples"))
gtex_n_tbl <- unique(gtex_n_tbl[file_type %like% "^eqtl" & !is.na(n_samples), .(tissue, n_samples)])
if (anyDuplicated(gtex_n_tbl$tissue)) {
  stop("gtex_manifest.tsv has conflicting eQTL n_samples values for at least one tissue")
}

# Gene manifest
manifest <- fread(manifest_file)

required_manifest_cols <- c("gene_id_base", "gene_name", "target_class", "tissue", "gtex_tissue", "prep_status", "overlap_pass", "coloc_input_file", "min_shared_variants", "n_eqtl_variants", "n_gwas_variants", "n_shared_variants", "shared_variant_fraction")
missing_manifest_cols <- setdiff(required_manifest_cols, names(manifest))
if (length(missing_manifest_cols) > 0L) {
  stop("Manifest is missing columns: ", paste(missing_manifest_cols, collapse = ", "))
}
if (!all(manifest$target_class == target_class_arg)) {
  stop("Manifest target_class does not match argument: ", target_class_arg)
}
if (!all(manifest$gene_id_base == gene_id_arg)) {
    stop("Manifest gene_id_base does not match argument: ", gene_id_arg)
}

base_cols <- c("gene_id_base", "gene_name", "target_class", "tissue", "gtex_tissue", "prep_status", "n_eqtl_variants", "n_gwas_variants", "n_shared_variants", "shared_variant_fraction")

summary_list <- vector("list", nrow(manifest))
variant_list <- vector("list", nrow(manifest))

# One pass per manifest row: run coloc or record why failed
for (i in seq_len(nrow(manifest))) {
  current <- manifest[i]
  current_tissue <- current$tissue[[1]]
  current_gtex_tissue <- current$gtex_tissue[[1]]
  row <- current[, ..base_cols]

  skip_row <- function(reason) {
    message("Skipping ", current_tissue, ": ", reason)
    copy(row)[, coloc_status := reason]
  }

  message("\nProcessing: ", gene_id_arg, " (", current$gene_name[[1]], ") | ", current_tissue)

  # Prep stage failures (gene_not_in_tissue, insufficient_overlap) carry through as the status
  if (current$prep_status[[1]] != "ok" || !isTRUE(current$overlap_pass[[1]])) {
    skip_reason <- if (current$prep_status[[1]] != "ok") current$prep_status[[1]] else "insufficient_overlap"
    summary_list[[i]] <- skip_row(skip_reason)
    next
  }

  input_file <- current$coloc_input_file[[1]]
  if (is.na(input_file) || !file.exists(input_file)) {
    summary_list[[i]] <- skip_row("missing_coloc_input_file")
    next
  }

  # Missing sample size can affect every gene and will need review. Number pulled from gtex_manifest for accuracy / consistency.
  gtex_n <- gtex_n_tbl[tissue == current_gtex_tissue, n_samples]
  if (length(gtex_n) != 1L || !is.finite(gtex_n) || gtex_n <= 1) {
    stop("Missing or invalid n_samples in gtex_manifest.tsv for: ", current_gtex_tissue)
  }
  
  gtex_n <- as.integer(gtex_n)

  shared <- as.data.table(arrow::read_tsv_arrow(input_file))
  shared <- shared[
    !is.na(variant_key) & variant_key != "" &
    is.finite(position) &
    is.finite(gwas_beta) & is.finite(gwas_se) & gwas_se > 0 &
    is.finite(eqtl_beta) & is.finite(eqtl_se) & eqtl_se > 0 &
    is.finite(eqtl_maf) & eqtl_maf > 0 & eqtl_maf <= 0.5
  ]

  if(anyDuplicated(shared$variant_key)) {
    summary_list[[i]] <- skip_row("duplicate_shared_variants")
    next
  }
  if (nrow(shared) < as.integer(current$min_shared_variants[[1]])) {
    summary_list[[i]] <- skip_row("too_few_complete_variants")
    next
  }

  gwas_dataset <- list(
    beta = shared$gwas_beta, varbeta = shared$gwas_se^2,
    snp = shared$variant_key, position = as.integer(shared$position), 
    type = "cc"
  )

  eqtl_dataset <- list(
    beta = shared$eqtl_beta, varbeta = shared$eqtl_se^2,
    snp = shared$variant_key, position = as.integer(shared$position),
    MAF = shared$eqtl_maf, N = gtex_n,
    type = "quant"
  )

  coloc_result <- tryCatch({
    coloc::check_dataset(gwas_dataset, suffix = "_gwas")
    coloc::check_dataset(eqtl_dataset, suffix = "_eqtl")
    coloc::coloc.abf(dataset1 = gwas_dataset, dataset2 = eqtl_dataset,
    p1 = p1, p2 = p2, p12 = p12)
  }, error = function(e) e)

  if (inherits(coloc_result, "error")) {
    summary_list[[i]] <- skip_row("coloc_error")[, coloc_error_message := conditionMessage(coloc_result)]
    next
  }

  pp <- as.list(coloc_result$summary)
  variants <- as.data.table(coloc_result$results)
  top <- variants[which.max(SNP.PP.H4)]

  summary_list[[i]] <- copy(row)[, `:=`(
    coloc_status = "ok",
    gtex_sample_size = gtex_n,
    nsnps = pp$nsnps,
    PP.H0.abf = pp$PP.H0.abf,
    PP.H1.abf = pp$PP.H1.abf,
    PP.H2.abf = pp$PP.H2.abf,
    PP.H3.abf = pp$PP.H3.abf,
    PP.H4.abf = pp$PP.H4.abf,
    PP.H3_plus_H4 = pp$PP.H3.abf + pp$PP.H4.abf,
    top_snp = top$snp,
    top_snp_pp_h4 = top$SNP.PP.H4
  )]

  variants[, `:=`(
    gene_id_base = gene_id_arg, gene_name = current$gene_name[[1]],
    target_class = target_class_arg, tissue = current_tissue,
    gtex_tissue = current_gtex_tissue, trait_id = trait_id)]
  setcolorder(variants, c("gene_id_base", "gene_name", "target_class", "tissue", "gtex_tissue", "trait_id"))
  variant_list[[i]] <- variants

  message("coloc.abf ok: nsnps = ", pp$nsnps, " | PP.H4 = ", round(pp$PP.H4.abf, 3))
}

# Combine and label
summary <- rbindlist(summary_list, use.names = TRUE, fill = TRUE)
stopifnot(nrow(summary) == nrow(manifest))

summary[, `:=`(
  trait_id = trait_id,
  method = "coloc_abf",
  prior_p1 = p1,
  prior_p2 = p2,
  prior_p12 = p12,
  pp_h4_strong_threshold = pp_h4_strong
)]

numeric_result_cols <- c("gtex_sample_size", "nsnps", "PP.H0.abf", "PP.H1.abf", "PP.H2.abf", "PP.H3.abf", "PP.H4.abf", "PP.H3_plus_H4", "top_snp_pp_h4")
for (col in setdiff(numeric_result_cols, names(summary))) {
  summary[, (col) := NA_real_]
}
if (!"top_snp" %in% names(summary)) summary[, top_snp := NA_character_]
summary[, `:=`(
  pp80 = fifelse(coloc_status == "ok", PP.H4.abf >= pp_h4_strong, NA)
)]

first_cols <- c("gene_id_base", "gene_name", "target_class", "trait_id", "tissue", "gtex_tissue", "method", "coloc_status", "pp80")
setcolorder(summary, c(first_cols, setdiff(names(summary), first_cols)))

summary_file <- file.path(run_dir, paste0(gene_id_arg, "__coloc_abf_summary.tsv"))
fwrite(summary, summary_file, sep = "\t", na = "NA")
message("\nSummary written: ", summary_file)

variant_results <- rbindlist(variant_list, use.names = TRUE, fill = TRUE)
if (nrow(variant_results) > 0L) {
  variant_file <- file.path(run_dir, paste0(gene_id_arg, "__coloc_abf_variant_results.tsv.gz"))
  fwrite(variant_results, variant_file, sep = "\t", na = "NA")
  message("Variant results written: ", variant_file)

}
print(summary[, .N, by = coloc_status])
print(summary[coloc_status == "ok", .(tissue, nsnps, PP.H3.abf, PP.H4.abf, top_snp, top_snp_pp_h4, pp80)])

sessionInfo()