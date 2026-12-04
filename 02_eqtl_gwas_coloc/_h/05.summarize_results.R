#!/usr/bin/env Rscript
## 02_eqtl_gwas_coloc/05.summarize_results.R
## Analysis A summary: merge credible-set overlap (01.cs_overlap.R) with coloc.abf results (04.combine_coloc_abf.R) and flag support per locus. 
##
##  Usage (rnaseq environment):
##      Rscript 05.summarize_results.R
##
##  Inputs:
##      coloc_eqtl_gwas_full.tsv.gz
##      abf/tier1_coloc_abf_summary_combined.tsv
##      abf/background_coloc_abf_summary_combined.tsv
##
##  Outputs:
##      coloc_eqtl_gwas_summary.tsv
##      coloc_eqtl_gwas_summary_counts.tsv
##      coloc_eqtl_gwas_merged.tsv.gz
##      coloc_eqtl_gwas_abf_family_counts.tsv

suppressPackageStartupMessages({
    library(here)
    library(data.table)
    library(yaml)
})

# Configure file paths from paths.yaml and set threshold from coloc_config.yaml
paths <- read_yaml(here("colocalization/common/paths.yaml"))
config <- read_yaml(here("colocalization/common/coloc_config.yaml"))

required_paths <- c("eqtl_gwas_full", "eqtl_gwas_summary", "eqtl_gwas_abf_dir")
missing_paths <- setdiff(required_paths, names(paths$colocalization))
if (length(missing_paths) > 0L) {
    stop("Missing paths.yaml keys under colocalization: ", paste(missing_paths, collapse = ", "))
}

required_config <- c("primary_trait", "pip_support_threshold", "credible_set_coverage_min")
missing_config <- setdiff(required_config, names(config))
if (length(missing_config) > 0L) {
    stop("Missing coloc_config.yaml keys: ", paste(missing_config, collapse = ", "))
}

primary_trait_id <- as.character(config$primary_trait)
pip_support_threshold <- as.numeric(config$pip_support_threshold)
credible_set_coverage_min <- as.numeric(config$credible_set_coverage_min)
if (!is.finite(pip_support_threshold) || !is.finite(credible_set_coverage_min)) {
    stop("coloc_config.yaml pip_support_threshold and credible_set_coverage_min must be numbers.")
}

full_file <- here(paths$colocalization$eqtl_gwas_full)
summary_file <- here(paths$colocalization$eqtl_gwas_summary)
outdir <- dirname(summary_file)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

abf_dir <- here(paths$colocalization$eqtl_gwas_abf_dir)
abf_tier1_file <- file.path(abf_dir, "tier1_coloc_abf_summary_combined.tsv")
abf_background_file <- file.path(abf_dir, "background_coloc_abf_summary_combined.tsv")

if (!file.exists(full_file)) stop("CS-overlap results not found: ", full_file)
if (!file.exists(abf_tier1_file)) stop("Tier 1 combined coloc.abf summary not found: ", abf_tier1_file)

full_results <- fread(full_file)
message("CS-overlap results: ", nrow(full_results), " rows, ", ncol(full_results), " columns from ", full_file)

# Safeguards to ensure proper file order and prevent duplicate loci.
required_full_cols <- c("gene_id_base", "gene_name", "tissue", "target_class", "trait_id", "support_status", "analysis_method", "susie_support", "max_gtex_pip", "min_credible_set_coverage", "gwas_locus_support")
missing_full_cols <- setdiff(required_full_cols, names(full_results))
if (length(missing_full_cols) > 0L) {
    stop("CS-overlap results are missing columns: ", paste(missing_full_cols, collapse = ", "))
}

if (anyDuplicated(full_results, by = c("gene_id_base", "tissue", "trait_id"))) {
    stop("Duplicate gene_id_base/tissue/trait combinations found in CS-overlap results.")
}

message("Loci by target class and support_status:")
print(full_results[, .N, keyby = .(target_class, support_status)])

# Read combined coloc.abf summaries
abf_results <- fread(abf_tier1_file)
message("Tier 1 coloc.abf summary: ", nrow(abf_results), " rows from ", abf_tier1_file)

# Include background into read with Tier 1
background_abf_available <- file.exists(abf_background_file)
if (background_abf_available) {
    abf_background <- fread(abf_background_file)
    message("Background coloc.abf summary: ", nrow(abf_background), " rows from ", abf_background_file)
    abf_results <- rbindlist(list(abf_results, abf_background), use.names = TRUE, fill = TRUE)
} else {
    message("Background coloc.abf summary not found; background loci will have no abf columns: ", abf_background_file)
}

# Add columns to abf results summary and check for missing
pp_cols <- c("PP.H0.abf", "PP.H1.abf", "PP.H2.abf", "PP.H3.abf", "PP.H4.abf")
abf_keep_cols <- c("gene_id_base", "tissue", "trait_id", "target_class", "coloc_status", "nsnps", pp_cols, "pp80", "pp_h4_strong_threshold", "top_snp", "top_snp_pp_h4")
missing_abf_cols <- setdiff(abf_keep_cols, names(abf_results))
if (length(missing_abf_cols) > 0L) {
    stop("Combined coloc.abf summary is missing columns: ", paste(missing_abf_cols, collapse = ", "))
}

abf_results <- abf_results[, ..abf_keep_cols]

# renamed abf status to deter confusion with support_status after merge
setnames(abf_results, 
    c("coloc_status", "top_snp", "top_snp_pp_h4"),
    c("abf_status", "abf_top_snp", "abf_top_snp_pp_h4"))

# Add target class to merge keys
merge_keys <- c("gene_id_base", "tissue", "trait_id", "target_class")
if (anyDuplicated(abf_results, by = merge_keys)) {
    stop("Duplicate gene_id_base/tissue/trait/target_class combinations found in the coloc.abf summary.")
}
n_before <- nrow(full_results)

full_results <- merge(full_results, abf_results, by = merge_keys, all.x = TRUE, sort = FALSE)
stopifnot(nrow(full_results) == n_before)

# Check that both tier 1 and background available
classes_with_abf <- if (background_abf_available) c("tier1", "background") else "tier1"
n_unmatched <- full_results[target_class %chin% classes_with_abf & is.na(abf_status), .N]
if (n_unmatched > 0L) {
    print(full_results[target_class %chin% classes_with_abf & is.na(abf_status),
    .(gene_id_base, gene_name, tissue, target_class)][1:min(.N, 20L)])
    stop(n_unmatched, " loci have no coloc.abf row. Check for completed combine and matching target files.")
}
message("\nLoci by target class and abf_status: ")
print(full_results[, .N, keyby = .(target_class, abf_status)])

message("Loci with a coloc.abf posterior: ", sum(!is.na(full_results$PP.H4.abf)), " of ", nrow(full_results))

# Check that posteriors sum up to 1 for coloc.abf results
pp_sums <- full_results[!is.na(PP.H4.abf), rowSums(.SD), .SDcols = pp_cols]
if (any(abs(pp_sums - 1) > 1e-6)) {
    warning("Some PP.H0-H4.abf rows do not sum to 1 - check combined coloc.abf summary.")
}

# Create support flags from coloc_status to support_status
full_results[, summary_status := fifelse(
    support_status == "cs_overlap_complete", "ok", support_status)]

# Add credible set support threshold and coverage of every credible set by GWAS variants. Shows fine-mapped eQTL signal is testable against GWAS.
full_results[, cs_supported := (
    analysis_method == "cs_overlap" &
    susie_support == TRUE &
    !is.na(max_gtex_pip) &
    max_gtex_pip >= pip_support_threshold &
    !is.na(min_credible_set_coverage) &
    min_credible_set_coverage >= credible_set_coverage_min
)]

# Add new flag for credible-set support at locus for genome-wide significant GWAS variant in cis window
full_results[, cs_supported_at_gwas_locus := cs_supported & gwas_locus_support %in% TRUE]

# Fixed 0.90 flag from workbook guidance; NA where coloc.abf did not run
full_results[, pp90 := fifelse(abf_status %in% "ok", PP.H4.abf >= 0.90, NA)]

# Evidence tier is computed for all loci and pp80 comes from configuration and coloc.abf run. Show NA where coloc.abf did not run.
full_results[, evidence_tier := fcase(
    cs_supported & pp80 %in% TRUE, "cs_and_pp80",
    cs_supported & !(pp80 %in% TRUE), "cs_only",
    !cs_supported & pp80 %in% TRUE, "pp80_only",
    default = "neither"
)]

merged_file <- file.path(outdir, "coloc_eqtl_gwas_merged.tsv.gz")
fwrite(full_results, merged_file, sep = "\t", na = "NA")
message("\nMerged table written: ", merged_file, " (", nrow(full_results), " rows)")

# Redraft coloc valid primary results by target class
primary_results <- full_results[
    summary_status == "ok" &
    target_class == "tier1" &
    trait_id == primary_trait_id
]

message("\nPrimary Tier 1 ", primary_trait_id, " results contain ", nrow(primary_results), " tested locus/tissue rows.")

# Tier 1 log for PP.H4 passing loci outside of primary family due to incomplete cs overlap.
pp80_outside_primary <- full_results[
    target_class == "tier1" & trait_id == primary_trait_id &
    summary_status != "ok" & pp80 %in% TRUE,
    .(gene_name, gene_id_base, tissue, support_status, PP.H4.abf)]
message("Tier 1 loci with pp80 = TRUE outside primary family: ", nrow(pp80_outside_primary))
if (nrow(pp80_outside_primary) > 0L) print(pp80_outside_primary)

# coloc.abf family: every Tier 1 locus where coloc.abf ran, whether or not CS overlap was complete.
abf_family <- full_results[target_class == "tier1" & trait_id == primary_trait_id & abf_status %in% "ok"]
abf_family_table <- abf_family[, .(
    n_abf_tested = .N,
    n_cs_overlap_complete = sum(summary_status == "ok"),
    n_cs_supported = sum(cs_supported),
    n_pp80 = sum(pp80 %in% TRUE),
    n_pp90 = sum(pp90 %in% TRUE)
), keyby = tissue]
message("coloc.abf family summary (all Tier 1 loci where coloc.abf ran), by tissue:")
print(abf_family_table)
abf_family_file <- file.path(outdir, "coloc_eqtl_gwas_abf_family_counts.tsv")
fwrite(abf_family_table, abf_family_file, sep = "\t", na = "NA")
message("coloc.abf family counts written: ", abf_family_file)

# Add number of cs supported at gwas locus and sort using keyby 
summary_table <- primary_results[, .(
    n_tested = .N,
    n_cs_supported = sum(cs_supported),
    n_cs_at_gwas_locus = sum(cs_supported_at_gwas_locus), 
    n_pp80 = sum(pp80 %in% TRUE),
    n_pp90 = sum(pp90 %in% TRUE),
    n_full_coloc_tested = sum(!is.na(PP.H4.abf)),
    mean_PP.H4 = mean(PP.H4.abf, na.rm = TRUE),
    mean_PP.H3 = mean(PP.H3.abf, na.rm = TRUE),
    mean_PP.H2 = mean(PP.H2.abf, na.rm = TRUE),
    mean_PP.H1 = mean(PP.H1.abf, na.rm = TRUE),
    mean_PP.H0 = mean(PP.H0.abf, na.rm = TRUE)
), 
keyby = .(evidence_tier)
]

message("Primary-family summary:")
print(summary_table)

fwrite(primary_results, summary_file, sep = "\t", na = "NA")
message("Primary summary written: ", summary_file)

counts_file <- file.path(outdir, "coloc_eqtl_gwas_summary_counts.tsv")
fwrite(summary_table, counts_file, sep = "\t", na = "NA")
message("Summary counts written: ", counts_file)

message("Summary written.")

sessionInfo()