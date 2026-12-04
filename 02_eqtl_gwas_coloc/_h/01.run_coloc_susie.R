#!/usr/bin/env Rscript
## 02_eqtl_gwas_coloc_new/01.run_coloc_susie.R
## GTEx eQTL SuSiE summary × GWAS locus support.
##
## Method: credible-set overlap / fine-mapping support only. No PP.H4 is reported.
##
## Output: 
##  coloc_eqtl_gwas_full.tsv.gz, 
##  eqtl_gwas_variant_matches.tsv.gz, 
##  eqtl_gwas_susie_variants.tsv.gz
##  targets_missing_gtex_tissue.tsv.gz
##  eqtl_gwas_cs_summary.tsv.gz
##

suppressPackageStartupMessages({
    library(here)
    library(data.table)
    library(arrow)
    library(yaml)
})

strip_ver <- function(x) sub("\\.[0-9]+$", "", x)

paths <- read_yaml(here("colocalization/common/paths.yaml"))
config <- read_yaml(here("colocalization/common/coloc_config.yaml"))
susie_map <- read_yaml(here("colocalization/common/region_tissue_map.yaml"))

required_paths <- c("coloc_targets", "background_targets", "gwas_coloc_dir", "eqtl_gwas_full")
missing_paths <- setdiff(required_paths, names(paths$colocalization))
if (length(missing_paths) > 0L) {
    stop("Missing paths.yaml keys under colocalization: ", paste(missing_paths, collapse = ", "))
}

required_config <- c("primary_trait", "gtex_input_dir")
missing_config <- setdiff(required_config, names(config))
if (length(missing_config) > 0L) {
    stop("Missing coloc_config.yaml keys: ", paste(missing_config, collapse = ", "))
}

primary_trait_id <- as.character(config$primary_trait)

targets_file  <- here(paths$colocalization$coloc_targets)
background_targets_file <- here(paths$colocalization$background_targets)
gwas_file  <- here(paths$colocalization$gwas_coloc_dir, paste0(primary_trait_id, ".tsv.gz"))
gtex_dir <- here(config$gtex_input_dir)
full_output_file <- here(paths$colocalization$eqtl_gwas_full)
outdir <- dirname(full_output_file)

# Thresholds for GTEx SuSiE credible-set support
pip_support_threshold <- config$pip_support_threshold
credible_set_coverage_min <- config$credible_set_coverage_min
min_shared_variant_fraction <- config$min_shared_variant_fraction

# GWAS genome-wide significance threshold
gwas_pval_threshold <- config$gwas_pval_threshold

# Stop early if any threshold is missing or non-numeric in coloc_config.yaml
thresholds <- list(
    pip_support_threshold = pip_support_threshold,
    credible_set_coverage_min = credible_set_coverage_min,
    min_shared_variant_fraction = min_shared_variant_fraction,
    gwas_pval_threshold = gwas_pval_threshold
)
bad_thresholds <- names(thresholds) [
    !vapply(thresholds, function(x) length(x) == 1L && is.numeric(x), logical(1))
]
if (length(bad_thresholds) > 0L) {
    stop("Missing or non-numeric thresholds in coloc_config.yaml: ", 
    paste(bad_thresholds, collapse = ", "))
}

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# A) Read in data from Tier 1, background and GWAS
message("Reading target loci and GWAS: ", gwas_file)
targets <- fread(targets_file)
background <- fread(background_targets_file)
gwas_ad <- fread(gwas_file)
message("Tier 1 loci: ", nrow(targets), " | background loci: ", nrow(background),
    " | GWAS rows: ", nrow(gwas_ad))

# B) Add target_class if absent in tier 1 and background data:
if (!"target_class" %in% names(targets)) {
    targets[, target_class := "tier1"]
}

if (!"target_class" %in% names(background)) {
    background[, target_class := "background"]
}

# C) Create and check key columns in background, tier 1 and gwas data

required_target_columns <- c(
    "gene_id_base",
    "gene_name",
    "tissue",
    "gtex_tissue",
    "target_class",
    "chrom",
    "cis_start",
    "cis_end"
)

missing_tier1_columns <- setdiff(required_target_columns, names(targets))
if (length(missing_tier1_columns) > 0L) {
    stop("Tier 1 target file is missing columns: ", paste(missing_tier1_columns, collapse = ", "))
}
missing_background_columns <- setdiff(required_target_columns, names(background))
if (length(missing_background_columns) > 0L) {
    stop("Background target file is missing columns: ", paste(missing_background_columns, collapse = ", "))
}

required_gwas_columns <- c("variant_id", "chr", "pos", "ref", "alt", "beta_alt", "se", "pval", "build", "effect_orientation", "harmonization_status")
missing_gwas_columns <- setdiff(required_gwas_columns, names(gwas_ad))
if (length(missing_gwas_columns) > 0L) {
    stop("GWAS file is missing columns: ", paste(missing_gwas_columns, collapse = ", "))
}

# Retain GWAS variants that passed allele-harmonization workflow:
n_before_harmonization_filter <- nrow(gwas_ad)
gwas_ad <- gwas_ad[harmonization_status %chin% c("aligned", "flipped")]
message("GWAS rows after harmonization filter: ", nrow(gwas_ad), " of ", n_before_harmonization_filter)

# Standardize chromosome, allele, and genome-build formats:
gwas_ad[, `:=`(
    chrom_match = sub("^chr", "", as.character(chr), ignore.case = TRUE),
    ref = toupper(as.character(ref)),
    alt = toupper(as.character(alt)),
    build = tolower(as.character(build))
)]

if (gwas_ad[!is.na(build), any(build != "b38")]) {
    stop("GWAS contains variants that are not labeled as b38")
}

# 1) One combined target table with row ID for downstream indexing
all_targets <- rbindlist(list(targets, background), use.names = TRUE, fill = TRUE)

# Remove target rows without GTEx tissue; they cannot be matched to a SuSiE file
missing_gtex_rows <- all_targets[is.na(gtex_tissue) | gtex_tissue == ""]
if (nrow(missing_gtex_rows) > 0L){
    message("Removing ", nrow(missing_gtex_rows), " target rows without GTEx tissue (",
    missing_gtex_rows[target_class != "background", .N], " Tier-1, ",
    missing_gtex_rows[target_class == "background", .N], " background).")
    fwrite(missing_gtex_rows, file.path(outdir, "targets_missing_gtex_tissue.tsv.gz"), sep = "\t", na = "NA")
    all_targets <- all_targets[!is.na(gtex_tissue) & gtex_tissue != ""]
}

if (anyDuplicated(all_targets, by = c("gene_id_base", "tissue"))) {
    stop("Combined target table has more than one row for at least one gene x tissue locus.")
}
all_targets[, target_row_id := .I]
message("Target loci to process: ", nrow(all_targets))

# 2) Identify GTEx SuSiE file names
eqtl_susie_suffix <- susie_map$file_patterns$eqtl_susie

# Columns required for GTEx SuSiE summary file:
required_susie_columns <- c("phenotype_id", "gene_name", "biotype", "variant_id", "pip", "cs_id", "cs_size")

# Identify only GTEx tissues used by target-locus tables:
required_gtex_tissues <- unique(all_targets$gtex_tissue)

# Named list to hold one prepared table per tissue
susie_by_tissue <- setNames(vector(mode = "list", length = length(required_gtex_tissues)), required_gtex_tissues)

for (current_gtex_tissue in required_gtex_tissues) {
    gtex_file <- file.path(gtex_dir, paste0(
        current_gtex_tissue, eqtl_susie_suffix
    ))

    if (!file.exists(gtex_file)) {stop("GTEx SuSiE file does not exist: ", gtex_file)}

    message("Reading GTEx SuSiE summary: ", gtex_file)
    current_susie <- as.data.table(arrow::read_parquet(gtex_file))
    missing_susie_columns <- setdiff(required_susie_columns, names(current_susie))
    if (length(missing_susie_columns) > 0L) {
        stop(current_gtex_tissue, " SuSiE file is missing columns: ", 
        paste(missing_susie_columns, collapse = ", "))
    }

    # Remove the Ensembl version number to match gene_id_base and convert to uniform column name: gene_id_base
    current_susie[, gene_id_base_susie := strip_ver(as.character(phenotype_id))]

    # Parse chr_pos_ref_alt_bld from variant_id
    current_susie[, c("variant_chrom", "variant_position", "variant_ref", "variant_alt", "genome_build") := tstrsplit(variant_id, "_", fixed = TRUE)]

    # Standardize parsed variant fields
    current_susie[, `:=`(variant_chrom_match = sub(
        "^chr", "", as.character(variant_chrom), ignore.case = TRUE),
        variant_position = as.integer(variant_position),
        variant_ref = toupper(as.character(variant_ref)),
        variant_alt = toupper(as.character(variant_alt)),
        genome_build = tolower(as.character(genome_build))
    )]

    susie_by_tissue[[current_gtex_tissue]] <- current_susie
}

# Check variant_id matching and format consistency.
for (current_gtex_tissue in names(susie_by_tissue)) {
    if (!any(susie_by_tissue[[current_gtex_tissue]]$variant_id %chin% gwas_ad$variant_id)) {
        stop("No SuSiE variant_id in ", current_gtex_tissue, " matches the GWAS; check variant_id format.")
    }
}

# Split the GWAS by chromosome once, so each locus filter one chromosome instead of scanning every GWAS row.
gwas_empty <- gwas_ad[0]
gwas_by_chrom <- split(gwas_ad, by = "chrom_match")
rm(gwas_ad)
message("GWAS split into ", length(gwas_by_chrom), " chromosomes.")

# 3) Result containers
locus_result_list <- vector(mode = "list", length = nrow(all_targets))
susie_variant_list <- vector(mode = "list", length = nrow(all_targets))
variant_match_list <- vector(mode = "list", length = nrow(all_targets))

log_interval <- 100L

for (i in seq_len(nrow(all_targets))) {
    target_genes <- all_targets[i]
    target_gene_id <- strip_ver(as.character(target_genes$gene_id_base[[1]]))
    target_gene_name <- target_genes$gene_name[[1]]
    target_tissue <- target_genes$tissue[[1]]
    target_gtex_tissue <- target_genes$gtex_tissue[[1]]
    target_class <- target_genes$target_class[[1]]
    target_chrom <- as.character(target_genes$chrom[[1]])
    target_cis_start <- target_genes$cis_start[[1]]
    target_cis_end <- target_genes$cis_end[[1]]
    
    target_chrom_match <- sub(
        "^chr", "", target_chrom, ignore.case = TRUE
    )

    log_this_row <- i == 1L || i %% log_interval == 0L || i == nrow(all_targets)

    if (log_this_row) {
        message(
            "Processing target ", i, " of ", nrow(all_targets), ": ",
            target_gene_name, " | ",
            target_gtex_tissue, " | ",
            target_class, ".")
    }

    # Retrieve GTEx SuSiE table prepared for current target tissue.
    target_susie <- susie_by_tissue[[target_gtex_tissue]]

    # Select current gene and retain variants inside cis window.
    susie_rows <- target_susie[
        gene_id_base_susie == target_gene_id &
        variant_chrom_match == target_chrom_match &
        variant_position >= target_cis_start &
        variant_position <= target_cis_end
    ]

    # Show GTEx SuSiE support: 
    susie_support <- nrow(susie_rows) > 0L

    # How many total susie variants exist in SuSiE input that overlap with target and background cis window?
    n_susie_variants <- uniqueN(susie_rows$variant_id)

    # Number of distinct credible sets among those rows
    n_credible_sets <- uniqueN(susie_rows$cs_id, na.rm = TRUE) 

    # Maximum PIP over all SuSiE rows for gene (shared with GWAS or not)
    max_gtex_pip <- if (
        nrow(susie_rows) == 0L ||
        all(is.na(susie_rows$pip))
    ) {NA_real_} else {max(susie_rows$pip, na.rm = TRUE)}

    n_pip_supported_variants <- susie_rows[!is.na(pip) & pip >= pip_support_threshold, uniqueN(variant_id)]
    susie_pip_support <- n_pip_supported_variants > 0L

    # GWAS variants in same window. A chromosome absent from GWAS (chrX) gives empty table.
    gwas_chrom <- gwas_by_chrom[[target_chrom_match]]
    gwas_rows <- if (is.null(gwas_chrom)) {
        gwas_empty
    } else {
        gwas_chrom[pos >= target_cis_start & pos <= target_cis_end]
    }

    min_gwas_pval <- if (
        nrow(gwas_rows) == 0L || 
        all(is.na(gwas_rows$pval))
    ) {NA_real_} else {min(gwas_rows$pval, na.rm = TRUE)}

    n_significant_gwas_variants <- gwas_rows[!is.na(pval) & pval < gwas_pval_threshold, .N]
    gwas_locus_support <- n_significant_gwas_variants > 0L

    susie_variant_ids <- unique(
        as.character(susie_rows[!is.na(variant_id), variant_id])
    )

    gwas_variant_ids <- unique(
        as.character(gwas_rows[!is.na(variant_id), variant_id])
    )

    # Top GTEx PIP among SuSiE variants that are also in GWAS, along with variant
    shared_susie_rows <- susie_rows[variant_id %chin% gwas_variant_ids & !is.na(pip)]
    max_shared_gtex_pip <- if (nrow(shared_susie_rows) == 0L) {NA_real_} else {max(shared_susie_rows$pip)}
    top_shared_variant <- if (nrow(shared_susie_rows) == 0L) {
        NA_character_
    } else {
        as.character(shared_susie_rows[which.max(pip), variant_id])
    }

    # Calculate GWAS coverage separately for each credible set
    current_cs_ids <- unique(susie_rows[!is.na(cs_id), cs_id])
    cs_coverage_values <- rep(NA_real_, length(current_cs_ids))
    
    for (j in seq_along(current_cs_ids)) {
        current_cs_id <- current_cs_ids[[j]]
        current_cs_variant_ids <- unique(
            susie_rows[cs_id == current_cs_id & !is.na(variant_id), variant_id]
        )

        if (length(current_cs_variant_ids) > 0L) {
            cs_coverage_values[[j]] <- sum(current_cs_variant_ids %chin% gwas_variant_ids) / length(current_cs_variant_ids) 
        }
    }

    min_credible_set_coverage <- if (
        length(cs_coverage_values) == 0L ||
        all(is.na(cs_coverage_values))
    ) {NA_real_} else {
        min(cs_coverage_values, na.rm = TRUE)
    }

    credible_set_coverage_pass <- (
        !is.na(min_credible_set_coverage) &&
        min_credible_set_coverage >= 
        credible_set_coverage_min
    )

    coverage_status <- if (!susie_support) {
        "no_susie_credible_set"
    } else if (!credible_set_coverage_pass) {
        "insufficient_cs_coverage"
    } else {
        "adequate_cs_coverage"
    }

    shared_variant_ids <- intersect(
        susie_variant_ids,
        gwas_variant_ids
    )
    
    n_shared_variants <- length(shared_variant_ids)
    variant_overlap <- n_shared_variants > 0L

    shared_variant_fraction <- if (n_susie_variants > 0L) {
        n_shared_variants / n_susie_variants
    } else {NA_real_}

    shared_variant_fraction_pass <- (
        !is.na(shared_variant_fraction) && shared_variant_fraction >= min_shared_variant_fraction
    )

    # Credible-set overlap outcome for locus. Named support_status (not coloc status) to not confuse with coloc.abf coloc_status when tables merged.

    support_status <- if (!susie_support) {
        "no_susie_credible_set"
    } else if (!shared_variant_fraction_pass) {
            "insufficient_overlap"
        } else if (!credible_set_coverage_pass) {
            "insufficient_cs_coverage"
        } else {"cs_overlap_complete"}

    # Variant-level table: one row per SuSiE variant, flagged if present in GWAS. GWAS-only variants are not stored.
    current_variant_ids <- susie_variant_ids

    if (length(current_variant_ids) > 0L) {
         current_variant_matches <- data.table(
            target_row_id = target_genes$target_row_id[[1]],
            gene_id_base = target_gene_id,
            gene_name = target_gene_name,
            target_class = target_class,
            tissue = target_tissue,
            gtex_tissue = target_gtex_tissue,
            chrom = target_chrom,
            cis_start = target_cis_start,
            cis_end = target_cis_end,
            variant_id = current_variant_ids)

        current_variant_matches[, `:=`(
            in_susie = variant_id %chin% susie_variant_ids,
            in_gwas = variant_id %chin% gwas_variant_ids
        )]

        current_variant_matches[, in_both := in_susie & in_gwas]
    } else {current_variant_matches <- data.table()}

    variant_match_list[[i]] <- current_variant_matches

    # One summary row per locus: the target row plus SuSiE, credible-set and GWAS metrics.matching rows
    current_result <- copy(target_genes)

    current_result[, `:=`(
        gene_id_base = target_gene_id,
        trait_id = primary_trait_id,
        susie_support = susie_support,
        susie_pip_support = susie_pip_support,
        n_susie_variants = n_susie_variants,
        n_credible_sets = n_credible_sets,
        max_gtex_pip = max_gtex_pip,
        max_shared_gtex_pip = max_shared_gtex_pip,
        top_shared_variant = top_shared_variant,
        pip_support_threshold = pip_support_threshold,
        n_pip_supported_variants = n_pip_supported_variants,
        n_gwas_window_rows = nrow(gwas_rows),
        exact_variant_overlap = variant_overlap,
        n_shared_variants = n_shared_variants,
        shared_variant_fraction = shared_variant_fraction,
        shared_variant_fraction_threshold = min_shared_variant_fraction,
        shared_variant_fraction_pass = shared_variant_fraction_pass,
        credible_set_coverage_threshold = credible_set_coverage_min,
        min_credible_set_coverage = min_credible_set_coverage,
        credible_set_coverage_pass = credible_set_coverage_pass,
        coverage_status = coverage_status,
        min_gwas_pval = min_gwas_pval,
        gwas_pval_threshold = gwas_pval_threshold,
        n_significant_gwas_variants = n_significant_gwas_variants,
        gwas_locus_support = gwas_locus_support,
        support_status = support_status,
        analysis_method = "cs_overlap"
    )]

    locus_result_list[[i]] <- current_result

    # SuSiE variant list will show the susie specific matching data using columns specified above for the matching variants 
    if (nrow(susie_rows) > 0L) {
        susie_rows[, `:=`(
            target_row_id = target_genes$target_row_id[[1]],
            target_class = target_class,
            target_tissue = target_tissue,
            target_gtex_tissue = target_gtex_tissue
            )]
    }

    susie_variant_list[[i]] <- copy(susie_rows)

    if (log_this_row) {
        message(
            " SuSiE variants: ", n_susie_variants,
            " | credible sets: ", n_credible_sets,
            " | PIP-supported: ", n_pip_supported_variants,
            " | significant GWAS: ", n_significant_gwas_variants,
            " | shared: ", n_shared_variants,
            " | status: ", support_status
        )
    }
}

# Combine results across loci
variant_matches <- rbindlist(variant_match_list, use.names = TRUE, fill = TRUE)
locus_results <- rbindlist(locus_result_list, use.names = TRUE, fill = TRUE)
susie_variants <- rbindlist(susie_variant_list, use.names = TRUE, fill = TRUE)

# One row per credible set per locus: size, fraction of variants present in GWAS, top PIP
if (nrow(susie_variants) > 0L) {
    cs_summary <- merge(
        susie_variants[!is.na(cs_id), .(
            target_row_id, variant_id, cs_id, cs_size, pip)],
        variant_matches[, .(
            target_row_id, gene_id_base, gene_name, tissue, target_class, variant_id, in_gwas 
        )], by = c("target_row_id", "variant_id")
    )[, .(
        cs_size = cs_size[[1]],
        n_cs_variants_in_window = uniqueN(variant_id),
        cs_shared_fraction = mean(in_gwas),
        max_gtex_pip = max(pip)
    ), by = .(target_row_id, gene_id_base, gene_name, tissue, target_class, cs_id)]

    cs_summary_file <- file.path(outdir, "eqtl_gwas_cs_summary.tsv.gz")
    fwrite(cs_summary, cs_summary_file, sep = "\t", na = "NA")
    message("Credibe-set summary written: ", cs_summary_file, " (", nrow(cs_summary), " rows)")
}

stopifnot(nrow(locus_results) == nrow(all_targets))

# Pilot exemplar: PLAGL1
exemplar_gene_id <- "ENSG00000118495"
message("\nPilot exemplar rows (", exemplar_gene_id, "):")
print(locus_results[gene_id_base == exemplar_gene_id, .(
    gene_name, tissue, target_class, n_susie_variants, n_credible_sets, n_shared_variants, min_credible_set_coverage, max_gtex_pip, support_status
    )
])

# Source of data available for each locus (brainseq, gtex, gwas)
locus_results[, data_source := paste0(
    "brainseq",
    fifelse(susie_support, "|gtex", ""),
    fifelse(n_gwas_window_rows > 0, "|gwas", "")
)]

# One row per locus 
fwrite(locus_results, full_output_file, sep = "\t", na = "NA")
message("\nLocus results written: ", full_output_file, " (", nrow(locus_results), " rows)")

# One row per SuSiE variant per locus, flagged if in GWAS
variant_matches_file <- file.path(outdir, "eqtl_gwas_variant_matches.tsv.gz")
fwrite(variant_matches, variant_matches_file, sep = "\t", na = "NA")
message("Variant matches written: ", variant_matches_file, " (", nrow(variant_matches), " rows)")

# Complete GTEx SuSiE rows in target windows
susie_variants_file <- file.path(outdir, "eqtl_gwas_susie_variants.tsv.gz")
fwrite(susie_variants, susie_variants_file, sep = "\t", na = "NA")
message("SuSiE variants written: ", susie_variants_file, " (", nrow(susie_variants), " rows)")

message("\nLoci by target class and support_status:")
print(locus_results[, .N, keyby = .(target_class, support_status)])

message("Completed GTEx SuSiE and AD GWAS credible-set overlap analysis for ", nrow(all_targets), " target rows.")

sessionInfo()