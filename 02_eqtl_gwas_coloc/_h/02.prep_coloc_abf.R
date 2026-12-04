#!/usr/bin/env Rscript
## Prepare shared AD GWAS and GTEx eQTL variants for one gene (array version).
## Begin with Tier 1 and background loci; target class is second argument.
##
## Usage:
## Directory: colocalization/02_eqtl_gwas_coloc_new
##      Rscript 02.prep_coloc_abf.R <gene_id_base> [tier1|background]
##
## Output:
##  _m/abf/<target_class>/<gene_id_base>__<tissue>__ad_eqtl_shared.tsv.gz
##  _m/abf/<target_class>/<gene_id_base>__manifest.tsv


suppressPackageStartupMessages({
  library(here)
  library(data.table)
  library(yaml)
  library(arrow)
})

strip_ver <- function(x) {sub("\\.[0-9]+$", "", x)}
normalize_chrom <- function(x) {paste0("chr", sub("^chr", "", as.character(x), ignore.case = TRUE))}

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 1L || args[[1]] == "") {
    stop("Usage: Rscript 02.prep_coloc_abf.R <gene_id_base> [tier1|background]")
}

target_gene_id <- strip_ver(trimws(args[[1]]))

# Script will include target class and background. Script specifies for target class argument (default to tier1).
target_class_arg <- if (length(args) >= 2L) trimws(args[[2]]) else "tier1"

paths_file <- here("colocalization/common/paths.yaml")
config_file <- here("colocalization/common/coloc_config.yaml")
tissue_map_file <- here("colocalization/common/region_tissue_map.yaml")

paths <- read_yaml(paths_file)
config <- read_yaml(config_file)

required_paths <- c("coloc_targets", "background_targets", "gwas_coloc_dir", "eqtl_gwas_abf_dir")
missing_paths <- setdiff(required_paths, names(paths$colocalization))
if (length(missing_paths) > 0L) {
    stop("Missing paths.yaml keys: ", paste(missing_paths, collapse = ", "))
}

required_config <- c("primary_trait", "gtex_allpairs_dir_eqtl", "min_shared_variants", "min_shared_variant_fraction")
missing_config <- setdiff(required_config, names(config))
if (length(missing_config) > 0L) {
    stop("Missing coloc_config.yaml keys: ", paste(missing_config, collapse = ", "))
}

target_file <- switch(
    target_class_arg, 
    tier1 = here(paths$colocalization$coloc_targets),
    background = here(paths$colocalization$background_targets),
    stop("target_class must be tier1 or background, got: ", target_class_arg))

message("Gene (Ensembl ID) for this array task: ", target_gene_id, " | target class: ", target_class_arg)

# GWAS from chromosome-partitioned parquet dataset
gwas_dir <- here(paths$colocalization$gwas_coloc_dir, paste0(config$primary_trait, "_by_chr"))
gtex_allpairs_dir <- here(config$gtex_allpairs_dir_eqtl)
message("Inputs path set.")

outdir <- here(paths$colocalization$eqtl_gwas_abf_dir, target_class_arg)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

if (!dir.exists(gwas_dir)) {
    stop("Partitioned GWAS dataset not found: ", gwas_dir,
    " -- run the write_dataset() step in module 00 first.")
}

tissue_map <- read_yaml(tissue_map_file)
targets <- fread(target_file)

message("\nLoaded target file, tissue map and config.")

primary_tissues <- unlist(tissue_map$primary, use.names = TRUE)
allpairs_pattern <- tissue_map$file_patterns$eqtl_allpairs

required_target_columns <- c("gene_id_base", "gene_name", "tissue", "gtex_tissue", "target_class", "chrom", "cis_start", "cis_end")
missing_target_columns <- setdiff(required_target_columns, names(targets))
if (length(missing_target_columns) > 0L) {
    stop("Target file is missing columns: ", paste(missing_target_columns, collapse = ", "))
}

message("\nLoaded configuration and checked columns for required data.")

target_rows <- targets[
    gene_id_base == target_gene_id &
    tissue %chin% names(primary_tissues)]

if (nrow(target_rows) == 0L) {
    stop("Gene is not present in the ", target_class_arg, " target file (primary tissues): ", target_gene_id)
}

# Class in file should agree with class selected in command line. 
# Guardrail preventing pointing to background array at Tier 1 file or reverse.
file_classes <- unique(target_rows$target_class)
if (!identical(file_classes, target_class_arg)) {
    stop("target_class in file (", paste(file_classes, collapse = ", "), ") does not match argument: ", target_class_arg)
}

# A background gene can match other Tier 1 genes in the same tissue and the same gene x tissue combination can appear repeatedly. 
# Repeat rows with locus disagreement are problematic and need a safeguard. 
locus_columns <- c("gene_name", "gtex_tissue", "chrom", "cis_start", "cis_end")
conflicting_tissues <- unique(target_rows, by = c("tissue", locus_columns))[, .N, by = tissue][N > 1L, tissue]
if (length(conflicting_tissues) > 0L) {
    stop("Repeated target rows disagree on locus definition (", paste(locus_columns, collapse = ", "), ") in tissue(s): ", paste(conflicting_tissues, collapse = ", "))
}

n_before_dedupe <- nrow(target_rows)
target_rows <- unique(target_rows, by = c("gene_id_base", "tissue"))
message("\nGene x tissue rows: ", n_before_dedupe, " before dedupe, ", nrow(target_rows), " after deduplication check.")

if (uniqueN(target_rows$gene_name) != 1L) {
    stop("Multiple distinct gene_name values found for gene_id_base ", target_gene_id, " -- check target file.")
}
if (uniqueN(normalize_chrom(target_rows$chrom)) != 1L) {
    stop("Multiple chromosomes found for gene_id_base ", target_gene_id, " -- check target file.")
}

target_gene_name <- target_rows$gene_name[[1]]
target_chrom <- normalize_chrom(target_rows$chrom[[1]])

message("\nSelected gene and specific paths for gtex brain tissue regions: ", target_gene_id, " (", target_gene_name, ")")

target_rows[, expected_gtex_tissue := unname(primary_tissues[tissue])]
target_rows[, tissue_order := match(tissue, names(primary_tissues))]
setorder(target_rows, tissue_order)
tissue_mismatch <- target_rows[gtex_tissue != expected_gtex_tissue]
if (nrow(tissue_mismatch) > 0L) {
    stop("gtex_tissue in target file does not match region_tissue_map.yaml for: ", paste(tissue_mismatch$tissue, collapse = ", "))
}

message("\nGTEx tissue names confirmed against region_tissue_map.yaml.")

# Open GWAS and pull gene's chromosome
gwas_ds <- arrow::open_dataset(gwas_dir, format = "parquet")

required_gwas_columns <- c("chr", "pos", "ref", "alt", "other_allele", "effect_allele", "beta_alt", "se", "pval", "alt_af", "maf", "n", "n_cases", "n_controls", "build", "effect_orientation", "harmonization_status")

missing_gwas_columns <- setdiff(required_gwas_columns, names(gwas_ds))
if (length(missing_gwas_columns) > 0L) {
    stop("GWAS dataset is missing columns: ", paste(missing_gwas_columns, collapse = ", "))
}

# Look up stored value corresponding to gene's chromosome and filter on value
gwas_chr_values <- (gwas_ds |>
dplyr::distinct(chr) |>
dplyr::collect())[["chr"]]

gwas_chr_value <- gwas_chr_values[normalize_chrom(gwas_chr_values) == target_chrom]
if (length(gwas_chr_value) > 1L ) {
    stop("More than one GWAS partition matches ", target_chrom, ": ", paste(gwas_chr_value, collapse = ", "))
}

# Empty table for chromosomes X, Y and M will record n_gwas_variants = 0 and prep_status = insufficient_overlap for each tissue.
if (length(gwas_chr_value) == 0L) {
    message("\nNo GWAS variants for ", target_chrom, " (chromosome not in GWAS); loci will be recorded as insufficient_overlap.")
    gwas <- gwas_ds |>
    head(0) |>
    dplyr::collect() |>
    as.data.table()
} else {
    gwas <- gwas_ds |>
    dplyr::filter(chr == !!gwas_chr_value) |>
    dplyr::collect() |>
    as.data.table()
}

message("\nLoaded ", nrow(gwas), " GWAS rows for ", target_chrom, ".")

# ref/alt are GRCh38 REF/ALT for every row; beta_alt is already ALT-aligned (flipped rows sign-corrected upstream during harmonization step.)
gwas[, `:=`(
    chr_norm = normalize_chrom(chr),
    ref_norm = toupper(ref), 
    alt_norm = toupper(alt),
    build_norm = tolower(build)
)]

gwas <- gwas[
    build_norm == "b38" &
    effect_orientation %chin% c("effect_is_alt", "effect_is_ref") &
    harmonization_status %chin% c("aligned", "flipped") &
    is.finite(beta_alt) &
    is.finite(se) &
    se > 0 &
    is.finite(pos)
]

gwas[, variant_key := paste(chr_norm, as.integer(pos), ref_norm, alt_norm, build_norm, sep = "_")]
message("\nBuild GWAS variant key to identify matching GTEx allpairs variant or gene_id_base.")

make_allpairs_file <- function(gtex_tissue, chrom) {
    chrom_file <- sub("^chr", "", as.character(chrom), ignore.case = TRUE)
    file.path(gtex_allpairs_dir, paste0(gtex_tissue, allpairs_pattern, chrom_file, ".parquet"))
}

# Explicit status of gene stated. status = "gene_not_in_tissue" -> no versioned GTEx IDs, status = "ok" -> exactly one match, multiple matches stops code
extract_gene_eqtl <- function(allpairs_file, gene_id_base, cis_start, cis_end) {
    if (!file.exists(allpairs_file)) {
        stop("GTEx all-pairs file does not exist: ", allpairs_file)
    }

    allpairs_ds <- arrow::open_dataset(allpairs_file, format = "parquet")
    allpairs_columns <- names(allpairs_ds)

    required_eqtl_columns <- c("gene_id", "variant_id", "pval_nominal", "slope", "slope_se")
    missing_eqtl_columns <- setdiff(required_eqtl_columns, allpairs_columns)
    if (length(missing_eqtl_columns) > 0L) {
        stop("GTEx all-pairs file is missing required columns: ", paste(missing_eqtl_columns, collapse = ", "))
    }

    message("\nCheckpoint for columns and files passed.")

    af_column <- if ("af" %in% allpairs_columns) {
        "af"
    } else if ("maf" %in% allpairs_columns) {
        "maf"
    } else {
        stop("GTEx all-pairs file must contain af or maf")
    }

    gene_ids <- allpairs_ds |>
    dplyr::select(gene_id) |>
    dplyr::distinct() |>
    dplyr::collect() |>
    as.data.table()

    matched_ids <- gene_ids[strip_ver(gene_id) == gene_id_base, gene_id]

    if (length(matched_ids) == 0L) {
        return(list(status = "gene_not_in_tissue", matched_gene_id = NA_character_, data = NULL))
    }

    if (length(matched_ids) > 1L) {
        stop("Multiple versioned GTEx gene IDs found for ", gene_id_base, ": ", paste(matched_ids, collapse = ", "))
    }

    matched_gene_id <- matched_ids[[1]]
    selected_columns <- c(required_eqtl_columns, af_column)

    eqtl <- allpairs_ds |> 
    dplyr::filter(gene_id == !!matched_gene_id) |>
    dplyr::select(dplyr::all_of(selected_columns)) |>
    dplyr::collect() |>
    as.data.table()

    setnames(eqtl, af_column, "eqtl_af")

    variant_parts <- tstrsplit(eqtl$variant_id, "_", fixed = TRUE)
    eqtl[, c("qtl_chr_raw", "qtl_pos_raw", "qtl_ref_raw", "qtl_alt_raw", "qtl_build_raw") := variant_parts]

    eqtl[, `:=`(
        qtl_chr = normalize_chrom(qtl_chr_raw),
        qtl_pos = as.integer(qtl_pos_raw),
        qtl_ref = toupper(qtl_ref_raw),
        qtl_alt = toupper(qtl_alt_raw),
        qtl_build = tolower(qtl_build_raw)
    )]

    eqtl[, eqtl_maf := pmin(eqtl_af, 1 - eqtl_af)]

    eqtl <- eqtl[
        qtl_build == "b38" &
        between(qtl_pos, cis_start, cis_end) &
        is.finite(slope) &
        is.finite(slope_se) &
        slope_se > 0 &
        is.finite(eqtl_maf) &
        eqtl_maf > 0 &
        eqtl_maf <= 0.5
    ]

    eqtl[, variant_key := paste(qtl_chr, qtl_pos, qtl_ref, qtl_alt, qtl_build, sep = "_")]

    if (anyDuplicated(eqtl$variant_key)) {
        stop("GTEx contains duplicate variants for gene ", matched_gene_id)
    }
    list(status = "ok", matched_gene_id = matched_gene_id, data = eqtl)
}

manifest_list <- vector("list", nrow(target_rows))

message("Starting per-tissue extraction.")

for (i in seq_len(nrow(target_rows))) {
    current_target <- target_rows[i]

    current_tissue <- current_target$tissue[[1]]
    current_gtex_tissue <- current_target$gtex_tissue[[1]]
    current_chrom <- normalize_chrom(current_target$chrom[[1]])
    current_cis_start <- current_target$cis_start[[1]]
    current_cis_end <- current_target$cis_end[[1]]
    current_gene_id <- current_target$gene_id_base[[1]]

    message("Processing: ", target_gene_id, " (", target_gene_name, ") | ", current_tissue, " | ", current_chrom)

    current_allpairs_file <- make_allpairs_file(current_gtex_tissue, current_chrom)

    eqtl_result <- extract_gene_eqtl(
        allpairs_file = current_allpairs_file,
        gene_id_base = current_gene_id,
        cis_start = current_cis_start,
        cis_end = current_cis_end)

    if (eqtl_result$status == "gene_not_in_tissue") {
        message("Gene not found in ", current_gtex_tissue, "; recording and skipping.")
        manifest_list[[i]] <- data.table(
            gene_id_base = current_gene_id,
            gene_name = target_gene_name,
            target_class = target_class_arg,
            tissue = current_tissue,
            gtex_tissue = current_gtex_tissue,
            chrom = current_chrom,
            cis_start = current_cis_start,
            cis_end = current_cis_end,
            matched_gtex_gene_id = NA_character_,
            n_eqtl_variants = NA_integer_,
            n_gwas_variants = NA_integer_,
            n_shared_variants = NA_integer_,
            shared_variant_fraction = NA_real_,
            min_shared_variants = as.integer(config$min_shared_variants),
            min_shared_variant_fraction = as.numeric(config$min_shared_variant_fraction),
            overlap_pass = FALSE,
            prep_status = "gene_not_in_tissue",
            allpairs_file = current_allpairs_file,
            coloc_input_file = NA_character_
        )
        next
    }
    
    eqtl_region <- eqtl_result$data

    gwas_region <- gwas[
        chr_norm == current_chrom &
        between(pos, current_cis_start, current_cis_end)]

    if (anyDuplicated(gwas_region$variant_key)) {
        stop("Duplicate GWAS variant in ", current_tissue, " window for ", target_gene_id, " -- module 00 should have removed these; review GWAS input.")
    }

    shared <- merge(
        gwas_region[, .(
            variant_key, position = as.integer(pos), ref = ref_norm, alt = alt_norm, gwas_beta = beta_alt, gwas_se = se, gwas_pval = pval, maf)],
        eqtl_region[, .(
            variant_key, position = qtl_pos, ref = qtl_ref, alt = qtl_alt, eqtl_beta = slope, eqtl_se = slope_se, eqtl_pval = pval_nominal, eqtl_maf)],
            by = c("variant_key", "position", "ref", "alt"),
            sort = FALSE)

    setorder(shared, position)

    n_eqtl_variants <- nrow(eqtl_region)
    n_gwas_variants <- nrow(gwas_region)
    n_shared_variants <- nrow(shared)

    shared_variant_fraction <- if (n_eqtl_variants > 0L) {
        n_shared_variants / n_eqtl_variants
    } else {NA_real_}

    overlap_pass <- 
    n_shared_variants >= as.integer(config$min_shared_variants) &
    !is.na(shared_variant_fraction) &
    shared_variant_fraction >= as.numeric(config$min_shared_variant_fraction)

    input_file <- file.path(outdir, paste0(target_gene_id, "__", current_tissue, "__ad_eqtl_shared.tsv.gz"))

    if (n_shared_variants > 0L) {
        fwrite(shared, input_file, sep = "\t", na = "NA")
    } else {
        input_file <- NA_character_
    }

    manifest_list[[i]] <- data.table(
        gene_id_base = current_gene_id,
        gene_name = target_gene_name,
        target_class = target_class_arg,
        tissue = current_tissue,
        gtex_tissue = current_gtex_tissue,
        chrom = current_chrom,
        cis_start = current_cis_start,
        cis_end = current_cis_end,
        matched_gtex_gene_id = eqtl_result$matched_gene_id,
        n_eqtl_variants = n_eqtl_variants,
        n_gwas_variants = n_gwas_variants,
        n_shared_variants = n_shared_variants,
        shared_variant_fraction = shared_variant_fraction,
        min_shared_variants = as.integer(config$min_shared_variants),
        min_shared_variant_fraction = as.numeric(config$min_shared_variant_fraction),
        overlap_pass = overlap_pass,
        prep_status = if (overlap_pass) "ok" else "insufficient_overlap",
        allpairs_file = current_allpairs_file,
        coloc_input_file = input_file
    )

    message("Shared variants: ", n_shared_variants, " / ", n_eqtl_variants,
    " GTEx variants (", round(shared_variant_fraction, 2), ")")
}

full_manifest <- rbindlist(manifest_list, use.names = TRUE, fill = TRUE)

manifest_file <- file.path(outdir, paste0(target_gene_id, "__manifest.tsv"))

fwrite(full_manifest, manifest_file, sep = "\t", na = "NA")
message("\nManifest written: ", manifest_file)
print(full_manifest[])

sessionInfo()
message("\ncoloc array prep complete (", target_class_arg, "). Check manifest file before continuing to full coloc array step.")