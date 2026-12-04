#!/usr/bin/env Rscript
## 00_inputs/03.prep_gwas_loci.R
## STUDENT WORKBOOK — harmonize GWAS sumstats for locus support / optional coloc.
##
## Output: 
##      colocalization/00_inputs/_m/gwas_coloc/{trait_id}.tsv.gz
##      colocalization/00_inputs/_m/gwas_coloc/{trait_id}_by_chr/chr=<chrom>/part-0.parquet
## Input catalog: ../common/gwas_traits.tsv

suppressPackageStartupMessages({
    library(here)
    library(yaml)
    library(arrow)
    library(dplyr)
    library(data.table)
})

EXPLORE <- FALSE

traits_file <- here("colocalization/common/gwas_traits.tsv")
outdir      <- here("colocalization/00_inputs/_m/gwas_coloc")
gtex_dir <- here("inputs/gtex")
tissue_map <- read_yaml(here("colocalization/common/region_tissue_map.yaml"))

if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)

file_patterns <- unlist(tissue_map$file_patterns, use.names = TRUE)
primary_tissues <- unlist(tissue_map$primary, use.names = TRUE)

stopifnot(length(primary_tissues) > 0L,
"eqtl_signif" %in% names(file_patterns))
print(primary_tissues)

#####################################################################
# Review GTEx files for alignment with GWAS data:
#####################################################################

if (EXPLORE) {
    str(tissue_map)
    print(file_patterns)

    gtex_files <- c("eqtl_egenes", "eqtl_susie", "eqtl_signif")
    
    for (tissue in primary_tissues) {
        for (file_type in gtex_files) {
            file <- file.path(gtex_dir, paste0(tissue, file_patterns[[file_type]]))
            message("")
            message("#############################")
            message("Tissue:", tissue)
            message("File type:", file_type)
            message("File:", file)
            
            if (grepl("\\.parquet$", file)) {
                parquet_data <- open_dataset(file)
                message("Column names:")
                print(names(parquet_data))
                top_ten <- parquet_data |> head(10) |> collect()
            } else {
                top_ten <- fread(file, nrows=10)
                message("Column names:")
                print(names(top_ten))
            }

            message("First 10 rows:")
            print(top_ten)
        }
    }
}

#####################################################################
# Select traits: (start with trait_id == "ad" only)
#####################################################################

traits <- fread(traits_file)
trait <- traits[trait_id == "ad"]
stopifnot(nrow(trait) == 1L)

tid <- trait$trait_id[[1]]
build_label <- trait$genome_build[[1]]

if (!build_label %in% c("hg38", "GRCh38")) {
    stop("GWAS genome build is '", build_label, "', not hg38/GRCh38. Liftover required for GWAS before continuing with QC steps.")
}

#####################################################################
# Future multi-trait loop (left commented until secondary traits are added): 
#for (i in seq_len(nrow(traits))) {
 #   trait <- traits[i]
  #  stopifnot(nrow(trait) == 1)

   # message("Processing trait: ", trait$trait_id)
   # message("Genome build: ", trait$genome_build)

#    if (trait$genome_build != "hg38") {
#        message(
#            "Skipping trait ",
#            trait$trait_id,
#            ": liftover to hg38 is required."
#        )
#        next
#    }
#   gwas_file <- trait$gwas_sumstats
#   message("Reading GWAS file: ", gwas_file)
# } 
#####################################################################


#####################################################################
# Read GWAS sumstats
#####################################################################

gwas_file <- trait$gwas_sumstats[[1]]
message("Reading GWAS file: ", gwas_file)

#   Catalog columns (chr_col, pos_col, snp_col, p_col, n_col) are checked. Downstream code uses GWAS Catalog harmonized hm_* columns directly.
#   n_col = "auto" means N is derived as n_cas + n_con

catalog_cols <- c(
    trait$chr_col[[1]],
    trait$pos_col[[1]],
    trait$snp_col[[1]],
    trait$p_col[[1]],
    trait$n_col[[1]]
    )
message("Catalog-defined columns:")
print(catalog_cols)

gwas_preview <- fread(gwas_file, nrows=10) # original layout, for allele alignment and variant_id structure
print(names(gwas_preview))
print(gwas_preview)

catalog_missing <- setdiff(catalog_cols[catalog_cols != "auto"], names(gwas_preview))
if (length(catalog_missing) > 0L) {
    message("NOTE: catalog columns not found in GWAS file: ", 
    paste(catalog_missing, collapse = ", "))
}

needed_cols <- c("hm_variant_id", "hm_rsid", "hm_code", "hm_other_allele", "hm_effect_allele", "hm_beta", "hm_effect_allele_frequency", "variant_id", "effect_allele", "other_allele", "beta", "standard_error", "p_value", "n_cas", "n_con"
)
missing_needed <- setdiff(needed_cols, names(gwas_preview))
if (length(missing_needed) > 0L) {
    stop("GWAS file is missing required columns: ", paste(missing_needed, collapse = ", "))
}

gwas_cols <- fread(gwas_file, select = needed_cols, showProgress = TRUE)

# Count rows before filtering to check for unparseable IDs in removal rate
n_before_qc <- nrow(gwas_cols)
message("Number of rows before QC: ", n_before_qc)

# Column layout confirmed in step_3.7601974.log / step_3.7701096.log:
#   hm_variant_id, hm_rsid, hm_chrom, hm_pos, hm_other_allele, hm_effect_allele,
#   hm_beta, hm_odds_ratio, hm_ci_lower, hm_ci_upper, hm_effect_allele_frequency,
#   hm_code, variant_id, p_value, chromosome, base_pair_location, effect_allele,
#   other_allele, effect_allele_frequency, odds_ratio, ci_lower, ci_upper, beta,
#   standard_error, n_cas, n_con

message("Inspecting allele and effect orientation:")
print(
    head(
        gwas_cols[, .(
        hm_variant_id,
        hm_other_allele,
        hm_effect_allele,
        hm_beta,
        original_variant_id = variant_id,
        original_other_allele = other_allele,
        original_effect_allele = effect_allele,
        original_beta = beta,
        standard_error
        )],
        10))
message("Initial review complete.")

#####################################################################
# Preserve original submitted GWAS values before the standardized columns overwrite them:
#####################################################################

gwas_cols[, `:=`(
    original_variant_id = as.character(variant_id),
    original_effect_allele = toupper(trimws(as.character(effect_allele))),
    original_other_allele = toupper(trimws(as.character(other_allele))),
    original_beta = as.numeric(beta)
)]

# Normalize harmonized allele values
gwas_cols[, `:=`(
    hm_effect_allele = toupper(trimws(as.character(hm_effect_allele))),
    hm_other_allele = toupper(trimws(as.character(hm_other_allele)))
)]

gwas_cols[, catalog_harmonization := fifelse(
    hm_effect_allele == original_effect_allele &
    hm_other_allele == original_other_allele,
    "unchanged",
    fifelse(
        hm_effect_allele == original_other_allele &
        hm_other_allele == original_effect_allele,
        "flipped",
        "other"
    )
)]

catalog_summary <- gwas_cols[, .N, by = catalog_harmonization][, percent := 100 * N / sum(N)]
message("GWAS Catalog harmonization summary:")
print(catalog_summary)

#####################################################################
# Parse hm_variant_id (chr_pos_REF_ALT) into GTEx-style components
#####################################################################

variant_parts <- tstrsplit(as.character(gwas_cols$hm_variant_id), "_", fixed = TRUE)

if (length(variant_parts) != 4L) {
    stop("hm_variant_id does not contain the expected chr_pos_REF_ALT structure.")
}
# GTEx uses chrX: check for numeric 23 to match IDs
chr_raw <- sub("^chr", "", variant_parts[[1]])
chr_raw[chr_raw %chin% "23"] <- "X"

gwas_cols[, `:=`(
    chr = fifelse(is.na(chr_raw), NA_character_, paste0("chr", chr_raw)),
    pos = as.integer(variant_parts[[2]]),
    ref = toupper(as.character(variant_parts[[3]])),
    alt = toupper(as.character(variant_parts[[4]])),
    build = "b38"
)]
rm(variant_parts, chr_raw)

# Unparseable IDs (for unharmonized rows with NA hm_variant_id). Counted, written and removed.

n_missing_pos <- gwas_cols[is.na(pos), .N]
if (n_missing_pos > 0L) {
    message(n_missing_pos, " variant(s) could not be parsed from hm_variant_id and will be skipped.")

    skipped_cols <- intersect(
        c("hm_variant_id", "original_variant_id", "hm_rsid", "hm_code", "original_effect_allele", "original_other_allele", "original_beta", "p_value"),
        names(gwas_cols)
    )
    skipped_file <- file.path(outdir, paste0(tid, ".unparseable_variant_ids.tsv.gz"))
    fwrite(gwas_cols[is.na(pos), ..skipped_cols],
    file = skipped_file, sep = "\t", na = "NA", compress = "gzip")
    message("Unparseable rows written to: ", skipped_file)

    gwas_cols <- gwas_cols[!is.na(pos)]
}

# Confirm chromosome naming matches GTEx (chr1..chr22, chrX)
message("Rows per chromosome:")
print(gwas_cols[, .N, by = chr][order(chr)])

# GTEx compatible variant_id: chr_pos_REF_ALT_b38
gwas_cols[, variant_id := paste(chr, pos, ref, alt, build, sep="_")]

#####################################################################
# Standardize effect size and allele columns
#####################################################################

# GWAS catalog harmonized columns handle allele reversals with matching beta sign changes. Harmonized beta is used with harmonized alleles.
gwas_cols[, `:=`(
    effect_allele = as.character(hm_effect_allele),
    other_allele = as.character(hm_other_allele),
    beta = as.numeric(hm_beta),
    se = as.numeric(standard_error),
    pval = as.numeric(p_value),
    eaf = as.numeric(hm_effect_allele_frequency),
    n_cases = as.numeric(n_cas),
    n_controls = as.numeric(n_con)
)]

gwas_cols[, n := n_cases + n_controls]

gwas_cols[, z := fifelse(!is.na(beta) & !is.na(se) & se > 0, beta / se, NA_real_)]

#####################################################################
# GTEx REF/ALT check: match against GTEx variant IDs
#####################################################################

gtex_ref_files <- file.path(gtex_dir, paste0(primary_tissues, file_patterns[["eqtl_signif"]]))

gtex_ids <- rbindlist(lapply(gtex_ref_files, function(f) {
    message("Loading GTEx variant IDs: ", f)
    open_dataset(f) |>
    select(variant_id) |>
    distinct() |>
    collect() |>
    as.data.table()
}))
gtex_ids <- unique(gtex_ids)
message("Unique GTEx reference variant IDs (primary tissues, signif_pairs): ", nrow(gtex_ids))

gwas_cols[, swapped_id := paste(chr, pos, alt, ref, build, sep = "_")]

## GTEx-side counts
n_gtex <- nrow(gtex_ids)
n_direct <- gtex_ids[variant_id %chin% gwas_cols$variant_id, .N]
n_swapped <- gtex_ids[!variant_id %chin% gwas_cols$variant_id & variant_id %chin% gwas_cols$swapped_id, .N]
n_unmatched <- n_gtex - n_direct - n_swapped

pct <- function(x) paste0(x, " (", round(100 * x / n_gtex, 2), "%)")
message("GTEx direct match: ", pct(n_direct))
message("GTEx swapped match: ", pct(n_swapped))
message("GTEx unmatched: ", pct(n_unmatched))

# GWAS classification
gwas_cols[, gtex_match := fifelse(
    variant_id %chin% gtex_ids$variant_id, "direct",
    fifelse(swapped_id %chin% gtex_ids$variant_id, "swapped", "not_in_gtex_ref")
)]
message("GWAS rows by GTEx match:")
print(gwas_cols[, .N, by = gtex_match][, percent := 100 * N / sum(N)][])

# Effect orientation (REF/ALT) swapped to GTEx. RHS evaluated earlier. This swaps the two columns and effect orientation marks rows 
# effect_is_ref, with beta_alt = -beta and alt_af = 1-eaf.
gwas_cols[gtex_match == "swapped", c("ref", "alt") := .(alt, ref)]
gwas_cols[gtex_match == "swapped", variant_id := swapped_id]
gwas_cols[, swapped_id := NULL]
rm(gtex_ids)
invisible(gc())

#####################################################################
# Effect orientation relative to (GTEx-aligned) ALT
#####################################################################

gwas_cols[, effect_orientation := fifelse(
    effect_allele == alt & other_allele == ref,
    "effect_is_alt",
    fifelse(
        effect_allele == ref & other_allele == alt,
        "effect_is_ref",
        "allele_mismatch"
    )
)]

# ALT-aligned beta and allele frequency for downstream coloc
gwas_cols[, beta_alt := fifelse(
    effect_orientation == "effect_is_alt", beta,
    fifelse(effect_orientation == "effect_is_ref", -beta, NA_real_)
)]

gwas_cols[, z_alt := fifelse(!is.na(beta_alt) & !is.na(se) & se > 0, beta_alt / se, NA_real_)]

gwas_cols[, alt_af := fifelse(
    effect_orientation == "effect_is_alt", eaf, 
    fifelse(effect_orientation == "effect_is_ref", 1 - eaf, NA_real_)
)]

#####################################################################
# Flag palindromic ambiguous SNPs and missing allele/statistic rows
#####################################################################

gwas_cols[, palindromic := (
    (ref == "A" & alt == "T") |
    (ref == "T" & alt == "A") |
    (ref == "G" & alt == "C") |
    (ref == "C" & alt == "G")
)]

palindrome_freq_cutoff <- 0.42

gwas_cols[, palindromic_ambiguous := palindromic & (is.na(eaf) | (eaf > palindrome_freq_cutoff & eaf < (1-palindrome_freq_cutoff))
)]

gwas_cols[, missing_alleles :=
is.na(ref) |
is.na(alt) |
is.na(effect_allele)|
is.na(other_allele) |
ref == "" |
alt == "" |
effect_allele == "" |
other_allele == "" ]

gwas_cols[, missing_statistics := is.na(beta) | is.na(se) | is.na(pval)]

gwas_cols[, harmonization_status := fifelse(
    missing_alleles,
    "missing_alleles", 
    fifelse(
        missing_statistics,
        "missing_statistics",
        fifelse(
            palindromic_ambiguous,
            "palindromic_removed",
            fifelse(
                effect_orientation == "allele_mismatch",
                "allele_mismatch",
                fifelse(
                    effect_orientation == "effect_is_ref",
                    "flipped",
                    fifelse(
                        effect_orientation == "effect_is_alt",
                        "aligned",
                        "unclassified"
                    )
                )
            )
        )
    )
)]

# CHECKPOINT: document N, case proportion, EAF/MAF source, flip rate, removal rate
qc_summary <- gwas_cols[
    , .N, by = harmonization_status
][
    , percent := 100 * N / sum(N)
]
message("Harmonization QC summary:")
print(qc_summary)

missing_key_rate_pre <- gwas_cols[, mean(
    is.na(beta) | is.na(se) | is.na(effect_allele) | effect_allele == ""
)]
message("Missing beta/SE/effect-allele rate before filtering: ", round(100 * missing_key_rate_pre, 3), "%")
if (missing_key_rate_pre >= 0.05) {
    message("WARNING: pre-filter missing rate is >= 5%. Check harmonization of source file.")
}

removed_cols <- intersect(
    c("variant_id", "original_variant_id", "hm_rsid", "hm_code", "effect_allele", "other_allele", "beta", "se", "pval", "eaf", "gtex_match", "effect_orientation", "harmonization_status"),
    names(gwas_cols)
)
removed_file <- file.path(outdir, paste0(tid, ".qc_removed_variants.tsv.gz"))
fwrite(gwas_cols[!harmonization_status %chin% c("aligned", "flipped"), ..removed_cols],
file = removed_file, sep = "\t", na = "NA", compress = "gzip")
message("QC-removed rows written to: ", removed_file)

gwas_cols <- gwas_cols[harmonization_status %chin% c("aligned", "flipped")]

# Derive MAF
gwas_cols[, maf := fifelse(
    !is.na(eaf) & eaf >= 0 & eaf <= 1,
    pmin(eaf, 1 - eaf),
    NA_real_
)]

message("EAF source: GWAS Catalog hm_effect_allele_frequency")

message("MAF source: min(EAF, 1- EAF)")

#####################################################################
# Duplicate-variant QC
#####################################################################

# GWAS Catalog harmonizer can retain duplicate rows mapping to the same reference-oriented harmonized variant ID. Collapse rows with identical coloc-relevant statistics. 
# For variant IDs with incompatible rows, save conflicting row for reference. Exclude variant to overcome arbitrary association.

duplicate_comparison_cols <- c(
    "variant_id",
    "beta_alt",
    "se",
    "pval",
    "alt_af",
    "maf",
    "n",
    "n_cases",
    "n_controls"
) 

n_before_exact_duplicate_qc <- nrow(gwas_cols)
gwas_cols <- unique(gwas_cols, by = duplicate_comparison_cols)
n_exact_duplicate_rows_removed <- n_before_exact_duplicate_qc - nrow(gwas_cols)
message("Exact duplicate GWAS rows removed: ", n_exact_duplicate_rows_removed)

conflicting_duplicate_keys <- gwas_cols[, .N, by = variant_id][N > 1L, variant_id]
n_conflicting_duplicate_keys <- length(conflicting_duplicate_keys)
message("Conflicting duplicate GWAS variant IDs: ", n_conflicting_duplicate_keys)

if (n_conflicting_duplicate_keys > 0L) {
    conflicting_duplicate_rows <- copy(gwas_cols[variant_id %chin% conflicting_duplicate_keys])
    conflicting_duplicate_rows[, duplicate_qc_reason := "conflicting_statistics_for_same_hm_variant_id"]

    duplicate_audit_cols <- intersect(
        c(
            "variant_id",
            "hm_variant_id",
            "hm_rsid",
            "hm_code",
            "original_variant_id",
            "original_effect_allele",
            "original_other_allele",
            "original_beta",
            "hm_effect_allele_frequency",
            "chr",
            "pos",
            "ref",
            "alt",
            "effect_allele",
            "other_allele",
            "beta",
            "beta_alt",
            "se",
            "z",
            "pval",
            "eaf",
            "alt_af",
            "maf",
            "n",
            "n_cases",
            "n_controls",
            "catalog_harmonization",
            "gtex_match",
            "effect_orientation",
            "harmonization_status",
            "duplicate_qc_reason"
            ),
        names(conflicting_duplicate_rows)
    )
    setorder(conflicting_duplicate_rows, variant_id, -n, pval)

    duplicate_audit_file <- file.path(outdir, paste0(tid, ".conflicting_duplicate_variants.tsv.gz"))
    fwrite(conflicting_duplicate_rows[, ..duplicate_audit_cols], file = duplicate_audit_file, sep = "\t", na = "NA", compress = "gzip")
    message("Conflicting duplicate audit file: ", duplicate_audit_file)
    
    gwas_cols <- gwas_cols[!variant_id %chin% conflicting_duplicate_keys]
}

#####################################################################
# QC totals
#####################################################################

n_after_qc <- nrow(gwas_cols)
message("Number of rows after QC: ", n_after_qc)
message("Rows removed during QC (including unparseable IDs): ", n_before_qc - n_after_qc)
message("QC removal percentage: ", round(100 * (n_before_qc - n_after_qc) / n_before_qc, 2), "%")

n_flipped <- gwas_cols[harmonization_status == "flipped", .N]
flip_rate <- 100 * n_flipped / n_after_qc
message("Number of retained flipped variants (re-oriented to GTEx ALT): ", n_flipped)
message("Flip percentage among retained variants: ", round(flip_rate, 2), "%")

# N and case fraction for coloc type = "cc" (needs s).
# Limitation of Bellenguez UK Biobank proxy cases is approximation (Limitation point).
gwas_cols[, case_frac := n_cases / n]
message("N range: ", paste(range(gwas_cols$n, na.rm = TRUE), collapse = "-"), "; median case fraction: ", round(median(gwas_cols$case_frac, na.rm = TRUE), 3))
message("Rows with missing EAF (MAF = NA): ", gwas_cols[is.na(maf), .N])

#####################################################################
# OUTPUT
#####################################################################

output_cols <- c(
    "variant_id",
    "chr",
    "pos",
    "ref",
    "alt",
    "effect_allele",
    "other_allele",
    "beta",
    "beta_alt",
    "se",
    "z",
    "z_alt",
    "pval",
    "eaf",
    "alt_af",
    "maf",
    "n",
    "n_cases",
    "n_controls",
    "case_frac",
    "build",
    "gtex_match",
    "effect_orientation",
    "harmonization_status"
)

gwas_output <- gwas_cols[
    ,
    ..output_cols
]
# CHECKPOINT (AD): > 1e6 rows
stopifnot(
    nrow(gwas_output) > 1e6
)
# Post QC sanity check (expect 0% given filtering above)
missing_key_rate <- gwas_output[
    , mean(
        is.na(beta) |
        is.na(se) |
        is.na(effect_allele)
    )
]
message("Missing beta/SE/effect-allele rate after QC: ", round(100 * missing_key_rate, 3), "%")
stopifnot(missing_key_rate < 0.05)

# Confirm that final GWAS has one row per normalized variant ID:
duplicated_variant_count <- sum(duplicated(gwas_output$variant_id))
message("Duplicated variant IDs: ", duplicated_variant_count)
stopifnot(duplicated_variant_count == 0L)

output_file <- file.path(outdir, paste0(tid, ".tsv.gz"))

fwrite(gwas_output, file = output_file, sep = "\t", na = "NA", compress = "gzip")
message("Wrote harmonized GWAS AD file: ", output_file, " (", nrow(gwas_output), " rows)")

# Chromosome partitioned parquet copy of same table, read by coloc prep script (02_eqtl_gwas_coloc) to allow each array task to load one chromosome instead of whole file. 
# Original parameters written before allpairs files were available. 
by_chr_dir <- file.path(outdir, paste0(tid, "_by_chr"))
if (dir.exists(by_chr_dir)) {unlink(by_chr_dir, recursive = TRUE)}
arrow::write_dataset(gwas_output, by_chr_dir, partitioning = "chr", format = "parquet")
message("Wrote chromosome-partitioned GWAS: ", by_chr_dir)

message("Primary AD harmonization complete. Secondary traits optional.")

sessionInfo()
