#!/usr/bin/env Rscript
## 00_inputs/01.gtex_manifest_qc.R
## STUDENT WORKBOOK — complete the TODO blocks below.
##
## Goal: inventory GTEx brain files under inputs/gtex/ and verify symlinks.
## Output: colocalization/00_inputs/_m/gtex_manifest.tsv
##
## References:
##   ../common/region_tissue_map.yaml
##   ../common/coloc_config.yaml

suppressPackageStartupMessages({
    library(here)
    library(data.table) 
    library(yaml)
})

# --- Configuration ---
gtex_dir <- here("inputs/gtex")
outdir   <- here("colocalization/00_inputs/_m")
cov_dir <- "/projects/b1213/resources/public_data/gtex_v11/GTEx_Analysis_v11_eQTL_covariates"

if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)

tissue_map <- read_yaml(here("colocalization/common/region_tissue_map.yaml"))

tissues <- unlist(tissue_map$all_brain_tissues)
file_types <- unlist(tissue_map$file_patterns)

# Step 1 inventory the 6 per-tissue files with symlinked inputs/gtex/.
# allpairs: not downloaded (chr-split, pattern is a prefix)
exclude_types <- c("eqtl_allpairs", "sqtl_allpairs", "sqtl_groups")
message("Excluding from manifest: ",
paste(intersect(names(file_types), exclude_types), collapse = ", "))
file_types <- file_types[!names(file_types) %in% exclude_types]
message("File types in manifest: ", length(file_types))

stopifnot(
    length(tissues) > 0L,
    length(file_types) > 0L,
    !is.null(names(file_types)))
message("Tissues from YAML: ", length(tissues),
" | file types from YAML: ", length(file_types))

# Build manifest with a row for tissue and file types
results <- list()
counter <- 1L

for (tissue in tissues) {
    for (type in names(file_types)) {
        suffix <- file_types[[type]]
        path <- file.path(gtex_dir, paste0(tissue, suffix))
        link <- Sys.readlink(path)
        size <- file.size(path)

        results[[counter]] <- data.table(
            tissue = tissue,
            file_type = type,
            suffix = suffix,
            file_name = basename(path),
            path = path,
            exists = file.exists(path),
            is_symlink = nzchar(link),
            symlink_target = link,
            size = size,
            nonempty = !is.na(size) & size > 0
        )
        counter <- counter + 1L
    }
}

manifest <- rbindlist(results)

# Reverse check for Brain_* files that manifest does not show

available_files <- list.files(gtex_dir, pattern = "^Brain_.*")
unexpected <- setdiff(available_files, manifest$file_name)

message("Brain_.* files in gtex_dir: ", length(available_files), " | in manifest: ", sum(manifest$file_name %in% available_files))
if (length(unexpected) > 0L) {
    message("NOTE: files present but not in manifest (check YAML tissues/patterns):\n",
    paste(unexpected, collapse = "\n"))
}

# Find n_samples per tissue from covariate headers, merged onto manifest
# nrows = 0 reads the header; ncol -1 drops ID column
get_n <- function(t) tryCatch(
    ncol(fread(file.path(cov_dir, paste0(t, ".v11.covariates.txt")), nrows = 0)) - 1L,
        error = function(e) NA_integer_)

n_tbl <- data.table(
    tissue = tissues,
    n_samples = vapply(tissues, get_n, integer(1)))

manifest <- merge(manifest, n_tbl, by = "tissue", all.x = TRUE, sort = FALSE)

output_file <- file.path(outdir, "gtex_manifest.tsv")
fwrite(manifest, file = output_file, sep = "\t", na = "NA")
message("Wrote ", output_file, " (", nrow(manifest), " rows)")

# Checkpoints
# Row count report
expected_rows <- length(tissues) * length(file_types)
message("Manifest rows: ", nrow(manifest), 
" | expected from YAML: ", expected_rows, 
" | reference: 78 (13 tissues x 6 file types)")

bad <- manifest[!exists | !nonempty]
if (nrow(bad) > 0L) {
    message("Missing or zero-byte files:\n", paste(bad$path, collapse = "\n"))
    stop(nrow(bad), " file(s) missing or empty. See ", output_file)
}

missing_n <- manifest[is.na(n_samples), unique(tissue)]
if (length(missing_n) > 0L) {
    message("WARNING: no covariate file read for: ", paste(missing_n, collapse = ", "))
}

message("Done. Review gtex_manifest.tsv before step 2")

sessionInfo()