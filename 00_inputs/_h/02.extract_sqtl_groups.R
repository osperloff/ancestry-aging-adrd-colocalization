#!/usr/bin/env Rscript
## 00_inputs/02.extract_sqtl_groups.R
## STUDENT WORKBOOK — map sQTL phenotype_id → host gene for matched tissues.
##
## Output: colocalization/00_inputs/_m/sqtl_gene_map.tsv.gz
##
## Upstream source (not symlinked in inputs/gtex/):
##   /projects/b1213/resources/public_data/gtex_v11/
##   GTEx_Analysis_v11_sQTL_phenotype_matrices/*.sQTL_phenotype_groups.txt.gz

suppressPackageStartupMessages(
    {
    library(here)
    library(yaml)
    library(data.table)
    })

strip_ver <- function(x) sub("\\.[0-9]+$", "", x)

tissue_map <- read_yaml(here("colocalization/common/region_tissue_map.yaml"))
str(tissue_map)

primary <- tissue_map$primary
tissues <- unlist(primary, use.names=TRUE)
print(tissues)

stopifnot(!is.null(tissue_map$sqtl_groups_dir),
!is.null(tissue_map$file_patterns$sqtl_groups), 
length(tissue_map$primary) > 0L)

sqtl_groups_root <- file.path("/projects/b1213/resources/public_data/gtex_v11", tissue_map$sqtl_groups_dir)

message("sQTL groups dir: ", sqtl_groups_root)

outdir <- here("colocalization/00_inputs/_m")
if (!dir.exists(outdir)) {
    dir.create(outdir, recursive = TRUE)
}
output <- file.path(outdir, "sqtl_gene_map.tsv.gz")

# Read and match each tissue

results <- list()

for (tissue in tissues) {
    file <- file.path(
        sqtl_groups_root,
        paste0(
            tissue, tissue_map$file_patterns$sqtl_groups))
   
    message("Inspecting tissue: ", tissue)
    message("Reading: ", file)
    if (!file.exists(file)) stop("sQTL groups file not found: ", file)

    # Preview first three file rows
    con <- gzfile(file, open = "rt")
    raw_preview <- readLines(con, n = 3)
    close(con)

    message("First three lines of original file:")
    cat(raw_preview, sep = "\n")
    cat("\n")

    sqtl_groups <- fread(
        file,
        header=FALSE,
        col.names=c("phenotype_id", "gene_id")
        )

    print(names(sqtl_groups))

    # Check column mapping: phenotype_id ends in host gene_id
    sqtl_groups[, id_suffix := sub(".*:", "", phenotype_id)]
    n_mismatch <- sqtl_groups[id_suffix != gene_id, .N]
    if (n_mismatch > 0L) {
        print(head(sqtl_groups[id_suffix != gene_id], 5))
        stop(tissue, ": ", n_mismatch,
        " row(s) where phenotype_id suffix does not match gene_id. Check header/column order.")
    }

    sqtl_groups[, id_suffix := NULL]

    sqtl_groups[, `:=`(
        gtex_tissue = tissue,
        gene_id_base = strip_ver(gene_id))]

    results[[tissue]] <- sqtl_groups
}
    
sqtl_gene_map <- rbindlist(
    results,
    use.names=TRUE,
    fill=TRUE
    )


# HINT: phenotype_id format example from GTEx README:
#   chr1:18061:18268:clu_6_-:ENSG00000310526.1

# CHECKPOINT: nrow > 0 for Brain_Frontal_Cortex_BA9

stopifnot(all(tissues %in% sqtl_gene_map$gtex_tissue))

# CHECKPOINT: no duplicate phenotype_id per tissue (or document duplicates)
key_cols <- sqtl_gene_map[, .(gtex_tissue, phenotype_id)]
duplicates <- sqtl_gene_map[duplicated(key_cols) | duplicated(key_cols, fromLast = TRUE)]

print(duplicates)
stopifnot(nrow(duplicates) == 0)

fwrite(
    sqtl_gene_map, 
    file = output,
    sep="\t",
    na = "NA",
    compress = "gzip"
)
message("Wrote ", output, " (", nrow(sqtl_gene_map), " rows)")

# Spot Check
message("\nFirst five rows of the completed sQTL gene map:")
print(head(sqtl_gene_map, 5))

message("\nSpot-check gene_id version removal and DLPFC:")
print(
    head(
        sqtl_gene_map[
            gtex_tissue == "Brain_Frontal_Cortex_BA9",
            .(phenotype_id,
            gene_id, 
            gene_id_base
            )],
        15
    )
)

# Known brain splicing gene: MAPT (ENSG00000186868)
message("\nSpot-check MAPT (ENSG00000186868) sQTL phenotypes per tissue:")
mapt <- sqtl_gene_map[gene_id_base == "ENSG00000186868", .N, by = gtex_tissue]
print(mapt)
if (nrow(mapt) < length(tissues)) {
    message("WARNING: MAPT has no sQTL phenotypes in ", 
    length(tissues) - nrow(mapt), " tissue(s). Check.")
}

message("Done.")

sessionInfo()