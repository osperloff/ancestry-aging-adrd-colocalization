#!/usr/bin/env Rscript
## 01_gene_prioritization/01.build_gene_tiers.R
## STUDENT WORKBOOK — assemble Tier 1/2/3 gene lists from upstream analyses.
##
## Output: gene_tiers.tsv.gz, coloc_target_loci.tsv.gz (Tier 1 only)

#1. Load paths from [`../common/paths.yaml`](../common/paths.yaml).
#2. Harmonize all gene IDs with `strip_ver()`.
#3. For each tier rule, tag genes with source strings (e.g. `ase_dissection|de_shortlist`).
#4. If a gene qualifies for multiple tiers, assign **lowest tier number** (1 > 2 > 3).
#5. Join `gene-annotation.tsv` for chrom/start/end/strand/gene_name.

#**Checkpoint:** Tier 1 size documented (expect ~100–500 depending on overlap); no duplicate gene_id_base × tissue rows unless tissue-specific entries intended.

suppressPackageStartupMessages({
    library(here)
    library(data.table)
    library(yaml)
    library(AnnotationDbi)
    library(org.Hs.eg.db)
})

strip_ver <- function(x) sub("\\.[0-9]+$", "", x)

collapse_tags <- function(x) {
    x <- sort(unique(x[!is.na(x) & x != ""]))
    if (length(x) == 0L) NA_character_ else paste(x, collapse = "|")
}

# Validated numeric config value. Order: is.null() and length() are checked first. 
require_scalar_number <- function(value, key) {
    if (is.null(value) || length(value) != 1L) {
        stop("coloc_config.yaml must define exactly one '", key, "' value.")
    }
    num <- suppressWarnings(as.numeric(value))
    if (is.na(num)) {
        stop("coloc_config.yaml '", key, "' must be a non-missing number; got: ", value)
    }
    num
}

# Read choice-type config value with a clear log message
config_choice <- function(value, key, allowed, default) {
    if (is.null(value)) {
        message(
            "NOTE: '", key, "' is not set in coloc_config.yaml; using default '", default, "'."
        )
        return(default)
    }
    value <- as.character(value)
    if (length(value) != 1L || !value %chin% allowed) {
        stop(
            "coloc_config.yaml '", key, "' must be one of: ",
            paste(allowed, collapse = ", ")
        )
    }
    value
}

# Aggregate source-level evidence to one row per gene_id_base x tissue.
#   tier                    - lowerst tier number supported by any source
#   tier_sources            - verey source, any tier
#   evidence_scope          - every scope, any tier
#   assigned_tier_sources   - sources at assigned tier only
#   assigned_tier_scope     - scope at assigned tier only; used to separate tissue specific Tier 1 rows from cross-tissue ASE expansion
#
#   tier_evidence           - MAGMA gene sets / WGCNA modules (Tier 2)

aggregate_evidence <- function(evidence) {
    evidence[, {
        assigned_tier <- min(tier)
        at_assigned <- tier == assigned_tier
        .(
            tier = assigned_tier,
            tier_sources = collapse_tags(tier_source),
            evidence_scope = collapse_tags(evidence_scope),
            assigned_tier_sources = collapse_tags(tier_source[at_assigned]),
            assigned_tier_scope = collapse_tags(evidence_scope[at_assigned]),
            tier_evidence = collapse_tags(evidence_detail)
        )
    }, by = .(gene_id_base, tissue)
    ]
}

outdir <- here("colocalization/01_gene_prioritization/_m")
paths <- read_yaml(here("colocalization/common/paths.yaml"))
config <- read_yaml(here("colocalization/common/coloc_config.yaml"))

str(paths)
str(config)

upstream <- unlist(paths$upstream, use.names = TRUE)

required_paths <- c(
    "ase_locus_priority", 
    "de_manuscript_shortlist",
    "ase_vs_de",
    "de_interaction_results",
    "de_mash_summary",
    "magma_gene_sets",
    "magma_gene_sets_meta",
    "wgcna_high_priority",
    "wgcna_modules_caudate",
    "wgcna_modules_dlpfc",
    "wgcna_modules_hippocampus",
    "gene_annotation"
    )

missing_path_keys <- setdiff(required_paths, names(upstream))

if(length(missing_path_keys) > 0L) {
    stop(
        "Missing required entries in path$upstream: ",
        paste(missing_path_keys, collapse = ", ")
    )
}

upstream_target <- vapply(
    upstream[required_paths], 
    function(path) here(path), 
    character(1)
    )

print(upstream_target)

# Configure validation 

lfsr_thr <- require_scalar_number(config$lfsr_threshold , "lfsr_threshold") 

if (lfsr_thr <= 0 || lfsr_thr >= 1) {
    stop("lfsr_threshold must be between 0 and 1; got: ", lfsr_thr)
}

if (lfsr_thr != 0.05) {
    message("NOTE: lfsr_threshold = ", lfsr_thr, ", but the Tier 3 rule requires LFSR < 0.05.")
}

cis_window_bp <- require_scalar_number(config$cis_window_primary_bp, "cis_window_primary_bp")

message("LFSR threshold: ", lfsr_thr)
message("Primary cis window (bp): ", cis_window_bp)

# Reference-bias settings
# ref_bias_exclusion_mode: 
#   "gene_wide"             - drop every evidence row for a flagged gene, regardless of source
# 
#   "ase_evidence_only"     - drop only ASE-derived evidence for a flagged gene; DE / MAGMA / WGCNA evidence remains
#
# ref_bias_na_rule:
#   "flagged"               - ref_bias_clean == NA is treated as flagged 
#  
#   "unflagged"             - ref_bias_clean == NA treated as clean

ref_bias_exclusion_mode <- config_choice(
    config$ref_bias_exclusion_mode, "ref_bias_exclusion_mode", allowed = c("gene_wide", "ase_evidence_only"), default = "gene_wide")

ref_bias_na_rule <- config_choice(
    config$ref_bias_na_rule, "ref_bias_na_rule", allowed = c("flagged", "unflagged"), default = "flagged"
)

message("Reference-bias exclusion mode: ", ref_bias_exclusion_mode)
message("Reference_bias_na_rule: ", ref_bias_na_rule)

# Specify clear ASE-derived sources
ase_sources <- c(
    "ase_top100", "ase_dissection", "ase_de_shared", "ase_proj3win_lfsr"
)

non_ase_sources <- c("de_shortlist", "magma_interaction_set", "wgcna_high_priority_module", "de_psi_proj3win_lfsr")

inspect_input_file <- function(file_path, dataset_name, n_preview = 4L) {
    if (!file.exists(file_path)) {
        stop(
            "File does not exist for dataset '",
            dataset_name,
            "': ",
            file_path
        )
    }

    dataset <- fread(file_path)
    
    message("\n", paste(rep("#", 70), collapse = ""))
    message("Dataset: ", dataset_name)
    message("File: ", file_path)

    message("\nNumber of rows: ", nrow(dataset))
    message("\nNumber of columns: ", ncol(dataset))

    message("\nColumn names:")
    print(names(dataset))

    message("\nFirst ", n_preview, " rows:")
    print(head(dataset, n_preview))

    message("\nColumn data types:")
    column_types <- data.table(
        column_name = names(dataset),
        data_type = vapply(
            dataset,
            function(column) {
                paste(class(column), collapse = "/")
            },
            character(1)
        )
    )
    print(column_types)

    message("\nMissing values in each column:")
    missing_summary <- data.table(
        column_name = names(dataset),
        missing_n = vapply(
            dataset,
            function(column) sum(is.na(column)),
            integer(1)
        )
    )
    
    missing_summary <- missing_summary[missing_n > 0L]

    if (nrow(missing_summary) == 0L) {
        message("\nMissing values: none")
    } else {
        message("\nColumns containing missing values in ", dataset_name, " (",
        nrow(missing_summary),
        " columns):"
        )
        print(missing_summary)
    }

    return(dataset)
}

# For Tier 2 MAGMA analysis and mapping, read a GMT-like MAGMA gene-set file
# After exploring file structure and data, log shows that each line contains gene-set name, description and Entrez gene IDs.

parse_magma_gene_sets <- function(file_path) {

    gene_set_lines <- readLines(
        file_path,
        warn = FALSE
    )

    split_lines <- strsplit(
        gene_set_lines,
        split = "\t",
        fixed = TRUE
    )

    gene_sets_long <- rbindlist(
        lapply(
            split_lines,
            function(fields) {

                if(length(fields) < 3L) {
                    return(NULL)
                }

                data.table(
                    gene_set = fields[[1]],
                    entrez_id = fields[3:length(fields)]
                )
            }
        ),
        use.names = TRUE,
        fill = TRUE
    )

    gene_sets_long <- gene_sets_long[
        !is.na(entrez_id) & 
        entrez_id != ""
    ]

    return(gene_sets_long)
}

#WGCNA modules.csv membership tables have generic V1/V2 column names and header row in first data row.

prepare_wgcna_membership <- function(dataset) {
    required_cols <- c("V1", "V2")

    missing_cols <- setdiff(
        required_cols, 
        names(dataset)
    )

    if (length(missing_cols) > 0L) {
        stop(
            "WGCNA membership file is missing columns: ",
            paste(missing_cols, collapse = ", ")
        )
    }

    setnames(
        dataset,
        old = c("V1", "V2"),
        new = c("gene_id", "module")
    )

    dataset <- dataset[
        !is.na(gene_id) &
        gene_id != "" &
        !is.na(module) &
        module != "" &
        module != "module"
    ]

    dataset[
        ,
        gene_id_base := strip_ver(
            as.character(gene_id)
        )
    ]

    return(dataset)
}
analysis_tissues <- c("Caudate", "DLPFC", "Hippocampus")

# --- Tier 1 ---
# TODO: ASE dissection_target from locus_priority.tsv.gz

ase <- inspect_input_file(
    file_path = upstream_target[["ase_locus_priority"]],
    dataset_name = "ase_locus_priority",
    n_preview = 4L
)

required_ase_cols <- c(
    "feature_id", 
    "min_lfsr", 
    "n_sig_tissues", 
    "priority_rank", 
    "dissection_target",
    "ref_bias_clean", 
    "score"
    )

missing_ase_cols <- setdiff(required_ase_cols, names(ase))

if (length(missing_ase_cols) > 0L) {
    stop(
        "ase_locus_priority is missing columns: ",
        paste(missing_ase_cols, collapse = ", ")
    )
}

# Isolate feature ID to create uniform column for Ensembl ID. Column name should be gene_id_base across all datasets for Ensembl ID:
ase[, gene_id_base := strip_ver(as.character(feature_id))]

# One reference-bias flag with noe NA rule reused for both Tier 1 ASE source filter and final exclusion step
ase[, ref_bias_flagged := (ref_bias_clean %in% FALSE) | (ref_bias_na_rule == "flagged" & is.na(ref_bias_clean))]

ref_bias_status <- ase[
    !is.na(gene_id_base) & gene_id_base != "", .(
        any_flagged = any(ref_bias_flagged), 
        all_flagged = all(ref_bias_flagged),
        any_na = any(is.na(ref_bias_clean))
    ),
    by = gene_id_base
]

message(
    "ref_bias_clean status (unique ASE genes): ", 
    ref_bias_status[any_na == TRUE, .N], " with NA; ",
    ref_bias_status[any_flagged == TRUE, .N], " flagged under the '",
    ref_bias_na_rule, "' NA rule; ",
    ref_bias_status[any_flagged == TRUE & all_flagged == FALSE, .N],
    " with mixed flagged/clean rows (treated as flagged at the gene level)."
    )

reference_bias_genes <- ref_bias_status[any_flagged == TRUE, gene_id_base]

# Review top ASE locus by priority rank score:
top_ten <- head(copy(ase)[order(priority_rank)], 10L)
message("Top ten rows ordered by priority_rank:")
print(top_ten)

# TODO: top 100 by priority_rank from same file
ase_after_ref_bias <- ase[ref_bias_flagged == FALSE]

n_before_score_filter <- nrow(ase_after_ref_bias)

ase_clean <- ase_after_ref_bias[
    !is.na(score)
]

n_removed_by_score_filter <- n_before_score_filter - nrow(ase_clean)

message("Score-availability filter removed ", n_removed_by_score_filter, " rows (", 
round(100 * n_removed_by_score_filter / n_before_score_filter, 1), "%) that passed ref_bias_clean but had missing score.")

top_100_check <- ase_after_ref_bias[priority_rank <= 100]

n_top100_missing_score <- sum(is.na(top_100_check$score))

if (n_top100_missing_score > 0L) {
    message(
        "NOTE: ", n_top100_missing_score, " of the top 100 genes by priority rank have missing score values and will be dropped by the new score filter. This may shift downstream Tier 1 membership relative to the original run - rerunning downstream steps is likely required.")
} else {
    message(
        "Top 100 genes by priority_rank all have non-missing score values: no shift expected from the new score filter in that subset." 
    )
} 

top_100 <- copy(ase_clean)[priority_rank <= 100]

# Using locus_priority.tsv.gz for all three tissue types and creataing separate rows for each gene x tissue. This data reflects the top 100 from across three brain regions, not a genome-wide tissue specific locus priority that can be pulled from "ase_variant_dissection_caudate, hippocampus, DLPFC" files.

message("\nThis data reflects the top 100 from across three brain regions, not a genome-wide tissue specific locus priority that can be pulled from 'ase_variant_dissection_caudate, hippocampus, DLPFC' files.")
tier1_ase_top100 <- top_100[
    !is.na(gene_id_base) & gene_id_base != "", 
    .(tissue = analysis_tissues), 
    by = gene_id_base
    ][
        , `:=` (tier = 1L, tier_source = "ase_top100", evidence_scope = "cross_tissue_target_expansion")
    ]

tier1_ase_top100 <- unique(
    tier1_ase_top100, by = c("gene_id_base", "tissue", "tier", "tier_source", "evidence_scope")
)

message("ASE top-100 source contains ", uniqueN(tier1_ase_top100$gene_id_base), " unique genes and ", nrow(tier1_ase_top100), " gene-tissue rows.")

# Genes markes as ASE dissection targets: 
 
 ase_dissection <- ase_clean[
    !is.na(dissection_target) &
    dissection_target == TRUE
 ]

 tier1_ase_dissection <- ase_dissection[
    !is.na(gene_id_base) &
    gene_id_base != "",
    .(
        tissue = analysis_tissues
    ),
    by = gene_id_base
 ][
    ,
    `:=`(
        tier = 1L,
        tier_source = "ase_dissection",
        evidence_scope = "cross_tissue_target_expansion"
    )
 ]

 tier1_ase_dissection <- unique(tier1_ase_dissection,
 by = c(
    "gene_id_base",
    "tissue",
    "tier",
    "tier_source",
    "evidence_scope"
 ))

 message(
    "ASE dissection source contains ",
    uniqueN(tier1_ase_dissection$gene_id_base),
    " unique genes and ",
    nrow(tier1_ase_dissection),
    " gene-tissue rows."
 )
 
shortlist_genes <- inspect_input_file(
    file_path = upstream_target[["de_manuscript_shortlist"]],
    dataset_name = "de_manuscript_shortlist",
    n_preview = 4L
)

required_shortlist_cols <- c(
    "tissue", 
    "gene_id",
    "gene_name", 
    "feature_id"
)

missing_shortlist_cols <- setdiff(
    required_shortlist_cols,
    names(shortlist_genes)
)

if(length(missing_shortlist_cols) > 0L) {
    stop("de_manuscript_shortlist is missing columns: ",
    paste(missing_shortlist_cols, collapse = ", ")
    )
}

# Remove Ensembl version suffix from gene_id column:

shortlist_genes[
    ,
    gene_id_base := strip_ver(as.character(gene_id))
]

n_shortlist_genes_before_qc <- uniqueN(shortlist_genes$gene_id)

message("Shortlist contains ", n_shortlist_genes_before_qc, " shortlist genes before filtering." )

# Keep tissue recorded in DE shortlist:
tier1_de_shortlist <- unique(
    shortlist_genes[
        !is.na(gene_id_base) &
        gene_id_base != "" &
        !is.na(feature_id) & # leaving out feature ID column from final Tier 1 data given incongruity between three datasets. However, QC to check that feature_id does not contain empty values.
        feature_id != "" &
        !is.na(tissue) &
        tissue != "",
        .(
            gene_id_base,
            tissue = as.character(tissue),
            tier = 1L,
            tier_source = "de_shortlist",
            evidence_scope = "tissue_specific"
        )
    ],
    by = c(
        "gene_id_base",
        "tissue",
        "tier_source",
        "evidence_scope"
    )
)

message(
    "DE-shortlist source contains ",
    uniqueN(tier1_de_shortlist$gene_id_base),
    " unique genes and ",
    nrow(tier1_de_shortlist),
    " gene_tissue rows after QC filtering."
)

shared <- inspect_input_file(
    file_path = upstream_target[["ase_vs_de"]],
    dataset_name = "ase_vs_de",
    n_preview = 4L
)

required_shared_cols <- c(
    "feature_id",
    "tissue",
    "class"
)

missing_shared_cols <- setdiff(
    required_shared_cols, 
    names(shared)
)

if (length(missing_shared_cols) > 0L) {
    stop(
        "ase_vs_de is missing columns: ",
        paste(missing_shared_cols, collapse = ", ")
    )
}

message("ASE vs DE class value counts:")
print(
    shared[
        ,
        .N,
        by = class
    ][
        order(class)
    ]
)

message("ASE vs DE tissue value counts:")
print(
    shared[, .N, by = tissue][
        order(tissue)
    ]
)

# feature_id is already an Ensembl gene ID; remove version suffix.
shared[
    , gene_id_base := strip_ver(as.character(feature_id))
]

# Retain gene-tissue rows classified as shared ASE and DE signals:
shared_genes <- shared[
    !is.na(class) &
    class == "shared"]

# Retain tissue recorded in ASE-vs-DE file:
tier1_shared <- unique(
    shared_genes[
        !is.na(gene_id_base) &
        gene_id_base != "" &
        !is.na(tissue) &
        tissue != "",
        .(
            gene_id_base,
            tissue = as.character(tissue),
            tier = 1L,
            tier_source = "ase_de_shared",
            evidence_scope = "tissue_specific"
        )
    ],
    by = c(
        "gene_id_base",
        "tissue",
        "tier",
        "tier_source",
        "evidence_scope"
    )
)
message(
    "ASE-DE shared source contains ",
    uniqueN(tier1_shared$gene_id_base),
    " unique genes and ",
    nrow(tier1_shared),
    " gene-tissue rows."
)

# Combine Tier 1 evidence sources at source level.
tier1_long <- rbindlist(
    list(
        tier1_ase_dissection,
        tier1_ase_top100,
        tier1_de_shortlist,
        tier1_shared
    ),
    use.names = TRUE,
    fill = TRUE
)

# Tier 1 sources lack gene-set/module description; adding column to indicate evidence schema for three tiers.

tier1_long[, evidence_detail := NA_character_]

tier1_long <- unique(
    tier1_long,
    by = c(
        "gene_id_base",
        "tissue",
        "tier",
        "tier_source",
        "evidence_scope"
    )
)

# Collapse multiple evidence-source rows into one row for each gene_id_base x tissue combination (Tier 1 only):
tier1 <- aggregate_evidence(tier1_long)
setorder(tier1, tissue, gene_id_base)

# Checkpoint for duplication of gene_id_base x tissue combination:
tier1_duplicates <- tier1[, .N, by = .(gene_id_base, tissue)][N > 1L]
if (nrow(tier1_duplicates) > 0L) {
    print(tier1_duplicates)

    stop("Duplicates gene_id_base x tissue rows remain after Tier 1 aggregation.")
}

tier1_unique_gene_count <- uniqueN(tier1$gene_id_base)
message("Tier 1 contains ", tier1_unique_gene_count, " unique genes and ", nrow(tier1), " unique gene-tissue rows (before reference-bias and annotation filters).")
if (tier1_unique_gene_count < 100L || tier1_unique_gene_count > 500L) {
    message("NOTE: Tier 1 contains: ", tier1_unique_gene_count, " unique genes, outside the approximate 100-500 expectation. ", 
    "The ASE-DE shared rule alone contributes ", uniqueN(tier1_shared$gene_id_base), " genes. No post hoc filtering was applied. Genes were selected based on priority score, ase_dissection target, DE manuscript shortlist, and shared gene specifications. Genes were not filtered for LFSR value for Tier 1.")
}
message("Tier 1 checkpoint passed: each gene_id_base x tissue combination occurs only once.")

print(
    tier1[
    , 
    .N, 
    by = tissue
    ][
        order(tissue)
    ]
)

message("Tier 1 evidence-source combinations:")
print(
    tier1[
        , .N,
        by = tier_sources
    ][
        order(-N)
    ]
)

message("First ten final Tier 1 rows:")
print(
    head(
        tier1,
        10L
    )
)

# --- Tier 2 ---

tier2_interaction_genes <- parse_magma_gene_sets(
    upstream_target[["magma_gene_sets"]]
)

message(
    "Parsed ",
    uniqueN(tier2_interaction_genes$gene_set),
    " MAGMA gene sets and ",
    nrow(tier2_interaction_genes),
    " gene-set membership rows."
)

message("Available MAGMA gene-set names:")
print(
    sort(
        unique(tier2_interaction_genes$gene_set)
    )
)

# Keep DLPFC PSI gene sets and usage-related gene sets

tier2_magma_selected <- tier2_interaction_genes[
    grepl(
        "^DLPFC_PSI_",
        gene_set,
        ignore.case = TRUE
    ) |
    grepl(
        "_TRANSCRIPT_USAGE_",
        gene_set,
        ignore.case = TRUE
    ) |
    grepl(
        "_EXON_USAGE_",
        gene_set,
        ignore.case = TRUE
    )
]

if (nrow(tier2_magma_selected) == 0L) {
    stop(
        "No DLPFC PSI or usage-related MAGMA gene sets were selected. Review the printed MAGMA gene-set names."
    )
}

message("Selected MAGMA gene sets:")
print(
    tier2_magma_selected[
        , .N, by = gene_set
    ][
        order(gene_set)
    ]
)

# Obtain tissue from gene-set name:
tier2_magma_selected[
    ,
    tissue := fifelse(
        grepl("^CAUDATE", gene_set, ignore.case = TRUE),
        "Caudate",
        fifelse(
            grepl("^DLPFC", gene_set, ignore.case = TRUE),
            "DLPFC",
            fifelse(
                grepl("^HIPPOCAMPUS", gene_set, ignore.case = TRUE),
                "Hippocampus",
                NA_character_
            )
        )
    )
]

# Check if selected gene sets are not assigned to the analysis tissues:
unassigned_magma_sets <- unique(
    tier2_magma_selected[
        is.na(tissue),
        gene_set
    ]
)

if (length(unassigned_magma_sets) > 0L) {
    stop(
        "Could not assign these MAGMA gene sets to a tissue: ",
        paste(unassigned_magma_sets, collapse = ", ")
    )
}

# Convert Entrez IDs in MAGMA file to Ensembl IDs.
entrez_to_ensembl <- AnnotationDbi::select(
    org.Hs.eg.db,
    keys = unique(tier2_magma_selected$entrez_id),
    keytype = "ENTREZID",
    columns = "ENSEMBL"
)

entrez_to_ensembl <- as.data.table(
    entrez_to_ensembl
)

setnames(
    entrez_to_ensembl,
    old = c("ENTREZID", "ENSEMBL"),
    new = c("entrez_id", "gene_id_base")
)

entrez_to_ensembl <- unique(
    entrez_to_ensembl[
        !is.na(gene_id_base) &
        gene_id_base != ""
    ]
)

message(
    uniqueN(entrez_to_ensembl$entrez_id),
    " of ",
    uniqueN(tier2_magma_selected$entrez_id),
    " selected Entrez IDs mapped to an Ensembl gene ID"
)

# Log one-to-many Entrez -> Ensembl mappings.
entrez_multi_map <- entrez_to_ensembl[
    , .(n_ensembl = uniqueN(gene_id_base)), by = entrez_id][n_ensembl > 1L]
message(
    nrow(entrez_multi_map), " Entrez IDs mapped to more than one Ensembl ID",
    if (nrow(entrez_multi_map) > 0L) {
        paste0(
            " (max ", max(entrez_multi_map$n_ensembl), 
            " Ensembl IDs; ", sum(entrez_multi_map$n_ensembl),
            " Ensembl IDs in total from these Entrez IDs)."
        )
    } else { "."

    })

if (nrow(entrez_multi_map) > 0L) {print(head(entrez_multi_map[order(-n_ensembl)], 10L))}

# Join MAGMA records to Ensembl IDs.

tier2_magma <- merge(
    tier2_magma_selected,
    entrez_to_ensembl,
    by = "entrez_id",
    all = FALSE,
    allow.cartesian = TRUE
)

tier2_magma <- unique(
    tier2_magma[
        !is.na(gene_id_base) &
        gene_id_base != "",
        .(
            gene_id_base,
            tissue,
            tier = 2L,
            tier_source = "magma_interaction_set",
            evidence_scope = "tissue_specific",
            evidence_detail = gene_set
        )
    ],
    by = c(
        "gene_id_base",
        "tissue",
        "tier",
        "tier_source",
        "evidence_detail"
    )
)

message(
    "MAGMA Tier 2 evidence contains ",
    uniqueN(tier2_magma$gene_id_base),
    " unique genes and ",
    nrow(tier2_magma),
    " gene-set membership rows."
)

# Read and inspect WGCNA high priority modules 

tier2_wgcna_hp_modules <- inspect_input_file(
    file_path = upstream_target[["wgcna_high_priority"]],
    dataset_name = "wgcna_high_priority",
    n_preview = 6L
)

required_wgcna_hp_cols <- c(
    "region",
    "module"
)

missing_wgcna_hp_cols <- setdiff(
    required_wgcna_hp_cols,
    names(tier2_wgcna_hp_modules)
)

if (length(missing_wgcna_hp_cols) > 0L) {
    stop(
        "wgcna_high_priority is missing columns: ",
        paste(missing_wgcna_hp_cols, collapse = ", ")
    )
}

message("High-priority WGCNA modules:")
hp_print_cols <- intersect(c("region", "module", "evidence_source", "confidence_score"), names(tier2_wgcna_hp_modules))
print(tier2_wgcna_hp_modules[, ..hp_print_cols])

message("High-priority WGCNA modules per region:")
print(tier2_wgcna_hp_modules[, .N, by = region][order(region)]
)
# Read the tissue specific gene-to-module membership tables:
tier2_wgcna_caudate <- inspect_input_file(
    file_path = upstream_target[["wgcna_modules_caudate"]],
    dataset_name = "wgcna_caudate",
    n_preview = 2L
)

tier2_wgcna_dlpfc <- inspect_input_file(
    file_path = upstream_target[["wgcna_modules_dlpfc"]],
    dataset_name = "wgcna_dlpfc",
    n_preview = 2L
)

tier2_wgcna_hippocampus <- inspect_input_file(
    file_path = upstream_target[["wgcna_modules_hippocampus"]],
    dataset_name = "wgcna_hippocampus",
    n_preview = 2L
)

# Clean the embedded header row and harmonize Ensembl IDs.
tier2_wgcna_caudate <- prepare_wgcna_membership(
    tier2_wgcna_caudate
)

tier2_wgcna_dlpfc <- prepare_wgcna_membership(
    tier2_wgcna_dlpfc
)

tier2_wgcna_hippocampus <- prepare_wgcna_membership(
    tier2_wgcna_hippocampus
)

wgcna_membership_tables <- list(
    caudate = tier2_wgcna_caudate,
    dlpfc = tier2_wgcna_dlpfc,
    hippocampus = tier2_wgcna_hippocampus
)

region_to_tissue <- c(
    caudate = "Caudate",
    dlpfc = "DLPFC",
    hippocampus = "Hippocampus"
)

tier2_wgcna_rows <- list()

for (i in seq_len(nrow(tier2_wgcna_hp_modules))) {
    region_name <- tolower(
        as.character(
            tier2_wgcna_hp_modules$region[[i]]
        )
    )

    module_name <- as.character(
        tier2_wgcna_hp_modules$module[[i]]
    )

    if (!region_name %in% names(wgcna_membership_tables)) {
        stop(
            "No WGCNA membership table was found for region: ",
            region_name
        )
    }

    membership <- wgcna_membership_tables[[region_name]]

    module_genes <- membership[
        module == module_name & 
        !is.na(gene_id_base) &
        gene_id_base != "",
        .(
            gene_id_base
        )
    ]

    if (nrow(module_genes) == 0L) {
        stop(
            "No genes were found for WGCNA region/module: ",
            region_name,
            "/",
            module_name
        )
    }

    module_genes[
        , 
        `:=`(
            tissue = region_to_tissue[[region_name]],
            tier = 2L,
            tier_source = "wgcna_high_priority_module",
            evidence_scope = "tissue_specific",
            evidence_detail = paste0(
                region_to_tissue[[region_name]],
                "_",
                module_name
            )
        )
    ]

    tier2_wgcna_rows[[i]] <- module_genes

    message(
        "Expanded WGCNA module ",
        region_to_tissue[[region_name]],
        "/",
        module_name,
        ": ",
        uniqueN(module_genes$gene_id_base),
        " genes."
    )
}

# Combine high priority WGCNA modules:
tier2_wgcna <- rbindlist(
    tier2_wgcna_rows,
    use.names = TRUE,
    fill = TRUE
)

tier2_wgcna <- unique(
    tier2_wgcna,
    by = c(
        "gene_id_base",
        "tissue",
        "tier",
        "tier_source",
        "evidence_detail"
    )
)

message(
    "WGCNA Tier 2 evidence contains ",
    uniqueN(tier2_wgcna$gene_id_base),
    " unique genes and ",
    nrow(tier2_wgcna),
    " gene-module membership rows."
)

# Combine Tier 2 evidence at source level:
tier2_long <- rbindlist(
    list(
        tier2_magma,
        tier2_wgcna
    ),
    use.names = TRUE,
    fill = TRUE
)

tier2_long <- unique(
    tier2_long,
    by = c(
        "gene_id_base",
        "tissue",
        "tier", 
        "tier_source",
        "evidence_detail"
    )
)

# Document Tier 2 tissue coverage by source: 
message("Tier 2 gene-tissue evidence rows by tissue and source (before tier merge):")
print(
    tier2_long[, .(n_genes = uniqueN(gene_id_base)), by = .(tissue, tier_source)][order(tissue, tier_source)]
)
missing_tier2_tissues <- setdiff(analysis_tissues, unique(tier2_long$tissue))
if (length(missing_tier2_tissues) > 0L) {
    message(
        "NOTE: Tier 2 has no evidence for: ", paste(missing_tier2_tissues, collapse = ", "),
        " . Selected MAGMA set tissues: ", paste(sort(unique(tier2_magma$tissue)), collapse = ", "),
        " . WGCNA high-priority module regions: ", paste(sort(unique(tier2_wgcna$tissue)), collapse = ", "),
        " . This reflects the upstream gene-set/module selection, not a filtering step here."
    )
}

# Create one row per gene_id_base x tissue (Tier 2 only):
tier2 <- aggregate_evidence(tier2_long)

setorder(
    tier2,
    tissue,
    gene_id_base
    )

# Tier 2 Checkpoints:
tier2_duplicates <- tier2[
    , 
    .N, 
    by = .(
        gene_id_base, 
        tissue
    )
][
    N > 1L
]

if (nrow(tier2_duplicates) > 0L) {
    print(tier2_duplicates)

    stop(
        "Duplicate gene_id_base x tissue rows remain after Tier 2 aggregation."
    )
}

message(
    "Tier 2 contains ",
    uniqueN(tier2$gene_id_base),
    " unique genes and ",
    nrow(tier2),
    " unique gene-tissue rows."
)

message("Tier 2 row counts by tissue:")
print(
    tier2[
        ,
        .N,
        by = tissue
    ][
        order(tissue)
    ]
)

message("Tier 2 evidence-source combinations:")
print(
    tier2[
        ,
        .N,
        by = tier_sources
    ][
        order(-N)
    ]
)

message("First 10 final Tier 2 rows:")
print(
    head(
        tier2,
        10L
    )
)

message("Tier 2 checkpoint passed: each gene_id_base x tissue combination occurs only once.")

# --- Tier 3 ---

 message("Building Tier 3 evidence.")
 message("Tier 3 LFSR threshold: ", lfsr_thr)

 tier3_de_mash <- inspect_input_file(
    file_path = upstream_target[["de_mash_summary"]],
    dataset_name = "de_mash_summary",
    n_preview = 4L
)
# original code for file and data review (commented to remove redundancy for downstream use):
# tier3_de_interaction <- inspect_input_file(file_path = upstream_target[["de_interaction_results"]], dataset_name = "de_interaction_results", n_preview = 6L)

# ASE proj3win evidence

required_ase_tier3_cols <- c(
    "feature_id",
    "tissue",
    "ase_lfsr",
    "ase_peak_win"
)

missing_ase_tier3_cols <- setdiff(
    required_ase_tier3_cols,
    names(shared)
)

if (length(missing_ase_tier3_cols) > 0L) {
    stop(
        "The ASE-versus-DE table is missing required Tier 3 columns:",
        paste(missing_ase_tier3_cols, collapse = ", ")
    )
}

message("Available ASE peak-window values:")
print(
    sort(unique(shared$ase_peak_win)
    )
)

tier3_ase <- unique(
    shared[
        ase_peak_win %chin% c("early", "mid", "late") &
        !is.na(ase_lfsr) &
        ase_lfsr < lfsr_thr,
        .(
            gene_id_base = strip_ver(feature_id),
            tissue = as.character(tissue),
            tier = 3L,
            tier_source = "ase_proj3win_lfsr",
            evidence_scope = "tissue_specific",
            evidence_detail = NA_character_
        )
    ]
)

message("ASE Tier 3 evidence contains ",
uniqueN(tier3_ase$gene_id_base),
" unique genes and ",
nrow(tier3_ase),
" gene-tissue rows."
)

# DE PSI proj3win evidence using tissue_min_lfsr across three projected windows.

tier3_de_interaction <- fread(
    upstream_target[["de_interaction_results"]],
    select = c(
        "gene_id",
        "feature_id",
        "tissue",
        "feature_type",
        "tissue_min_lfsr",
        "significant_tissue_lfsr0.05",
        "early_min_lfsr",
        "mid_min_lfsr",
        "late_min_lfsr"
    )
)

message("Available DE interaction feature types:")
print(
    sort(
        unique(tier3_de_interaction$feature_type)
    )
)

de_psi_label <- "PSI"

if (!de_psi_label %chin% tier3_de_interaction$feature_type) {
    stop(
        "Specified PSI feature type not found: ",
        de_psi_label
    )
}
psi <- tier3_de_interaction[feature_type == de_psi_label]

# Check that tissue_min_lfsr is minimum of three projected windows.
psi_window_check <- psi[
    , {recomputed <- suppressWarnings(
        pmin(early_min_lfsr, mid_min_lfsr, late_min_lfsr, na.rm = TRUE)
    )
    both_present <- !is.na(tissue_min_lfsr) & !is.na(recomputed)
    .(
        n_rows = .N,
        all_equal = isTRUE(all.equal(tissue_min_lfsr, recomputed)),
        n_na_mismatch = sum(is.na(tissue_min_lfsr) != is.na(recomputed)),
        n_value_mismatch = sum(
            abs(tissue_min_lfsr[both_present] - recomputed[both_present]) > 1e-8
        )
    )}, by = tissue
]
message("Check: PSI tissue_min_lfsr == min(early, mid, late window LFSR), by tissue:")
print(psi_window_check)

if (any(psi_window_check$n_na_mismatch > 0L | psi_window_check$n_value_mismatch > 0L)) {
    stop("PSI tissue_min_lfsr does not equal the minimum of the three projected-window LFSRs. ",
    "The Tier 3 'DE PSI proj3win' rule needs to be redefined (for example, using pmin() of the window columns) before Tier 3 is built.")
}

message("PSI window check passed: tissue_min_lfsr equals the minimum of the three projected windows.")

# PSI events mapping to more than one genes. Can use strip_ver() on strings that may produce junk ID. Rrequires splitting.
multi_gene_pattern <- "[,;|]"
n_psi_multi_gene <- psi[!is.na(gene_id) & grepl(multi_gene_pattern, gene_id), .N]
message("PSI rows with more than one gene in gene_id: ", n_psi_multi_gene)

if (n_psi_multi_gene > 0L) {
    print(head(psi[grepl(multi_gene_pattern, gene_id), .(feature_id, tissue, gene_id)], 10L))
    message("These PSI events are split so each listed gene receives PSI evidence.")
}

psi[, psi_row := .I]
psi_long <- psi[
    , .(gene_id_single = trimws(unlist(strsplit(as.character(gene_id), multi_gene_pattern)))), by = .(psi_row, tissue, tissue_min_lfsr)
]

tier3_de_psi <- unique(
    psi_long[
        !is.na(tissue_min_lfsr) & tissue_min_lfsr < lfsr_thr & !is.na(gene_id_single) & gene_id_single != "", .(
            gene_id_base = strip_ver(gene_id_single),
            tissue = as.character(tissue),
            tier = 3L,
            tier_source = "de_psi_proj3win_lfsr",
            evidence_scope = "tissue_specific", 
            evidence_detail = NA_character_
        )
    ]
)

n_psi_bad_ids <- tier3_de_psi[!grepl("^ENSG[0-9]+$", gene_id_base), .N]

if (n_psi_bad_ids > 0L) {
    print(head(tier3_de_psi[!grepl("^ENSG[0-9]+$", gene_id_base)], 10L))
    stop(
        n_psi_bad_ids, " DE PSI Tier 3 rows have gene IDs that are not clean Ensembl gene IDs after splitting."
    )
}
message("DE PSI Tier 3 evidence contains ", uniqueN(tier3_de_psi$gene_id_base), " unique genes and ", nrow(tier3_de_psi), " gene-tissue rows.")

# Combine Tier 3 evidence: 
tier3_evidence <- rbindlist(
    list(tier3_ase, tier3_de_psi), use.names = TRUE, fill = TRUE
)

tier3_evidence <- tier3_evidence[!is.na(gene_id_base) & gene_id_base != "" & !is.na(tissue) & tissue != ""]

if (nrow(tier3_evidence) == 0L) {
    stop("No genes met the Tier 3 criteria. ", 
    "Check ASE peak-window and DE PSI feature-type values.")
}

tier3 <- aggregate_evidence(tier3_evidence)

message(
    "Final Tier 3 candidate table contains ",
    uniqueN(tier3$gene_id_base),
    " unique genes and ",
    nrow(tier3),
    " gene-tissue rows."
)

message("Tier 3 source combinations:")
print(
    tier3[
        ,
        .N,
        by = tier_sources
    ][order(-N)]
)

# Merge tiers at source level

evidence_cols <- c(
    "gene_id_base", "tissue", "tier", "tier_source", "evidence_scope", "evidence_detail"
)

evidence_long <- rbindlist(lapply(list(tier1_long, tier2_long, tier3_evidence), function(dt) dt[, ..evidence_cols]), use.names = TRUE)
evidence_long <- evidence_long[!is.na(gene_id_base) & gene_id_base != "" & !is.na(tissue) & tissue != ""]
unclassified_sources <- setdiff(unique(evidence_long$tier_source), c(ase_sources, non_ase_sources))
if (length(unclassified_sources) > 0L) {
    stop("tier_source values not classified as ASE or non-ASE: ", paste(unclassified_sources, collapse = ", "))
}
evidence_long[, `:=`(
    is_ase_source = tier_source %chin% ase_sources, ref_bias_flagged = gene_id_base %chin% reference_bias_genes
)]

bad_ids <- evidence_long[!grepl("^ENSG[0-9]+$", gene_id_base)]
if (nrow(bad_ids) > 0L) {
    print(bad_ids[, .N, by = tier_source])
    warning(nrow(bad_ids), " evidence rows have gene IDs that are not clean Ensembl gene IDs.")
}

# Reference bias exclusion: Build all three versions to document in log
gene_tiers_pre_refbias <- aggregate_evidence(evidence_long)

gene_tiers_gene_wide <- aggregate_evidence(evidence_long[ref_bias_flagged == FALSE])

gene_tiers_ase_evidence_only <- aggregate_evidence(evidence_long[!(ref_bias_flagged & is_ase_source)])

# DIagnostic: flagged gene-tissue rows and if ASE source present.
removed <- gene_tiers_pre_refbias[gene_id_base %chin% reference_bias_genes]

removed[
    , has_ase_source := vapply(
        strsplit(tier_sources, "|", fixed = TRUE),
        function(s) any(s %chin% ase_sources),
        logical(1)
    )
]

message("Reference-bias-flagged gene-tissue rows, by pre-exclusion tier and ASE-source status:")
print(removed[, .N, by = .(tier, has_ase_source)][order(tier, has_ase_source)])

message(removed[
    has_ase_source == FALSE, .N
    ], " flagged gene-tissue rows (",
    uniqueN(removed[has_ase_source == FALSE, gene_id_base]), " genes) have no ASE-derived source and are removed only under 'gene_wide'.")

# Diagnostic: where flagged rows land under ASE-evidence-only rule (NA = dropped if only ASE evidence supports row).
ref_bias_migration <- merge(
    removed[, .(gene_id_base, tissue, tier_before = tier)], gene_tiers_ase_evidence_only[
        , .(gene_id_base, tissue, tier_ase_evidence_only = tier)
    ], by = c("gene_id_base", "tissue"), all.x = TRUE
)

message("Tier migration of flagged rows under 'ase_evidence_only' (NA = dropped):")
print(ref_bias_migration[
    , .N, by = .(tier_before, tier_ase_evidence_only)
][
    order(tier_before, tier_ase_evidence_only)
])

ref_bias_mode_summary <- rbindlist(
    list(
        before_exclusion = gene_tiers_pre_refbias[
            , .(gene_tissue_rows = .N, unique_genes = uniqueN(gene_id_base)), by = tier
        ], 
        gene_wide = gene_tiers_gene_wide[
            , .(gene_tissue_rows = .N, unique_genes = uniqueN(gene_id_base)), by = tier
        ], 
        ase_evidence_only = gene_tiers_ase_evidence_only[
            , .(gene_tissue_rows = .N, unique_genes = uniqueN(gene_id_base)), by = tier
        ]
    ), idcol = "mode"
)

message("Tier sizes under each reference-bias mode (before annotation filtering):")
print(ref_bias_mode_summary[order(mode, tier)])

gene_tiers <- switch(ref_bias_exclusion_mode, gene_wide = gene_tiers_gene_wide, ase_evidence_only = gene_tiers_ase_evidence_only)
message("Applied reference-bias mode '", ref_bias_exclusion_mode, "': removed ", nrow(gene_tiers_pre_refbias) - nrow(gene_tiers), " gene_tissue rows.")

# Join gene-annotation.tsv for coordinates:

gene_annotation <- fread(
    upstream_target[["gene_annotation"]],
    select = c(
        "gene_id", "gene_name", "gene_biotype", "chrom", "start", "end", "strand", "length"
    )
)

gene_annotation[, gene_id_base := strip_ver(as.character(gene_id))]

gene_annotation <- unique(gene_annotation[
    !is.na(gene_id_base) & gene_id_base != "",
     .(gene_id_base, 
     gene_name = as.character(gene_name), 
     gene_biotype = as.character(gene_biotype), 
     chrom = as.character(chrom), 
     start = as.integer(start),
     end = as.integer(end), 
     strand = as.character(strand),
     length = as.integer(length))], 
     by = "gene_id_base")

n_before_annotation <- nrow(gene_tiers)

removed_by_annotation <- gene_tiers[!gene_id_base %chin% gene_annotation$gene_id_base]

message("Gene-tissue rows absent from gene-annotation.tsv, by tier:")
print(removed_by_annotation[, .N, by = tier][order(tier)])

# Remove genes absent from gene-annotation.tsv:
gene_tiers <- gene_annotation[
    gene_tiers,
    on = "gene_id_base",
    nomatch = 0L
]

message(
    "Annotation filtering removed ",
    n_before_annotation - nrow(gene_tiers),
    " gene-tissue rows."
)
stopifnot(!anyNA(gene_tiers[tier == 1L, .(chrom, start, end)]))

# Create cis-window coordinates
gene_tiers[
    ,
    `:=`(
        cis_start = pmax(
            1L,
            start - as.integer(cis_window_bp)
        ),
        cis_end = end + as.integer(cis_window_bp)
    )
]

# Add GTEx tissue names:
region_tissue_config <- read_yaml(
    here("colocalization/common/region_tissue_map.yaml")
)

region_tissue_map <- unlist(
    region_tissue_config$primary,
    use.names = TRUE
)

gene_tiers[
    ,
    gtex_tissue := unname(
        region_tissue_map[as.character(tissue)]
    )
]

if (anyNA(gene_tiers$gtex_tissue)) {
    missing_tissues <- unique(
        gene_tiers[
            is.na(gtex_tissue),
            tissue
        ]
    )

    stop(" Missing GTEx tissue mappings for: ",
    paste(missing_tissues, collapse = ", "))
}

# Final tier table

final_cols <- c(
    "gene_id_base",
    "gene_name",
    "gene_biotype",
    "tissue",
    "gtex_tissue",
    "tier",
    "tier_sources",
    "assigned_tier_sources", 
    "assigned_tier_scope",
    "evidence_scope",
    "tier_evidence",
    "chrom",
    "start",
    "end",
    "strand",
    "length",
    "cis_start",
    "cis_end"
)

setcolorder(gene_tiers, final_cols)

setorder(gene_tiers, tier, tissue, gene_id_base)

gene_tier_duplicates <- gene_tiers[
    , .N, by = .(
        gene_id_base,
        tissue
    )
][
    N > 1L
]

stopifnot(nrow(gene_tier_duplicates) == 0L)

message("Final tier counts:")
print(gene_tiers[, .N, by = tier][order(tier)])

message("Final tier counts by tissue:")
print(gene_tiers[, .N, by = .(tier, tissue)][order(tier, tissue)])

message("Final Tier 1 rows by tissue and assigned-tier evidence scope:")
print(gene_tiers[tier == 1L, .N, by = .(tissue, assigned_tier_scope)][order(tissue, assigned_tier_scope)])

message("Final unique Tier 1 genes: ", uniqueN(gene_tiers[tier == 1L, gene_id_base]))

# Tier 1 colocalization target table:
coloc_target_loci <- copy(gene_tiers[tier == 1L])

coloc_target_loci[, target_class := "tier1"]

setcolorder(coloc_target_loci, append(final_cols, "target_class", after = which(final_cols == "gtex_tissue")))

# Final outputs:
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

gene_tiers_file <- file.path(outdir, "gene_tiers.tsv.gz")

coloc_target_loci_file <- file.path(outdir, "coloc_target_loci.tsv.gz")

fwrite(gene_tiers, gene_tiers_file, sep = "\t", na = "NA")

fwrite(coloc_target_loci, coloc_target_loci_file, sep = "\t", na = "NA")

message("Wrote: ", gene_tiers_file)
message("Wrote: ", coloc_target_loci_file)
message("Freeze tier table before opening any coloc results.")

sessionInfo()