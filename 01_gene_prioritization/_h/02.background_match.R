#!/usr/bin/env Rscript
## 01_gene_prioritization/02.background_match.R
## STUDENT WORKBOOK — length-matched background genes for enrichment (module 05).
##
## Input:  coloc_target_loci.tsv.gz, gene_tiers.tsv.gz, gene-annotation.tsv, ase_vs_de, ase_locus_priority, de_interaction_results, GTEx per-tissue gene tables
## Output: background_genes.tsv.gz, background_target_loci.tsv.gz (coloc runs), tier1_match_status.tsv.gz

suppressPackageStartupMessages({
    library(here)
    library(data.table)
    library(yaml)
})

strip_ver <- function(x) sub("\\.[0-9]+$", "", x)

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

config_choice <- function(value, key, allowed, default) {
    if (is.null(value)) {
        message("NOTE: '", key, "' is not set in coloc_config.yaml; using default '", default, "'.")
        return(default)
    }
    value <- as.character(value)
    if (length(value) != 1L || !value %chin% allowed) {
        stop("coloc_config.yaml '", key, "' must be one of: ", 
        paste(allowed, collapse = ", "))
    }
    value
}

# Broad biotype classes for matching. Exact GENCODE biotype are too fine-grained.
classify_biotype <- function(x) {
    fcase(
        x == "protein_coding", "protein_coding",
        x %chin% c(
            "lncRNA", "lincRNA", "antisense", "processed_transcript", "sense_intronic", "sense_overlapping", "bidirectional_promoter_lncRNA"), 
            "lncRNA", 
            grepl("pseudogene", x), "pseudogene", default = "other"
        )
}

#########################################################
outdir <- here("colocalization/01_gene_prioritization/_m")

paths <- read_yaml(here("colocalization/common/paths.yaml"))
config <- read_yaml(here("colocalization/common/coloc_config.yaml"))

upstream <- unlist(paths$upstream, use.names = TRUE)

required_upstream <- c("gene_annotation", "ase_vs_de", "ase_locus_priority", "de_interaction_results")

missing_upstream <- setdiff(required_upstream, names(upstream))
if (length(missing_upstream) > 0L) {
    stop("Missing required entries in paths$upstream: ", paste(missing_upstream, collapse = ", "))
}

upstream_target <- vapply(upstream[required_upstream], function(p) here(p), character(1))
if (is.null(config$gtex_input_dir)) stop("coloc_config.yaml must define 'gtex_input_dir'.")
if (is.null(paths$colocalization$gtex_manifest)) stop("paths.yaml must define 'gtex_manifest' under colocalization.")

cis_window_bp <- as.integer(
    require_scalar_number(config$cis_window_primary_bp, "cis_window_primary_bp"))

egene_qval_thr <- require_scalar_number(config$egene_qval_threshold, "egene_qval_threshold")

ref_bias_exclusion_mode <- config_choice(
    config$ref_bias_exclusion_mode, "ref_bias_exclusion_mode", allowed = c("gene_wide", "ase_evidence_only"), default = "gene_wide"
)

ref_bias_na_rule <- config_choice(
    config$ref_bias_na_rule, "ref_bias_na_rule", allowed = c("flagged", "unflagged"), default = "flagged"
)

background_exclude_tiers <- config_choice(
    config$background_exclude_tiers, "background_exclude_tiers", 
    allowed = c("tier1_only", "all_tiers"), default = "tier1_only")

background_gtex_match <- config_choice(
    config$background_gtex_match, "background_gtex_match", allowed = c("tested", "egene_status"), default = "tested")

background_k <- 7L
length_windows <- c(0.20, 0.30, 0.50) # relaxed in case < k candidates of optimal length 0.20
random_seed <- 123L

message("Primary cis window (bp): ", cis_window_bp)
message("Reference-bias exclusion mode: ", ref_bias_exclusion_mode)
message("Reference-bias NA rule: ", ref_bias_na_rule)
message("Background tier exclusion: ", background_exclude_tiers)
message("Background GTEx matching: ", background_gtex_match)
message("Matches per Tier-1 target (k): ", background_k)
message("Length windows tried in order: ±", paste0(100 * length_windows, "%", collapse = ", ±"))
message("Random seed: ", random_seed)

gtex_gene_file_template <- file.path(config$gtex_input_dir, "{gtex_tissue}.v11.eGenes.txt.gz")
gtex_gene_col <- "gene_id"
gtex_qval_col <- "qval"

gtex_manifest_file <- here(paths$colocalization$gtex_manifest)

if (file.exists(gtex_manifest_file)) {
    message("GTEx manifest (first 20 rows) - check the file pattern from gtex_gene_file_template above against manifest rows:")
    print(head(fread(gtex_manifest_file), 20L))
}

read_gtex_genes <- function(gtex_tissue) {
    file_path <- here(gsub("{gtex_tissue}", gtex_tissue, gtex_gene_file_template, fixed = TRUE))

    if (!file.exists(file_path)) {
        stop("GTEx gene table not found for ", gtex_tissue, ": ", file_path, "\nUpdate gtex_gene_file_template to match the GTEx manifest.")
    }

    if (grepl("\\.parquet$", file_path)) {
        if(!requireNamespace("arrow", quietly = TRUE)) {
            stop("Reading ", file_path, " requires the arrow package.")
        }
        tbl <- arrow::read_parquet(file_path, as_data_frame = FALSE)
        keep <- intersect(c(gtex_gene_col, gtex_qval_col), names(tbl))
        dt <- as.data.table(as.data.frame(tbl[, keep]))
    } else {
        header <- names(fread(file_path, nrows = 0L))
        keep <- intersect(c(gtex_gene_col, gtex_qval_col), header)
        dt <- fread(file_path, select = keep)
    }
    
    if (!gtex_gene_col %chin% names(dt)) {
        stop("GTEx gene table ", file_path, " has no '", gtex_gene_col, "' column.")
    }

    has_qval <- gtex_qval_col %chin% names(dt)

    if (!has_qval && background_gtex_match == "egene_status") {
        stop("background_gtex_match = 'egene_status' needs a '", gtex_qval_col, "' column in ", file_path)
    }

    out <- data.table(
        gene_id_base = strip_ver(as.character(dt[[gtex_gene_col]])),
        gtex_egene = if (has_qval) dt[[gtex_qval_col]] < egene_qval_thr else NA
        )
    out <- out[
        !is.na(gene_id_base) & gene_id_base != "", 
        .(gtex_egene = if (has_qval) any (gtex_egene %in% TRUE) else NA),
        by = gene_id_base
    ]

    out[, gtex_tissue := gtex_tissue]

    message(
        "GTEx ", gtex_tissue, ": ", nrow(out), " genes", 
        if (has_qval) paste0(", ", out[gtex_egene == TRUE, .N], " eGenes (qval < ", egene_qval_thr, ")") else ""
    )
    out
}

# Read inputs:

target_loci <- fread(file.path(outdir, "coloc_target_loci.tsv.gz")) # tier 1 coloc target loci

gene_tiers <- fread(file.path(outdir, "gene_tiers.tsv.gz"), select = c("gene_id_base", "tissue", "tier", "tier_sources"))

gene_annotation <- fread(upstream_target[["gene_annotation"]], select = c("gene_id", "gene_name", "gene_biotype", "chrom", "start", "end", "strand", "length"))

gene_annotation[, gene_id_base := strip_ver(gene_id)]

# One annotation row per gene

gene_annotation <- unique(gene_annotation[
    !is.na(gene_id_base) & gene_id_base != "",
    .(
        gene_id_base, 
        gene_name = as.character(gene_name),
        gene_biotype = as.character(gene_biotype),
        chrom = as.character(chrom),
        start = as.integer(start),
        end = as.integer(end),
        strand = as.character(strand),
        length = as.integer(length))
], by = "gene_id_base"
)
# classify_biotype function created above classifies gene_biotype to "protein_coding", "lncRNA", "pseudogene", or "other" (miRNA, etc.)
gene_annotation[, biotype_class := classify_biotype(gene_biotype)] 

# Create Universe: genes tested in ASE or DE
ase_vs_de_ids <- unique(fread(upstream_target[["ase_vs_de"]], select = "feature_id")$feature_id)

ase_priority <- fread(upstream_target[["ase_locus_priority"]], select = c("feature_id", "ref_bias_clean"))

de_ids <- unique(fread(upstream_target[["de_interaction_results"]], select = "gene_id")$gene_id)

n_multi_gene_de <- sum(grepl("[,;|]", de_ids))
message("de_interaction_results gene_id entries listing more than one gene: ", n_multi_gene_de, " (split so each gene joins the universe).")
de_ids <- unique(trimws(unlist(strsplit(as.character(de_ids), "[,;|]"))))
de_ids <- de_ids[!is.na(de_ids) & de_ids != ""]

universe <- rbindlist(list(
    data.table(gene_id_base = strip_ver(ase_vs_de_ids), universe_source = "ase_vs_de"),
    data.table(gene_id_base = strip_ver(unique(ase_priority$feature_id)), universe_source = "ase_locus_priority"),
    data.table(gene_id_base = strip_ver(de_ids), universe_source = "de_interaction")
))

universe <- universe[
    !is.na(gene_id_base) & gene_id_base != "", 
    .(universe_source = paste(sort(unique(universe_source)), collapse = "|")),
    by = gene_id_base
]

message("Unique genes in the ASE and DE universe: ", nrow(universe))
message("Universe genes by source combination:")
print(universe[, .N, by = universe_source][order(-N)])

tier1_genes <- unique(target_loci$gene_id_base)
tier1_not_in_universe <- setdiff(tier1_genes, universe$gene_id_base)

message("Tier 1 genes not in the ASE/DE universe: ", length(tier1_not_in_universe))

if (length(tier1_not_in_universe) > 0L) {
    print(unique(target_loci[gene_id_base %chin% tier1_not_in_universe, .(gene_id_base, gene_name, gene_biotype, tissue, tier_sources)]))
}

# Reference-bias flag using rule from previous module 01.build_gene_tiers.R
ase_priority[, gene_id_base := strip_ver(feature_id)]

ase_priority[, ref_bias_flagged := (ref_bias_clean %in% FALSE) | (ref_bias_na_rule == "flagged" & is.na(ref_bias_clean))]

reference_bias_genes <- unique(ase_priority[ref_bias_flagged == TRUE, gene_id_base])

message("Reference-bias-flagged genes: ", length(reference_bias_genes), " (should match the count in 01.build_gene_tiers.R log).")

# Background pool
excluded_tiered_genes <- if (background_exclude_tiers == "tier1_only") {
    unique(gene_tiers[tier == 1L, gene_id_base])
} else {
    unique(gene_tiers$gene_id_base)
}

pool <- universe[!gene_id_base %chin% excluded_tiered_genes]
message("Pool after excluding tiered genes (", background_exclude_tiers, "): ", nrow(pool), " genes (", length(excluded_tiered_genes), " excluded).")

if (ref_bias_exclusion_mode == "gene_wide") {
    n_before <- nrow(pool)
    pool <- pool[!gene_id_base %chin% reference_bias_genes]
    message("Removed ", n_before - nrow(pool), " reference-bias-flagged genes from the pool (gene_wide mode).")
}
n_before <- nrow(pool)

pool <- gene_annotation[pool, on = "gene_id_base", nomatch = 0L]

pool <- pool[
    !is.na(chrom) & chrom != "" &
    !is.na(start) & 
    !is.na(end) & 
    !is.na(length) & length > 0L
]

message("Pool genes with usable annotation: ", nrow(pool), " (", n_before - nrow(pool), " dropped).")

pool[, ref_bias_flagged := gene_id_base %chin% reference_bias_genes]

# GTEx testability: one pool row per gene x tissue where gene is in GTEx
tissue_map <- unique(target_loci[, .(tissue, gtex_tissue)])

if (anyDuplicated(tissue_map$tissue) > 0L || anyNA(tissue_map$gtex_tissue)) {
    stop("Each tissue in coloc_target_loci must map to exactly one non-missing gtex_tissue.")
}

gtex_genes <- rbindlist(lapply(tissue_map$gtex_tissue, read_gtex_genes))
# Uses above function to read_gtex_genes files using arrow for parquet and fread() for txt.gz files to select gtex qval and gene columns.

pool_by_tissue <- gtex_genes[pool, on = "gene_id_base", nomatch = 0L, allow.cartesian = TRUE]
pool_by_tissue <- tissue_map[pool_by_tissue, on = "gtex_tissue"]

setkeyv(pool_by_tissue, c("tissue", "chrom", "biotype_class"))
#### New code added to check for matching GTEx genes without adding duplicate regions without corresponding genes. Previous version failed to match GTEx genes x tissue, adding GTEx tissue to all genes, resulting in set of gene_not_in_tissue output (Evidence logged from previous code run).
message("Background pool (GTEx-present genes) by tissue and biotype class:")
print(pool_by_tissue[, .N, by = .(tissue, biotype_class)][order(tissue, -N)])


# Tier 1 targets: one row per gene x tissue

tier1_targets <- unique(target_loci[, .(
    tier1_gene_id_base = gene_id_base,
    tier1_gene_name = gene_name,
    tier1_gene_biotype = gene_biotype,
    tissue,
    gtex_tissue,
    tier1_chrom = as.character(chrom),
    tier1_length = as.integer(length)
)])

if (anyDuplicated(tier1_targets, by = c("tier1_gene_id_base", "tissue")) > 0L) {
    stop("coloc_target_loci has more than one row per gene x tissue.")
}

tier1_targets[
    , `:=`(
        tier1_biotype_class = classify_biotype(tier1_gene_biotype), 
        tier1_ref_bias_flagged = tier1_gene_id_base %chin% reference_bias_genes
    )
]

tier1_targets[
    gtex_genes, 
    on = .(gtex_tissue, tier1_gene_id_base = gene_id_base),
    `:=`(gtex_tested = TRUE, tier1_gtex_egene = i.gtex_egene)
]
## Note to self: 
## Function above (using on = .(...)) checks for rows gtex_tissue and matches it to gene_id_base when gene_id_base = tier1_gene_id_base between the tables gtex_genes and tier1_targets. 
## Only table tier1_targets is updated.

tier1_targets[is.na(gtex_tested), gtex_tested := FALSE]

message("Tier 1 gene-tissue targets: ", nrow(tier1_targets))
message("Tier 1 targets present in GTEx, by tissue:")
print(tier1_targets[
    , .(n_targets = .N, n_gtex_tested = sum(gtex_tested), frac_gtex_tested = round(mean(gtex_tested), 3)), by = tissue
][ order(tissue)])


set.seed(random_seed)

match_status_list <- vector("list", nrow(tier1_targets))
match_list <- vector("list", nrow(tier1_targets))

for (i in seq_len(nrow(tier1_targets))) {
    t_id <- tier1_targets$tier1_gene_id_base[[i]]
    t_name <- tier1_targets$tier1_gene_name[[i]]
    t_tissue <- tier1_targets$tissue[[i]]
    t_gtex <- tier1_targets$gtex_tissue[[i]]
    t_chrom <- tier1_targets$tier1_chrom[[i]]
    t_class <- tier1_targets$tier1_biotype_class[[i]]
    t_length <- tier1_targets$tier1_length[[i]]
    t_egene <- tier1_targets$tier1_gtex_egene[[i]]

    status <- data.table(
        n_candidates_primary = NA_integer_,
        length_window = NA_real_,
        n_candidates = NA_integer_,
        n_selected = 0L,
        match_status = NA_character_
    )

    if (!tier1_targets$gtex_tested[[i]]) {
        status[, match_status := "not_in_gtex_tissue"]
        match_status_list[[i]] <- status
        next
    }

    candidates_all <- pool_by_tissue[.(t_tissue, t_chrom, t_class), nomatch = 0L]

    if (background_gtex_match == "egene_status") {
        candidates_all <- candidates_all[gtex_egene %in% t_egene]
    }

    for (w in length_windows) {
        candidates <- candidates_all[
            length >= t_length * (1-w) &
            length <= t_length * (1+w)
        ]

        if (w == length_windows[[1]]) {
            status[, n_candidates_primary := nrow(candidates)]
        }

        if (nrow(candidates) >= background_k) {
            break
        }
    }

    status[, `:=`(length_window = w, n_candidates = nrow(candidates))]

    if (nrow(candidates) < background_k) {
        status[, match_status := "insufficient_candidates"]
        match_status_list[[i]] <- status
        next
    }

    selected <- copy(candidates[sample.int(nrow(candidates), background_k)])

    selected[
        , `:=`(
            tier1_gene_id_base = t_id,
            tier1_gene_name = t_name,
            tier1_length = t_length,
            length_ratio = length / t_length,
            length_window = w,
            match_number = seq_len(.N)
        )
    ]

    selected[, match_id := paste0(t_id, "_", t_tissue, "_match_", sprintf("%02d", match_number))]

    status[
        , `:=`(
            n_selected = background_k,
            match_status = if (w == length_windows[[1]]) "matched" else "matched_relaxed_window"
        )
    ]

    match_status_list[[i]] <- status
    match_list[[i]] <- selected
}

tier1_match_status <- cbind(tier1_targets, rbindlist(match_status_list))
background_genes <- rbindlist(match_list, use.names = TRUE)

message("Tier 1 match outcome by tissue:")
print(tier1_match_status[, .N, by = .(tissue, match_status)][order(tissue, match_status)])

unmatched <- tier1_match_status[match_status %chin% c("not_in_gtex_tissue", "insufficient_candidates")]

if (nrow(unmatched) > 0L) {
    message(nrow(unmatched), " Tier 1 targets have no background. Exclude these from the Tier 1 side of enrichment comparisons (use tier1_match_status.tsv.gz):"
    )
    print(unmatched[, .(tier1_gene_id_base, tier1_gene_name, tissue, tier1_biotype_class, gtex_tested, n_candidates, match_status)])
}

# CHECKPOINTS
stopifnot(tier1_match_status[match_status %like% "^matched", all(n_selected == background_k)]) 
stopifnot(!any(background_genes$gene_id_base %chin% excluded_tiered_genes))
stopifnot(!anyDuplicated(background_genes$match_id))
stopifnot(nrow(background_genes) >= uniqueN(tier1_targets$tier1_gene_id_base))


# Balance diagnostics:
# Background summaries are a match record, with Tier 1 target contributing k rows. 

tier1_matched <- tier1_match_status[match_status %like% "^matched"]
balance <- rbindlist(
    list(tier1=tier1_matched[
        , .(
            n_rows = .N,
            frac_protein_coding = mean(tier1_biotype_class == "protein_coding"),
            frac_gtex_egene = mean(tier1_gtex_egene, na.rm = TRUE), 
            median_length = as.numeric(median(tier1_length)),
            frac_ref_bias_flagged = mean(tier1_ref_bias_flagged)
        ),
        by = tissue
    ], 
    background = background_genes[
        , .(
            n_rows = .N,
            frac_protein_coding = mean(biotype_class == "protein_coding"),
            frac_gtex_egene = mean(gtex_egene, na.rm = TRUE),
            median_length = as.numeric(median(length)),
            frac_ref_bias_flagged = mean(ref_bias_flagged)
        ),
        by = tissue
    ]),
    idcol = "set"
)
### NOTE TO SELF:
### %like% looks up word "matched" for logical tracking (T/F).
### idcol = "set" codes the first column to contain the source "tier1" vs "background" for stacked data in the same merged table.

message("Balance check, matched Tier 1 vs background (frac_gtex_egene is NaN if GTEx table has no qval column.)")
print(balance[order(tissue, set)])

message("Length ratio (background / Tier 1) summary:")
print(summary(background_genes$length_ratio))

# Outputs

background_genes_output <- background_genes[
    , .(
        match_id, 
        tier1_gene_id_base,
        tier1_gene_name,
        tissue,
        gtex_tissue,
        background_gene_id_base = gene_id_base,
        background_gene_name = gene_name,
        gene_biotype,
        biotype_class,
        chrom,
        start,
        end,
        length,
        tier1_length,
        length_ratio,
        length_window,
        gtex_egene,
        ref_bias_flagged)
]

# Coloc run table: one row per unique background gene x tissue

n_dup_loci <- background_genes[, .N, by = .(gene_id_base, tissue)][N > 1L, .N]

message("Background gene-tissue loci matched to more than one Tier 1 target: ", n_dup_loci, " (run once; mapping kept in background_genes.tsv.gz).")

background_target_loci <- background_genes[
    , .(
        tier1_gene_id_base = paste(sort(unique(tier1_gene_id_base)), collapse = "|"),
        match_id = paste(sort(match_id), collapse = "|"),
        n_matches = .N
    ), by = .(gene_id_base, tissue, gtex_tissue)
]

background_target_loci <- gene_annotation[background_target_loci, on = "gene_id_base", nomatch = 0L]
background_target_loci <- universe[background_target_loci, on = "gene_id_base"]

# Classify Tier / Tier sources: background genes' own tier in tissue (NA if untiered). Non-NA values occur in background_exclude_tiers = "tier1_only".
background_target_loci[, `:=`(tier = NA_integer_, tier_sources = NA_character_)]

background_target_loci[
    gene_tiers, 
    on = .(gene_id_base, tissue), `:=`(tier = i.tier, tier_sources = i.tier_sources)
]

background_target_loci[
    , `:=`(
        target_class = "background",
        assigned_tier_sources = NA_character_,
        assigned_tier_scope = NA_character_,
        evidence_scope = NA_character_,
        tier_evidence = NA_character_,
        cis_start = pmax(1L, start - cis_window_bp),
        cis_end = end + cis_window_bp
    )
]

message("Background loci by their own tier (NA = untiered):")
print(background_target_loci[, .N, by = .(tissue, tier)][order(tissue, tier)])

missing_locus_columns <- setdiff(names(target_loci), names(background_target_loci))

if (length(missing_locus_columns) > 0L) {
    stop(
        "background target_loci is missing coloc_target_loci columns: ", paste(missing_locus_columns, collapse = ", ")
    )
}

background_extra_cols <- c("universe_source", "tier1_gene_id_base", "match_id", "n_matches")

background_target_loci <- background_target_loci[
    , c(names(target_loci), background_extra_cols), with = FALSE
]

setorder(background_target_loci, tissue, chrom, start)

stopifnot(!anyDuplicated(background_target_loci, by = c("gene_id_base", "tissue")))
stopifnot(!anyNA(background_target_loci[, .(chrom, start, end, cis_start, cis_end, gtex_tissue)]))

message("Summary:")
message(" Tier 1 gene-tissue targets: ", nrow(tier1_match_status))
message(" Tier 1 targets matched: ", nrow(tier1_matched),
" (", tier1_matched[match_status == "matched_relaxed_window", .N], " with a relaxed length window)")
message(" Background match records: ", nrow(background_genes_output))
message(" Unique background genes: ", uniqueN(background_genes_output$background_gene_id_base))
message(" Unique background gene-tissue loci (coloc runs): ", nrow(background_target_loci))

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

background_genes_file <- file.path(outdir, "background_genes.tsv.gz")
background_target_file <- file.path(outdir, "background_target_loci.tsv.gz")
match_status_file <- file.path(outdir, "tier1_match_status.tsv.gz")

fwrite(background_genes_output, background_genes_file, sep = "\t", na = "NA")
fwrite(background_target_loci, background_target_file, sep = "\t", na = "NA")
fwrite(tier1_match_status, match_status_file, sep = "\t", na = "NA")

message("Wrote: ", background_genes_file)
message("Wrote: ", background_target_file)
message("Wrote: ", match_status_file)

message("Background set ready for module 05 enrichment.")

sessionInfo()