#!/usr/bin/env Rscript
## 02_eqtl_gwas_coloc/06.exemplar_loci.R
## Rank Tier 1 loci for manuscript figures (module 06).
## 
## Usage (rnaseq environment):
##      Rscript 06.exemplar_loci.R
##
## Inputs: 
##      coloc_eqtl_gwas_merged.tsv.gz (from 05.summarize_results.R)
##      01_gene_prioritization/_m/gene_tiers.tsv.gz (if needed)
##
## Outputs:
##      coloc_eqtl_gwas_tier1_ranked.tsv    (Tier 1 locus by rank)
##      exemplar_loci.tsv                  (Top genes for review)
##

suppressPackageStartupMessages({
    library(here)
    library(data.table)
    library(yaml)
})

n_review <- 10L
n_figure <- 3L

# Change ranking order from summary_results based on evidence vs strength.
evidence_order <- c("cs_and_pp80", "pp80_only", "cs_only", "neither")

# Evidence order for Tier 1 sources (counted as multi-source evidence: based on ASE dissection, DE shortlist, ASE/DE shared)
priority_sources <- c("ase_dissection", "de_shortlist", "ase_de_shared")

# Add paths consistent with other module scripts (via .yaml)
paths <- read_yaml(here("colocalization/common/paths.yaml"))
config <- read_yaml(here("colocalization/common/coloc_config.yaml"))

if (is.null(paths$colocalization$eqtl_gwas_summary)) {
    stop("Missing paths.yaml key under colocalization: eqtl_gwas_summary")
}

if (is.null(config$primary_trait)) {
    stop("Missing coloc_config.yaml key: primary_trait")
}

primary_trait_id <- as.character(config$primary_trait)

outdir <- dirname(here(paths$colocalization$eqtl_gwas_summary))
merged_file <- file.path(outdir, "coloc_eqtl_gwas_merged.tsv.gz")
gene_tiers_file <- here("colocalization/01_gene_prioritization/_m/gene_tiers.tsv.gz")
ranked_file <- file.path(outdir, "coloc_eqtl_gwas_tier1_ranked.tsv")
exemplar_file <- file.path(outdir, "exemplar_loci.tsv")

if (!file.exists(merged_file)) {
    stop("Merged results not found (from 05.summarize_results.R output): ", merged_file)
}

merged <- fread(merged_file)
message("Merged results: ", nrow(merged), " rows from ", merged_file)

required_cols <- c(
    "gene_id_base", "gene_name", "tissue", "target_class","trait_id", "support_status", "abf_status", "evidence_tier", "cs_supported", "cs_supported_at_gwas_locus", "pp80", "pp90", "PP.H3.abf", "PP.H4.abf", "max_gtex_pip"
)
missing_cols <- setdiff(required_cols, names(merged))
if (length(missing_cols) > 0L) {
    stop("Merged results are missing columns: ", paste(missing_cols, collapse = ", "))
}

# Check if tiers_sources is absent and add only if required
if (!"tier_sources" %in% names(merged)) {
    if (!file.exists(gene_tiers_file)) {
        stop("tier_sources is not in the merged table and gene_tiers file not found: ", gene_tiers_file)
    }
    gene_tiers <- fread(gene_tiers_file, select = c("gene_id_base", "tissue", "tier_sources"))
    n_before <- nrow(merged)
    merged <- merge(merged, gene_tiers, by = c("gene_id_base", "tissue"), all.x = TRUE, sort = FALSE)
    stopifnot(nrow(merged) == n_before)
    message("tier_sources added from: ", gene_tiers_file)
}

# Isolate Tier 1 loci. Background genes not required at this point.
loci <- merged[target_class == "tier1" & trait_id == primary_trait_id]
if (nrow(loci) == 0L) {
    stop("No Tier 1 rows for trait '", primary_trait_id, "' in the merged table.")
}
if (anyDuplicated(loci, by = c("gene_id_base", "tissue"))) {
    stop("More than one row for at least one Tier 1 gene x tissue locus.")
}
message("Tier 1 ", primary_trait_id, " loci to rank: ", nrow(loci), " (", uniqueN(loci$gene_id_base), " genes)")

# Evidence flags for multiple evidence sources

has_source <- function(x, source_name) {
    vapply(strsplit(as.character(x), "|", fixed = TRUE), function(s) source_name %in% s, logical(1))
}

loci[, `:=`(
    ase_dissection = has_source(tier_sources, "ase_dissection"),
    de_shortlist = has_source(tier_sources, "de_shortlist"),
    ase_de_shared = has_source(tier_sources, "ase_de_shared")
)]
loci[, n_priority_sources := ase_dissection + de_shortlist + ase_de_shared]

message("Tier 1 loci by number of priority sources (", paste(priority_sources, collapse = ", "), "):")
print(loci[, .N, keyby = n_priority_sources])

unknown_tiers <- setdiff(unique(loci$evidence_tier), evidence_order)
if (length(unknown_tiers) > 0L) {
    stop("evidence_tier values not listed in evidence_order: ", paste(unknown_tiers, collapse = ", "))
}
loci[, evidence_rank := match(evidence_tier, evidence_order)]

message("Tier 1 loci by evidence tier:")
print(loci[, .N, keyby = .(evidence_rank, evidence_tier)])

# Rank: 1) evidence tier, 2) cs_ support at genome-wide significant GWAS locus, 3) number of priority sources, 4) PP.H4, 5) top GTEx PIP. 
# Missing values: na.last = TRUE where pp80 and PP.H4 are NA
setorderv(
    loci,
    cols = c("evidence_rank", "cs_supported_at_gwas_locus", "n_priority_sources", "PP.H4.abf", "max_gtex_pip", "gene_name", "tissue"),
    order = c(1L, -1L, -1L, -1L, -1L, 1L, 1L),
    na.last = TRUE
)
loci[, locus_rank := seq_len(.N)]

# Number of tissue with each kind of support:
loci[, `:=`(
    n_tissues_pp80 = sum(pp80 %in% TRUE),
    n_tissues_cs_supported = sum(cs_supported %in% TRUE)
), by = gene_id_base]

# Best ranked tissue for each gene
loci[, best_tissue_for_gene := !duplicated(gene_id_base)]

fwrite(loci, ranked_file, sep = "\t", na = "NA")
message("\nRanked Tier 1 table written: ", ranked_file, " (", nrow(loci), " rows)")

# Select top 10 for review; top 1-3 for figure candidacy
exemplars <- loci[best_tissue_for_gene == TRUE]
exemplars <- exemplars[seq_len(min(nrow(exemplars), n_review))]
exemplars[, review_rank := seq_len(.N)]
exemplars[, figure_candidate := review_rank <= n_figure]

exemplar_cols <- intersect(
    c("review_rank", "figure_candidate", "gene_name", "gene_id_base", "tissue", "gtex_tissue", "evidence_tier", "cs_supported", 
    "cs_supported_at_gwas_locus", "pp80", "pp90", "PP.H4.abf", "PP.H3.abf", "nsnps", "abf_status", "abf_top_snp", "support_status", "max_gtex_pip", 
    "min_credible_set_coverage", "top_shared_variant", "min_gwas_pval", "n_tissues_pp80", "n_tissues_cs_supported", "tier_sources", "ase_dissection", "de_shortlist", 
    "ase_de_shared", "n_priority_sources", "chrom", "cis_start", "cis_end", "locus_rank"), names(exemplars))
exemplars <- exemplars[, ..exemplar_cols]

n_without_evidence <- exemplars[evidence_tier == "neither", .N]
if (n_without_evidence > 0L) {
    message("NOTE: ", n_without_evidence, " of the ", nrow(exemplars), " review genes have evidence_tier = 'neither' (fewer than ", n_review, " genes have CS support or pp80).")
}

fwrite(exemplars, exemplar_file, sep = "\t", na = "NA")
message("Exemplar loci written: ", exemplar_file, " (", nrow(exemplars), " genes; top ", min(n_figure, nrow(exemplars)), " flagged as figure candidates)")

message("\nExemplar loci for review:")
print(exemplars[, .(review_rank, figure_candidate, gene_name, tissue, evidence_tier, PP.H4.abf, max_gtex_pip, n_priority_sources)])

sessionInfo()
message("Review exemplar_loci.tsv with mentor before module 06.")
