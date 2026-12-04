#!/usr/bin/env Rscript
## 06_manuscript_figures/04.gwas_manhattan.R
## Genome-wide Manhattan plot of the harmonized AD GWAS, with the coloc.abf top variant of each
## exemplar locus marked and labelled with its gene.
##
## Each point is one variant: x = chromosome and GRCh38 position, y = -log10(P).
## Labelled diamonds: the variant with the highest SNP PP.H4 at each exemplar locus (from 01.coloc_locus_panel.R).
## Faint orange diamonds: Tier 1 loci where coloc.abf favours H3 (PP.H3 >= threshold: the GWAS and the eQTL both have
## a signal in the cis window, but from distinct causal variants). There is no shared variant to mark for H3, so the
## diamond sits on the AD GWAS lead variant (lowest P) in that gene's cis window. Unlabelled by default.
## A variant's effect direction (beta_alt, the effect of the ALT allele after harmonization) is not drawn,
## since a Manhattan plot shows P only; it is written to the lead-variant table instead.
##
## Usage (rnaseq environment, from colocalization/06_manuscript_figures/_m), after 01.coloc_locus_panel.R:
##      Rscript ../_h/04.gwas_manhattan.R
##
## Inputs:
##      00_inputs/_m/gwas_coloc/<primary_trait>.tsv.gz        (03.prep_gwas_loci.R)
##      06_manuscript_figures/_m/coloc_locus_panel_values.tsv  (01.coloc_locus_panel.R)
##      02_eqtl_gwas_coloc/_m/coloc_eqtl_gwas_merged.tsv.gz    (05.summarize_results.R; PP.H3 loci)
##
## Outputs (06_manuscript_figures/_m):
##      figures/gwas_manhattan.{png,pdf}
##      figures/gwas_manhattan_caption.txt
##      gwas_manhattan_labelled_variants.tsv
##      gwas_manhattan_h3_loci.tsv

suppressPackageStartupMessages({
    library(here)
    library(data.table)
    library(ggplot2)
    library(yaml)
})

# Settings
only_pp80 <- TRUE 
only_pp90 <- FALSE
genome_wide_p <- 5e-8   # genome-wide significance line
suggestive_p <- 1e-5    # suggestive line (set to NA to omit)
thin_above_p <- 0.01    # variants with P above this are thinned (from dense floor of plot)
thin_keep_fraction <- 0.05  # fraction of retained variants
random_seed <- 123L
show_h3 <- TRUE
label_h3 <- FALSE

# Figure specs
FIG_W_FULL <- 7.09
FIG_W_HALF <- 3.46
FIG_H <- 3.0
BASE_SIZE <- 8
FIG_DPI <- 300
label_size <- 7 / .pt


# Manuscript theme
nn_theme <- function(base_size = 9) {
    theme_minimal(base_size = base_size, base_family = "sans") +
    theme(
        plot.title = element_blank(),
        plot.subtitle = element_blank(),
        plot.caption = element_blank(),
        strip.text = element_text(face = "bold", size = base_size),
        strip.placement = "outside",
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(linewidth = 0.2, color = "grey88"),
        axis.title = element_text(size = base_size),
        axis.text = element_text(size = base_size - 1, color = "grey20"),
        legend.title = element_text(size = base_size - 1),
        legend.text = element_text(size = base_size - 2),
        legend.key.size = unit(0.4, "cm")
    )
}
base_theme <- nn_theme(base_size = BASE_SIZE)

chrom_colors <- c(odd = "#3d5a80", even = "#98a6b8") # alternating chromosomes
lead_color <- "#c3262f"
h3_color <- "#f4b183"

# Paths and configuration
paths <- read_yaml(here("colocalization/common/paths.yaml"))
config <- read_yaml(here("colocalization/common/coloc_config.yaml"))
if (is.null(paths$colocalization$gwas_coloc_dir)) stop("Missing paths.yaml key under colocalization: gwas_coloc_dir")
if (is.null(config$primary_trait)) stop("Missing coloc_config.yaml key: primary_trait")
if (is.null(paths$colocalization$eqtl_gwas_summary)) stop("Missing paths.yaml key under colocalization: eqtl_gwas_summary")
pp_strong <- as.numeric(config$pp_h4_strong)
if (!is.finite(pp_strong)) stop("coloc_config.yaml pp_h4_strong must be a number.")

trait_id <- as.character(config$primary_trait)
primary_trait_id <- trait_id
gwas_file <- here(paths$colocalization$gwas_coloc_dir, paste0(trait_id, ".tsv.gz"))
figdir <- here("colocalization/06_manuscript_figures/_m/figures")
tabdir <- dirname(figdir)
values_file <- file.path(tabdir, "coloc_locus_panel_values.tsv")
merged_file <- file.path(dirname(here(paths$colocalization$eqtl_gwas_summary)), "coloc_eqtl_gwas_merged.tsv.gz")
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)

for (f in c(gwas_file, values_file, if (show_h3) merged_file)) {
    if (!file.exists(f)) stop("Input not found: ", f)
}

# GWAS 
gwas <- fread(gwas_file, select = c("variant_id", "chr", "pos", "ref", "alt", "beta_alt", "se", "pval"))
gwas <- gwas[is.finite(pval) & pval > 0 & is.finite(pos)]
message("GWAS variants: ", nrow(gwas))

# -log10 P (pval of 0 underflow is excluded above)
gwas[, neglog10p := -log10(pval)]

# Chromosome order and cumulative genome position
gwas[, chrom_num := suppressWarnings(as.integer(sub("^chr", "", chr)))]
gwas[is.na(chrom_num) & sub("^chr", "", chr) == "X", chrom_num := 23L]
gwas <- gwas[!is.na(chrom_num)]
chrom_len <- gwas[, .(chrom_max = max(pos)), keyby = chrom_num]
chrom_len[, offset := cumsum(as.numeric(c(0, head(chrom_max, -1))))]
chrom_len[, center := offset + chrom_max / 2]
chrom_len[, chrom_label := fifelse(chrom_num == 23L, "X", as.character(chrom_num))]
gwas[chrom_len, on = "chrom_num", genome_pos := pos + i.offset]
gwas[, chrom_group := fifelse(chrom_num %% 2L == 1L, "odd", "even")]

# Variants to label: the coloc.abf top variant of each exemplar locus
values <- fread(values_file)
missing_cols <- setdiff(c("gene_name", "tissue", "abf_status", "pp80", "pp90", "PP.H4.abf", "abf_top_snp", "abf_top_snp_pp_h4"), names(values))
if (length(missing_cols) > 0L) stop("coloc_locus_panel_values.tsv is missing columns: ", paste(missing_cols, collapse = ", "))
leads <- values[abf_status %in% "ok" & !is.na(abf_top_snp)]
if (only_pp80) leads <- leads[pp80 %in% TRUE]
if (only_pp90) leads <- leads[pp90 %in% TRUE]

# One label per variant; a variant that is top variant in several regions lists them all
leads <- leads[, .(
    gene_name = paste(unique(gene_name), collapse = "/"),
    tissues = paste(unique(tissue), collapse = ", "),
    max_PP.H4 = max(PP.H4.abf),
    pp90 = any(pp90 %in% TRUE),
    SNP.PP.H4 = max(abf_top_snp_pp_h4)
), by = .(variant_id = abf_top_snp)]
leads <- merge(leads, gwas[, .(variant_id, chr, pos, ref, alt, beta_alt, se, pval, neglog10p, genome_pos)],
    by = "variant_id", all.x = TRUE)
not_in_gwas <- leads[is.na(pval), variant_id]
if (length(not_in_gwas) > 0L) {
    message("NOTE: top variants not found in the GWAS file (not labelled): ", paste(not_in_gwas, collapse = ", "))
}
leads <- leads[!is.na(pval)]
leads[, effect_direction := fifelse(beta_alt > 0, "ALT increases AD risk", "ALT decreases AD risk")]
leads[, label := gene_name]
leads[, strength := factor(fifelse(pp90, "PP.H4 \u2265 0.90", "PP.H4 0.80\u20130.90"),
    levels = c("PP.H4 \u2265 0.90", "PP.H4 0.80\u20130.90"))]

# H3-favoured Tier 1 loci: AD GWAS lead variant (lowest P) in each gene's cis window
h3 <- data.table()
if (show_h3) {
    merged <- fread(merged_file)
    missing_merged <- setdiff(c("gene_name", "gene_id_base", "tissue", "target_class", "trait_id", "abf_status", "PP.H3.abf", "PP.H4.abf", "chrom", "cis_start", "cis_end"), names(merged))
    if (length(missing_merged) > 0L) stop("Merged table is missing columns: ", paste(missing_merged, collapse = ", "))

    h3_loci <- merged[target_class == "tier1" & trait_id == primary_trait_id & abf_status %in% "ok" & PP.H3.abf >= pp_strong, 
    .(gene_name, gene_id_base, tissue, PP.H3.abf, PP.H4.abf,
    chr = paste0("chr", sub("^chr", "", as.character(chrom))), cis_start, cis_end)]
    message("Tier 1 loci with PP.H3 >= ", pp_strong, ": ", nrow(h3_loci))

    if (nrow(h3_loci) > 0L) {
        setkey(gwas, chr, pos)
        h3_lead <- gwas[h3_loci, on = .(chr, pos >= cis_start, pos <= cis_end), nomatch = 0L,
        .(gene_name = i.gene_name, tissue = i.tissue, PP.H3.abf = i.PP.H3.abf, PP.H4.abf = i.PP.H4.abf, 
        variant_id = x.variant_id, pval = x.pval), by = .EACHI][order(pval)]
        h3_lead <- h3_lead[, .SD[1L], by = .(gene_name, tissue)]
        # one marker per variant; drop PP.H4 exemplar marked variants
        h3 <- h3_lead[!variant_id %chin% leads$variant_id, .(
            gene_name = paste(unique(gene_name), collapse = "/"),
            tissues = paste(unique(tissue), collapse = ", "),
            max_PP.H3 = max(PP.H3.abf),
            max_PP.H4 = max(PP.H4.abf)
        ), by = variant_id]
        h3 <- merge(h3, gwas[, .(variant_id, chr, pos, ref, alt, beta_alt, se, pval, neglog10p, genome_pos)], by = "variant_id")
        message("H3 markers drawn: ", nrow(h3))
    }
}

# Thin dense floor of non-associated variants; keep every variant below thin_above_p and every labelled variant
set.seed(random_seed)
gwas[, keep := pval <= thin_above_p | runif(.N) < thin_keep_fraction | variant_id %chin% c(leads$variant_id, h3$variant_id)]
plot_dt <- gwas[keep == TRUE]
message("Points drawn after thinning: ", nrow(plot_dt), " of ", nrow(gwas))

# PLOT
y_max <- max(plot_dt$neglog10p, na.rm = TRUE) * 1.08
use_repel <- requireNamespace("ggrepel", quietly = TRUE)
label_layer <- if (use_repel) {
    ggrepel::geom_label_repel(data = leads, aes(x = genome_pos, y = neglog10p, label = label),
    inherit.aes = FALSE, size = label_size, fontface = "italic", color = lead_color,
    fill = "white", label.size = 0, min.segment.length = 0, segment.color = lead_color,
    box.padding = 0.4, nudge_y = 2, seed = 1)
} else {
    geom_text(data = leads, aes(x = genome_pos, y = neglog10p, label = label), 
    inherit.aes = FALSE, size = label_size, fontface = "italic", color = lead_color, vjust = -1)
}

p <- ggplot(plot_dt, aes(x = genome_pos, y = neglog10p, color = chrom_group)) +
    geom_point(size = 0.35, alpha = 0.8) +
    geom_hline(yintercept = -log10(genome_wide_p), linetype = "dashed", linewidth = 0.3, color = "grey20")

if (!is.na(suggestive_p)) {
    p <- p + geom_hline(yintercept = -log10(suggestive_p), linetype = "dotted", linewidth = 0.3, color = "grey40")
}

# H3 markers first, so PP.H4 diamonds are top layer
if (nrow(h3) > 0L) {
    p <- p + geom_point(data = h3, aes(x = genome_pos, y = neglog10p), inherit.aes = FALSE,
    shape = 23, size = 1.6, fill = h3_color, color = "grey55", stroke = 0.2)
    if (label_h3) {
        p <- p+geom_text(data = h3, aes(x = genome_pos, y = neglog10p, label = gene_name), inherit.aes = FALSE, 
        size = label_size * 0.85, fontface = "italic", color = "grey50", vjust = -1)
    }
}

p <- p + 
    geom_point(data = leads, aes(x = genome_pos, y = neglog10p, fill = strength, size = strength), inherit.aes = FALSE,
    shape = 23, color = lead_color, stroke = 0.6) +
    scale_fill_manual(values = c("PP.H4 \u2265 0.90" = lead_color, "PP.H4 0.80\u20130.90" = "white"),
    name = "coloc.abf top variant", drop = TRUE) +
    scale_size_manual(values = c("PP.H4 \u2265 0.90" = 2.6, "PP.H4 0.80\u20130.90" = 2.0),
    name = "coloc.abf top variant", drop = TRUE) +
    label_layer +
scale_color_manual(values = chrom_colors, guide = "none") +
scale_x_continuous(breaks = chrom_len$center, labels = chrom_len$chrom_label, expand = expansion(mult = 0.005)) +
scale_y_continuous(limits = c(0, y_max), expand = expansion(mult = c(0, 0.02))) +
labs(x = "Chromosome", y = expression(-log[10](italic(P)))) +
base_theme +
theme(
    panel.grid.major.x = element_blank(),
    axis.text.x = element_text(size = BASE_SIZE - 2),
    legend.position = "top",
    legend.justification = "right", 
    legend.margin = margin(0, 0, 0, 0)
)
for (ext in c("png", "pdf")) {
    ggsave(file.path(figdir, paste0("gwas_manhattan.", ext)), p,
    width = FIG_W_FULL, height = FIG_H, units = "in", dpi = FIG_DPI)
}

message("Saved: ", file.path(figdir, "gwas_manhattan.{png,pdf}"))

# Labelled-variant table, including effect allele (ALT) and its direction
lead_out <- leads[, .(
    gene_name, tissues, variant_id, chr, pos, ref, effect_allele = alt, beta_alt, se, pval, 
    genome_wide_significant = pval < genome_wide_p, effect_direction, max_PP.H4, pp90, SNP.PP.H4)]
setorder(lead_out, pval)
lead_file <- file.path(tabdir, "gwas_manhattan_labelled_variants.tsv")
fwrite(lead_out, lead_file, sep = "\t", na = "NA")
message("Labelled variants written: ", lead_file)
print(lead_out)

if (nrow(h3) > 0L) {
    h3_out <- h3[, .(gene_name, tissues, gwas_lead_variant = variant_id, chr, pos, ref, effect_allele = alt, beta_alt, se, pval, 
    genome_wide_significant = pval < genome_wide_p, max_PP.H3, max_PP.H4)]
    setorder(h3_out, pval)
    h3_file <- file.path(tabdir, "gwas_manhattan_h3_loci.tsv")
    fwrite(h3_out, h3_file, sep = "\t", na = "NA")
    message("H3 loci written: ", h3_file)
}

caption <- paste0(
    "Manhattan plot of the AD GWAS (", trait_id, "; GRCh38, harmonized to GTEx v11 alleles). Each point is a variant; ",
    "dashed line, P = ", genome_wide_p,
    if (!is.na(suggestive_p)) paste0("; dotted line, P = ", suggestive_p) else "",
    ". Red diamonds mark, for each exemplar locus with PP.H4 >= ", pp_strong, 
    ", the variant with the highest posterior probability of being the causal variant shared with the GTEx brain eQTL, labelled with its gene",
    if (only_pp90) " (loci with PP.H4 >= 0.90 only). " else "; filled diamonds, PP.H4 >= 0.90; open diamonds, 0.80-0.90. ",
    if (nrow(h3) > 0L) paste0("Pale orange diamonds mark Tier 1 loci where coloc.abf favours distinct GWAS and eQTL causal variants (PP.H3 >= ", 
    pp_strong, "); each sits on the AD GWAS lead variant in that gene's cis window. ") else "", 
    "Variants with P > ", thin_above_p, " were randomly thinned to ", 100 * thin_keep_fraction, "% for display."
)
writeLines(caption, file.path(figdir, "gwas_manhattan_caption.txt"))
message("Caption draft written: ", file.path(figdir, "gwas_manhattan_caption.txt"))
sessionInfo()