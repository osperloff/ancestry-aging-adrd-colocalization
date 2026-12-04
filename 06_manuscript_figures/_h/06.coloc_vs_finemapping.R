#!/usr/bin/env Rscript
## 06_manuscript_figures/06.coloc_vs_finemapping.R
## Agreement between coloc.abf (PP.H4) and GTEx SuSiE fine-mapping / credible-set overlap, Tier 1 vs background loci.
##
##  a   one point per gene x brain-region locus: x = top GTEx SuSiE PIP among variants also in the GWAS,
##      y = coloc.abf PP.H4; dashed lines at pip_support_threshold and pp_h4_strong; Tier 1 and background side by side.
##      Color = agreement category (as in b); filled = coloc.abf top variant is the same as the top shared SuSiE variant.
##  b   fraction of loci in each agreement category, Tier 1 vs background (includes loci without a SuSiE credible set).
##
## Agreement categories (per locus where coloc.abf ran):
##  Both               fine-mapping support AND PP.H4 >= pp_h4_strong
##  coloc only         PP.H4 >= pp_h4_strong without fine-mapping support
##  Fine-mapping only  fine-mapping support with PP.H4 < pp_h4_strong
##  Neither
## Fine-mapping support = support_status "cs_overlap_complete" (and susie_pip_support if require_pip_support).
##
## Usage (rnaseq environment, from colocalization/06_manuscript_figures/_m):
##      Rscript ../_h/06.coloc_vs_finemapping.R
##
## Input:
##      02_eqtl_gwas_coloc/_m/coloc_eqtl_gwas_merged.tsv.gz   (05.summarize_results.R)
##
## Outputs (06_manuscript_figures/_m):
##      figures/coloc_vs_finemapping.{pdf,png}            a + b, full width
##      figures/coloc_vs_finemapping_{scatter,bar}.{pdf,png}  each panel alone
##      figures/coloc_vs_finemapping_caption.txt
##      coloc_vs_finemapping_values.tsv                   every locus used (panel a flag included)
##      coloc_vs_finemapping_summary.tsv                  counts and fractions per set x category, exploratory Fisher P
##      coloc_vs_finemapping_evidence_tier_check.tsv      category vs evidence_tier cross-table

suppressPackageStartupMessages({
    library(here)
    library(data.table)
    library(ggplot2)
    library(yaml)
})

# Settings
require_gwas_support <- TRUE    # keep only loci with >= 1 genome-wide significant GWAS variant in the cis window
require_pip_support <- TRUE     # fine-mapping support also requires >= 1 SuSiE variant at PIP >= pip_support_threshold
label_tier1_pp80 <- TRUE        # gene labels on Tier 1 points with PP.H4 >= pp_h4_strong

# Figure specs
FIG_W_FULL <- 7.09
FIG_W_HALF <- 3.46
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

category_levels <- c("Both", "coloc only", "Fine-mapping only", "Neither")
category_colors <- c("Both" = "#2a78d6", "coloc only" = "#9cc0ea", "Fine-mapping only" = "#8c8b86", "Neither" = "#dcdbd5")

# Paths and configuration
paths <- read_yaml(here("colocalization/common/paths.yaml"))
config <- read_yaml(here("colocalization/common/coloc_config.yaml"))

if (is.null(paths$colocalization$eqtl_gwas_summary)) stop("Missing paths.yaml key under colocalization: eqtl_gwas_summary")
missing_config <- setdiff(c("primary_trait", "pp_h4_strong", "pip_support_threshold", "gwas_pval_threshold"), names(config))
if (length(missing_config) > 0L) stop("Missing coloc_config.yaml keys: ", paste(missing_config, collapse = ", "))

primary_trait_id <- as.character(config$primary_trait)
pp_h4_strong <- as.numeric(config$pp_h4_strong)
pip_support_threshold <- as.numeric(config$pip_support_threshold)
gwas_pval_threshold <- as.numeric(config$gwas_pval_threshold)
if (!all(is.finite(c(pp_h4_strong, pip_support_threshold, gwas_pval_threshold)))) {
    stop("pp_h4_strong, pip_support_threshold and gwas_pval_threshold must be numbers in coloc_config.yaml")
}

merged_file <- file.path(dirname(here(paths$colocalization$eqtl_gwas_summary)), "coloc_eqtl_gwas_merged.tsv.gz")
figdir <- here("colocalization/06_manuscript_figures/_m/figures")
tabdir <- dirname(figdir)
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)
if (!file.exists(merged_file)) stop("Input not found: ", merged_file)

# Read merged table
merged <- fread(merged_file)
required_cols <- c("gene_id_base", "gene_name", "tissue", "trait_id", "target_class", "susie_support", "susie_pip_support",
    "max_shared_gtex_pip", "top_shared_variant", "n_susie_variants", "support_status", "gwas_locus_support", "min_gwas_pval",
    "abf_status", "PP.H3.abf", "PP.H4.abf", "pp80", "abf_top_snp", "abf_top_snp_pp_h4", "evidence_tier")
missing_cols <- setdiff(required_cols, names(merged))
if (length(missing_cols) > 0L) stop("Merged table is missing columns: ", paste(missing_cols, collapse = ", "))

# Loci where coloc.abf ran, Tier 1 and background, primary trait
loci <- merged[trait_id == primary_trait_id & target_class %chin% c("tier1", "background") & abf_status %in% "ok"]
if (require_gwas_support) loci <- loci[gwas_locus_support %in% TRUE]
if (anyDuplicated(loci, by = c("gene_id_base", "tissue", "target_class"))) stop("More than one row for at least one gene x tissue locus.")
if (loci[target_class == "tier1", .N] == 0L) stop("No Tier 1 loci pass the filters.")
if (loci[target_class == "background", .N] == 0L) message("NOTE: no background loci pass the filters; only Tier 1 is shown.")

# Agreement categories
loci[, fm_support := support_status %in% "cs_overlap_complete"]
if (require_pip_support) loci[, fm_support := fm_support & susie_pip_support %in% TRUE]
loci[, coloc_support := pp80 %in% TRUE]
loci[, category := factor(fcase(
    fm_support & coloc_support, "Both",
    coloc_support, "coloc only",
    fm_support, "Fine-mapping only",
    default = "Neither"
), levels = category_levels)]

# Same variant: coloc.abf top variant (highest SNP PP.H4) equals the top shared SuSiE variant
loci[, same_variant := fifelse(!is.na(abf_top_snp) & !is.na(top_shared_variant),
    fifelse(abf_top_snp == top_shared_variant, "Same variant", "Different variant"), "No shared SuSiE variant")]
loci[, same_variant := factor(same_variant, levels = c("Same variant", "Different variant", "No shared SuSiE variant"))]

# Set labels with counts
set_n <- loci[, .(n = .N, n_genes = uniqueN(gene_id_base)), by = target_class]
set_label_of <- function(cls) {
    r <- set_n[target_class == cls]
    paste0(fifelse(cls == "tier1", "Tier 1", "Background"), " (", r$n, " loci, ", r$n_genes, " genes)")
}
set_levels <- vapply(intersect(c("tier1", "background"), set_n$target_class), set_label_of, character(1))
loci[, set_label := factor(set_levels[target_class], levels = set_levels)]
message("Loci where coloc.abf ran: ", paste(set_levels, collapse = " | "))

# Panel a uses loci with a SuSiE credible set and a shared variant (x is defined)
loci[, in_scatter := susie_support %in% TRUE & !is.na(max_shared_gtex_pip)]
sc <- loci[in_scatter == TRUE]
message("Loci in scatter (SuSiE credible set with a shared GWAS variant): ", nrow(sc),
    " | without (panel b only): ", loci[in_scatter == FALSE, .N])
sc[, category_rev := factor(category, levels = rev(category_levels))]
setorder(sc, category_rev)  # draw Neither first, Both last

# Cross-check against evidence_tier from 05.summarize_results.R
tier_check <- dcast(loci[, .N, by = .(category, evidence_tier)], category ~ evidence_tier, value.var = "N", fill = 0L)
message("Agreement category (rows) vs evidence_tier (columns):")
print(tier_check)
fwrite(tier_check, file.path(tabdir, "coloc_vs_finemapping_evidence_tier_check.tsv"), sep = "\t")

# Panel a: scatter
p_scatter <- ggplot(sc, aes(x = max_shared_gtex_pip, y = PP.H4.abf)) +
    geom_vline(xintercept = pip_support_threshold, linetype = "dashed", linewidth = 0.3, color = "grey40") +
    geom_hline(yintercept = pp_h4_strong, linetype = "dashed", linewidth = 0.3, color = "grey40") +
    geom_point(aes(color = category, shape = same_variant), size = 1.4, stroke = 0.6, alpha = 0.85) +
    scale_color_manual(values = category_colors, name = NULL, drop = FALSE) +
    scale_shape_manual(values = c("Same variant" = 16, "Different variant" = 1, "No shared SuSiE variant" = 4),
        name = "Top variant (coloc vs SuSiE)", drop = TRUE) +
    scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), labels = c("0", "0.25", "0.5", "0.75", "1")) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), labels = c("0", "0.25", "0.5", "0.75", "1")) +
    facet_wrap(~ set_label, nrow = 1) +
    coord_cartesian(clip = "off") +
    labs(x = "Top GTEx SuSiE PIP (variants shared with GWAS)", y = "coloc.abf PP.H4") +
    base_theme +
    theme(
        legend.position = "bottom",
        legend.box = "horizontal",
        legend.margin = margin(0, 0, 0, 0),
        strip.text = element_text(face = "bold", size = BASE_SIZE - 1, hjust = 0),
        panel.spacing.x = unit(1, "lines")
    ) +
    guides(
        color = guide_legend(order = 1, nrow = 2, override.aes = list(size = 2, shape = 16)),
        shape = guide_legend(order = 2, nrow = 2, override.aes = list(size = 2))
    )

if (label_tier1_pp80) {
    lab <- sc[target_class == "tier1" & coloc_support == TRUE]
    if (nrow(lab) > 0L) {
        if (requireNamespace("ggrepel", quietly = TRUE)) {
            p_scatter <- p_scatter + ggrepel::geom_text_repel(data = lab, aes(label = gene_name), size = label_size,
                fontface = "italic", color = "grey15", min.segment.length = 0.2, segment.size = 0.2,
                box.padding = 0.3, max.overlaps = Inf, seed = 1)
        } else {
            p_scatter <- p_scatter + geom_text(data = lab, aes(label = gene_name), size = label_size,
                fontface = "italic", color = "grey15", vjust = -1)
        }
    }
}

# Panel b: agreement fractions
bar <- loci[, .N, by = .(set_label, category)]
bar <- merge(CJ(set_label = factor(set_levels, levels = set_levels), category = factor(category_levels, levels = category_levels)),
    bar, by = c("set_label", "category"), all.x = TRUE)
bar[is.na(N), N := 0L]
bar[, fraction := N / sum(N), by = set_label]
bar[, set_label_rev := factor(set_label, levels = rev(set_levels))]
bar[, seg_label := fifelse(fraction >= 0.06, as.character(N), "")]

p_bar <- ggplot(bar, aes(x = fraction, y = set_label_rev, fill = category)) +
    geom_col(width = 0.65, color = "white", linewidth = 0.25, position = position_stack(reverse = TRUE)) +
    geom_text(aes(label = seg_label), position = position_stack(vjust = 0.5, reverse = TRUE),
        size = label_size, color = fifelse(bar$category %in% c("Both", "Fine-mapping only"), "white", "grey15")) +
    scale_fill_manual(values = category_colors, name = NULL, drop = FALSE) +
    scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), labels = c("0", "0.25", "0.5", "0.75", "1"),
        expand = expansion(mult = c(0, 0.01))) +
    labs(x = "Fraction of loci (coloc.abf run)", y = NULL) +
    base_theme +
    theme(
        legend.position = "none",
        panel.grid.major.y = element_blank()
    )

# Save
save_figure <- function(plot, name, width, height) {
    for (ext in c("pdf", "png")) {
        ggsave(file.path(figdir, paste0(name, ".", ext)), plot, width = width, height = height, units = "in", dpi = FIG_DPI)
    }
    message("Saved: ", file.path(figdir, paste0(name, ".{pdf,png}")))
}

save_figure(p_scatter, "coloc_vs_finemapping_scatter", width = FIG_W_FULL, height = 3.4)
save_figure(p_bar + theme(legend.position = "bottom"), "coloc_vs_finemapping_bar", width = FIG_W_FULL, height = 1.5)

if (requireNamespace("patchwork", quietly = TRUE)) {
    combined <- patchwork::wrap_plots(p_scatter, p_bar, ncol = 1, heights = c(3, 0.8)) +
        patchwork::plot_annotation(tag_levels = "a") &
        theme(plot.tag = element_text(face = "bold", size = BASE_SIZE + 2))
    save_figure(combined, "coloc_vs_finemapping", width = FIG_W_FULL, height = 4.6)
} else if (requireNamespace("ggpubr", quietly = TRUE)) {
    combined <- ggpubr::ggarrange(p_scatter, p_bar, ncol = 1, heights = c(3, 0.8), labels = c("a", "b"),
        font.label = list(size = BASE_SIZE + 2, face = "bold"))
    save_figure(combined, "coloc_vs_finemapping", width = FIG_W_FULL, height = 4.6)
} else {
    message("NOTE: neither patchwork nor ggpubr is installed; combined figure skipped (panels saved separately).")
}

# Values table
values <- loci[order(target_class != "tier1", category, -PP.H4.abf), .(
    target_class, gene_name, gene_id_base, tissue, category, fm_support, coloc_support, in_scatter,
    support_status, susie_pip_support, n_susie_variants, max_shared_gtex_pip, top_shared_variant,
    PP.H3.abf, PP.H4.abf, abf_top_snp, abf_top_snp_pp_h4, same_variant, min_gwas_pval, evidence_tier)]
values_file <- file.path(tabdir, "coloc_vs_finemapping_values.tsv")
fwrite(values, values_file, sep = "\t", na = "NA")
message("Values written: ", values_file)

# Summary: counts and fractions; exploratory Fisher exact P (Tier 1 vs background, "Both" vs all other categories).
# Exploratory: loci of one gene in several brain regions are not independent.
summ <- bar[, .(set_label, category, N, fraction)]
fisher_p <- NA_real_
if (length(set_levels) == 2L) {
    t2 <- loci[, .(both = sum(category == "Both"), other = sum(category != "Both")), keyby = .(tier1 = target_class == "tier1")]
    fisher_p <- fisher.test(as.matrix(t2[, .(both, other)]))$p.value
}
summ[, fisher_p_both_tier1_vs_background := fisher_p]
summ_file <- file.path(tabdir, "coloc_vs_finemapping_summary.tsv")
fwrite(summ, summ_file, sep = "\t", na = "NA")
message("Summary written: ", summ_file)
print(summ)

# Caption draft
caption <- paste0(
    "Agreement between colocalization and fine-mapping at Tier 1 and length-matched background loci (gene x brain region; coloc.abf run",
    if (require_gwas_support) paste0("; at least one GWAS variant at P < ", gwas_pval_threshold, " in the cis window") else "",
    "). Fine-mapping support: every GTEx SuSiE credible set for the gene adequately covered by GWAS variants (complete credible-set overlap)",
    if (require_pip_support) paste0(" and at least one SuSiE variant with PIP >= ", pip_support_threshold) else "",
    ". Colocalization support: coloc.abf PP.H4 >= ", pp_h4_strong, ". ",
    "(a) Each point is a locus with a GTEx SuSiE credible set; x, highest SuSiE PIP among variants also present in the GWAS; y, coloc.abf PP.H4. ",
    "Dashed lines, PIP = ", pip_support_threshold, " and PP.H4 = ", pp_h4_strong, ". ",
    "Color, agreement category; filled points, the coloc.abf top variant (highest SNP PP.H4) is the top shared SuSiE variant; open points, a different variant. ",
    "Points above the PIP line colored as coloc only or neither fail the credible-set coverage criterion. ",
    if (label_tier1_pp80) paste0("Tier 1 loci with PP.H4 >= ", pp_h4_strong, " are labelled. ") else "",
    "(b) Fraction of loci in each agreement category, including loci without a SuSiE credible set (numbers, loci per category)."
)
writeLines(caption, file.path(figdir, "coloc_vs_finemapping_caption.txt"))
message("Caption draft written: ", file.path(figdir, "coloc_vs_finemapping_caption.txt"))

sessionInfo()
