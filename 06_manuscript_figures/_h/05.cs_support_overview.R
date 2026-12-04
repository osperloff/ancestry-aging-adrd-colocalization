#!/usr/bin/env Rscript
## 06_manuscript_figures/05.cs_support_overview.R
## Fine-mapping resolution scatter: one point per gene x brain-region locus with complete
## GTEx SuSiE credible-set overlap (01.cs_overlap.R, support_status == "cs_overlap_complete").
##
## x    number of GTEx SuSiE credible-set variants in the cis window (log scale)
## y    top GTEx SuSiE PIP in the cis window
## color    brain region
## size     AD GWAS -log10(min P) in cis window (capped at gwas_cap for display)
## shape    coloc.abf result: filled circle = PP.H4 >=pp_h4_strong, filled triangle = PP.H3 >= pp_h4_strong, 
##          open circle = neither, cross = coloc.abf not run
## label gene name
## 
## Top left (few variants, high PIP): eQTL resolved to one or few candidate variants.
## Bottom right (many variants, low PIP): eQTL signal spread over many variants in LD.
##
## Usage (rnaseq environment, from colocalization/06_manuscript_figures/_m):
##  Rscript ../_h/05.cs_support_overview.R
##
## Inputs: 
##  02_eqtl_gwas_coloc/_m/coloc_eqtl_gwas_full.tsv.gz   (01.cs_overlap.R; paths.yaml eqtl_gwas_full)
##  02_eqtl_gwas_coloc/_m/coloc_eqtl_gwas_merged.tsv.gz (05.summarize_results.R; for PP.H4 shape/PP.H3 shape)
##
##  Outputs (06_manuscript_figures/_m):
##      figures/cs_support_overview.{pdf,png}
##      figures/cs_support_overview_caption.txt
##      cs_support_overview_values.tsv
##      figures/cs_support_tier1_vs_background.{pdf,png}
##      figures/cs_support_tier1_vs_background_caption.txt
##      cs_support_tier1_vs_background_values.tsv
##      cs_support_tier1_vs_background_summary.tsv  n, medians, PP.H4 and PP.H3 fractions, exploratory Wilcoxon P

suppressPackageStartupMessages({
    library(here)
    library(data.table)
    library(ggplot2)
    library(yaml)
})

# Settings
require_gwas_support <- TRUE    # keep only loci with >= 1 genome-wide significant GWAS variant in the cis window
require_pip_support <- TRUE     # keep only loci with >= 1 SuSiE variant at PIP >= pip_support_threshold
mark_pp_h4 <- TRUE              # shape by coloc.abf PP.H4 (use merged data)
gwas_cap <- 50                  # -log10(P) display cap for point size (P = 0 underflow is plotted at the cap)
label_loci <- TRUE              
include_background <- TRUE      # draw parallel Tier 1 vs background figure
label_background <- FALSE       # gene labels on background points unnecessary

# Figure specs
FIG_W_FULL <- 7.09
FIG_W_HALF <- 3.46
FIG_H <- 3.6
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

TISSUE_COLORS <- c(Caudate = "#0173B2", DLPFC = "#029E73", Hippocampus = "#DE8F05")

# Paths and configuration
paths <- read_yaml(here("colocalization/common/paths.yaml"))
config <- read_yaml(here("colocalization/common/coloc_config.yaml"))
tissue_map <- read_yaml(here("colocalization/common/region_tissue_map.yaml"))

if (is.null(paths$colocalization$eqtl_gwas_full)) stop("Missing paths.yaml key under colocalization: eqtl_gwas_full")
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

tissue_order <- names(unlist(tissue_map$primary, use.names = TRUE))
if (length(tissue_order) == 0L) stop("No primary tissues in region_tissue_map.yaml")
missing_tissue_colors <- setdiff(tissue_order, names(TISSUE_COLORS))
if (length(missing_tissue_colors) > 0L) stop("No color in TISSUE_COLORS for: ", paste(missing_tissue_colors, collapse = ", "))

full_file <- here(paths$colocalization$eqtl_gwas_full)
merged_file <- file.path(dirname(here(paths$colocalization$eqtl_gwas_summary)), "coloc_eqtl_gwas_merged.tsv.gz")
figdir <- here("colocalization/06_manuscript_figures/_m/figures")
tabdir <- dirname(figdir)
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)
if (!file.exists(full_file)) stop("Input not found: ", full_file)

# Credible-set overlap results (one row per locus)
cs <- fread(full_file)
required_cs <- c(
    "gene_id_base", "gene_name", "tissue", "target_class", "trait_id", "support_status", "n_susie_variants", "n_credible_sets", "max_gtex_pip", "top_shared_variant", "n_shared_variants", 
    "min_credible_set_coverage", "min_gwas_pval", "n_significant_gwas_variants", "gwas_locus_support", "susie_support", "susie_pip_support")
missing_cs <- setdiff(required_cs, names(cs))
if (length(missing_cs) > 0L) stop("coloc_eqtl_gwas_full.tsv.gz is missing columns: ", paste(missing_cs, collapse = ", "))

# coloc.abf results (for point shape)
abf <- NULL
if (mark_pp_h4) {
    if (!file.exists(merged_file)) {
        message("NOTE: merged table not found; PP.H4 shapes skipped: ", merged_file)
        mark_pp_h4 <- FALSE
    } else {
        merged <- fread(merged_file)
        missing_merged <- setdiff(c("gene_id_base", "tissue", "target_class", "trait_id", "abf_status", "PP.H3.abf", "PP.H4.abf"), names(merged))
        if (length(missing_merged) > 0L) stop("Merged table is missing columns: ", paste(missing_merged, collapse = ", "))
        abf <- merged[trait_id == primary_trait_id, .(
            gene_id_base, tissue, target_class, abf_status, PP.H3.abf, PP.H4.abf
        )]
        if (anyDuplicated(abf, by = c("gene_id_base", "tissue", "target_class"))) stop("Merged table has more than one row for a gene x tissue locus.")
    }
}

shape_labels <- c(
    "PP.H4 high" = paste0("PP.H4 ≥ ", pp_h4_strong),
    "PP.H3 high" = paste0("PP.H3 \u2265 ", pp_h4_strong),
    "Neither" = paste0("PP.H4, PP.H3 < ", pp_h4_strong),
    "coloc.abf not run" = "coloc.abf not run"
)

# Select and prepare loci of one target class with filters: 
# primary trait, SuSiE credible set present, complete credible-set overlap, PIP support, GWAS locus support
prep_loci <- function(class_value) {
    dt <- cs[target_class == class_value & trait_id == primary_trait_id & susie_support %in% TRUE & support_status %in% "cs_overlap_complete"]
    if (require_pip_support) dt <- dt[susie_pip_support %in% TRUE]
    if (require_gwas_support) dt <- dt[gwas_locus_support %in% TRUE]
    message(class_value, " loci plotted: ", nrow(dt), " (", uniqueN(dt$gene_id_base), " genes)")
    if (nrow(dt) == 0L) return (dt)

    dt[, coloc_group := "coloc.abf not run"]
    if (!is.null(abf)) {
        dt <- merge(dt, abf[target_class == class_value, .(gene_id_base, tissue, abf_status, PP.H3.abf, PP.H4.abf)],
        by = c("gene_id_base", "tissue"), all.x = TRUE, sort = FALSE)
        dt[abf_status %in% "ok", coloc_group := fcase(
            PP.H4.abf >= pp_h4_strong, "PP.H4 high",
            PP.H3.abf >= pp_h4_strong, "PP.H3 high",
            default = "Neither"
        )]
    }
    if (!"PP.H4.abf" %in% names(dt)) dt[, PP.H4.abf := NA_real_]
    if (!"PP.H3.abf" %in% names(dt)) dt[, PP.H3.abf := NA_real_]
    dt[, coloc_group := factor(shape_labels[coloc_group], levels = shape_labels)]

    # GWAS strength: -log10(min P); P = 0 (underflow) and values above cap are drawn at cap
    dt[, gwas_neglog10p := -log10(min_gwas_pval)]
    dt[, gwas_capped := !is.na(min_gwas_pval) & (!is.finite(gwas_neglog10p) | gwas_neglog10p > gwas_cap)]
    dt[, gwas_size := pmin(fifelse(is.finite(gwas_neglog10p), gwas_neglog10p, gwas_cap), gwas_cap)]
    dt[is.na(min_gwas_pval), gwas_size := NA_real_]
    if (any(dt$gwas_capped)) {
        message(" GWAS -log10(P) drawn at the cap (", gwas_cap, ") for: ", paste(dt[gwas_capped == TRUE, paste0(gene_name, " (", tissue, ")")], collapse = ", "))
    }
    dt[, tissue := factor(tissue, levels = tissue_order)]
    dt[, label := gene_name]
    dt[]
}

# Shared plot layers; x_max and size limits are passed enabling matched scales for both figures
scatter_layers <- function(x_max, size_min) {
    size_breaks <- c(10, 20, 30, gwas_cap)
    size_breaks <- size_breaks[size_breaks >= floor(size_min) & size_breaks <= gwas_cap]
    list(
        geom_hline(yintercept = pip_support_threshold, linetype = "dashed", linewidth = 0.3, color = "grey40"),
        scale_color_manual(values = TISSUE_COLORS, name = "Brain region", drop = TRUE),
        scale_shape_manual(values = setNames(if (mark_pp_h4) c(16, 17, 1, 4) else c(16, 16, 16, 16), shape_labels), name = "coloc.abf", drop = TRUE),
        scale_size_continuous(range = c(1.5, 5), limits = c(size_min, gwas_cap), breaks = size_breaks, 
            labels = ifelse(size_breaks == gwas_cap, paste0("≥", gwas_cap), size_breaks),
            name = expression(GWAS ~ -log[10](italic(P)))),
        scale_x_log10(limits = c(0.8, x_max), breaks = c(1,2,5,10, 20, 50, 100, 200, 500)),
        scale_y_continuous(limits = c(0, 1.06), breaks = seq(0, 1, 0.25)),
        labs(x = "Variants in GTEx SuSiE credible sets", y = "Top GTEx SuSiE PIP"),
        base_theme, 
        theme(
            legend.position = "bottom", 
            legend.box = "vertical", 
            legend.margin = margin(0, 0, 0, 0),
            legend.spacing.y = unit(0.05, "cm")
        ), 
        guides(
            color = guide_legend(order = 1, override.aes = list(size = 2)),
            shape = if (mark_pp_h4) guide_legend(order = 2, override.aes = list(size = 2)) else "none",
            size = guide_legend(order = 3)
        )
    )
}

label_layer <- function(dt) {
    if (!label_loci || nrow(dt) == 0L) return(NULL)
    if (requireNamespace("ggrepel", quietly = TRUE)) {
        ggrepel::geom_text_repel(data = dt, aes(label = label, color = tissue), size = label_size, fontface = "italic",
        min.segment.length = 0.2, segment.size = 0.2, box.padding = 0.3, max.overlaps = Inf, seed = 1, show.legend = FALSE)
    } else {
        geom_text(data = dt, aes(label = label, color = tissue), size = label_size, fontface = "italic", vjust = -1, show.legend = FALSE)
    }
}

save_figure <- function(plot, name, width, height) {
    for (ext in c("pdf", "png")) {
        dev <- if (ext == "pdf" && capabilities("cairo")) cairo_pdf else NULL
        ggsave(file.path(figdir, paste0(name, ".", ext)), plot, width = width, height = height, units = "in", dpi = FIG_DPI, device = dev)
    }
    message("Saved: ", file.path(figdir, paste0(name, ".{pdf,png}")))
}

value_cols <- c(
    "gene_name", "gene_id_base", "tissue", "n_susie_variants", "n_credible_sets", "max_gtex_pip", "top_shared_variant", 
    "n_shared_variants", "min_credible_set_coverage", "min_gwas_pval", "gwas_neglog10p", "gwas_capped", "n_significant_gwas_variants", "PP.H3.abf", "PP.H4.abf", "coloc_group")

filter_text <- paste0(
    if (require_pip_support) paste0("; each with at least one GTEx SuSiE variant at PIP >= ", pip_support_threshold) else "", 
    if (require_gwas_support) paste0("; each with at least one GWAS variant at P < ", gwas_pval_threshold, " in the cis window") else ""
)

encoding_text <- function(any_capped) paste0(
    "x, number of variants in the GTEx SuSiE credible sets for the gene (log scale); y, highest posterior inclusion probability (PIP) among them. ", 
    "Dashed line, PIP = ", pip_support_threshold, ". Points to the upper left mark eQTLs resolved to one or a few candidate variants; ",
    "points to the lower right mark eQTL signals spread across many variants in linkage disequilibrium. ",
    "Color, brain region; point size, AD GWAS -log10 P of the lead variant in the cis window", 
    if (any_capped) paste0(" (values above ", gwas_cap, ", including P below numerical precision, drawn at ", gwas_cap, ")") else "",
    if (mark_pp_h4) paste0("; filled circles, coloc.abf PP.H4 >= ", pp_h4_strong, " (shared causal variant); filled triangles, PP.H3 >= ", pp_h4_strong, 
        " (distinct GWAS and eQTL causal variants); open circles, neither; crosses, coloc.abf not run") else "", 
        ". Genes tested in more than one brain region appear once per region."
)

###
# Figure 1: Tier 1 only (half width)
###
loci <- prep_loci("tier1")
if (nrow(loci) == 0L) stop("No Tier 1 loci pass the filters.")

x_max_t1 <- max(loci$n_susie_variants, na.rm = TRUE) * 1.4
p <- ggplot(loci, aes(x = n_susie_variants, y = max_gtex_pip)) +
    annotate("text", x = 1, y = 1.04, label = "Resolved", hjust = 0, size = label_size, color = "grey55", fontface = "italic") +
    annotate("text", x = x_max_t1, y = 0.02, label = "Diffuse", hjust = 1, size = label_size, color = "grey55", fontface = "italic") +
    geom_point(aes(color = tissue, size = gwas_size, shape = coloc_group), stroke = 0.7, alpha = 0.9) +
    label_layer(loci) +
    scatter_layers(x_max_t1, min(loci$gwas_size, na.rm = TRUE))
save_figure(p, "cs_support_overview", width = FIG_W_HALF, height = FIG_H)

values_file <- file.path(tabdir, "cs_support_overview_values.tsv")
fwrite(loci[order(tissue, -max_gtex_pip), ..value_cols], values_file, sep = "\t", na = "NA")
message("Plotted values written: ", values_file)

caption <- paste0(
    "Fine-mapping resolution of GTEx brain eQTLs at Tier 1 loci with complete credible-set overlap with the AD GWAS (", 
    nrow(loci), " gene x brain-region loci, ", uniqueN(loci$gene_id_base), " genes", filter_text, "). ", 
    encoding_text(any(loci$gwas_capped))
)

writeLines(caption, file.path(figdir, "cs_support_overview_caption.txt"))
message("Caption draft written: ", file.path(figdir, "cs_support_overview_caption.txt"))

###
# Figure 2: Tier 1 vs background, side by side on same axes (full width)
###
if (include_background) {
    bg <- prep_loci("background")
    if (nrow(bg) == 0L) {
        message("NOTE: no background loci passed the filters; Tier 1 vs background figure skipped.")
    } else {
        set_levels <- c(
            tier1 = paste0("Tier 1 (", nrow(loci), " loci, ", uniqueN(loci$gene_id_base), " genes)"),
            background = paste0("Background (", nrow(bg), " loci, ", uniqueN(bg$gene_id_base), " genes)")
        )
        both <- rbindlist(list(
            copy(loci)[, set := "tier1"],
            copy(bg)[, set := "background"]
        ), use.names = TRUE, fill = TRUE)
        both[, set_label := factor(set_levels[set], levels = set_levels)]

        x_max_both <- max(both$n_susie_variants, na.rm = TRUE) * 1.4
        bg_alpha <- if (nrow(bg) > 200L) 0.45 else 0.75
        both[, point_alpha := fifelse(set == "tier1", 0.9, bg_alpha)]
        resolved_lab <- data.table(set_label = factor(set_levels[["tier1"]], levels = set_levels), x = 1, y = 1.04, label = "Resolved")
        diffuse_lab <- data.table(set_label = factor(set_levels[["tier1"]], levels = set_levels), x = x_max_both, y = 0.02, label = "Diffuse")

        p2 <- ggplot(both, aes(x = n_susie_variants, y = max_gtex_pip)) +
            geom_text(data = resolved_lab, aes(x = x, y = y, label = label), inherit.aes = FALSE,
                hjust = 0, size = label_size, color = "grey55", fontface = "italic") +
            geom_text(data = diffuse_lab, aes(x = x, y = y, label = label), inherit.aes = FALSE,
                hjust = 1, size = label_size, color = "grey55", fontface = "italic") +
            geom_point(aes(color = tissue, size = gwas_size, shape = coloc_group, alpha = point_alpha), stroke = 0.7) +
            scale_alpha_identity() +
            label_layer(if (label_background) both else both[set == "tier1"]) +
            facet_wrap(~ set_label, nrow = 1) +
            scatter_layers(x_max_both, min(both$gwas_size, na.rm = TRUE)) +
            theme(
                strip.text = element_text(face = "bold", size = BASE_SIZE - 1, hjust = 0),
                panel.spacing.x = unit(1, "lines")
            )
        save_figure(p2, "cs_support_tier1_vs_background", width = FIG_W_FULL, height = FIG_H)

        # Values table
        both_file <- file.path(tabdir, "cs_support_tier1_vs_background_values.tsv")
        fwrite(both[order(set_label, tissue, -max_gtex_pip), c("set", value_cols), with = FALSE], both_file, sep = "\t", na = "NA")
        message("Plotted values written: ", both_file)

        # Summary by set (descriptive). Wilcoxon rank-sum P is exploratory: loci of one gene in several regions are not independent.
        summ <- both[, .(
            n_loci = .N,
            n_genes = uniqueN(gene_id_base),
            median_cs_variants = median(as.numeric(n_susie_variants)),
            median_max_pip = median(max_gtex_pip),
            n_coloc_run = sum(coloc_group != shape_labels[["coloc.abf not run"]]),
            n_pp_h4_high = sum(coloc_group == shape_labels[["PP.H4 high"]]),
            n_pp_h3_high = sum(coloc_group == shape_labels[["PP.H3 high"]])
        ), keyby = .(set = factor(set, levels = c("tier1", "background")))]
        summ[, frac_pp_h4_high := fifelse(n_coloc_run > 0L, n_pp_h4_high / n_coloc_run, NA_real_)]
        summ[, frac_pp_h3_high := fifelse(n_coloc_run > 0L, n_pp_h3_high / n_coloc_run, NA_real_)]
        w_cs <- suppressWarnings(wilcox.test(both[set == "tier1", n_susie_variants], both[set == "background", n_susie_variants]))
        w_pip <- suppressWarnings(wilcox.test(both[set == "tier1", max_gtex_pip], both[set == "background", max_gtex_pip]))
        summ[, `:=` (wilcox_p_cs_variants = w_cs$p.value, wilcox_p_max_pip = w_pip$p.value)]
        summ_file <- file.path(tabdir, "cs_support_tier1_vs_background_summary.tsv")
        fwrite(summ, summ_file, sep = "\t", na = "NA")
        message("Summary written: ", summ_file)
        print(summ)

        caption_2 <- paste0(
            "Fine-mapping resolution of GTEx brain eQTLs at Tier 1 loci (left) and length-matched background loci (right), ",
            "each with complete credible-set overlap with the AD GWAS", filter_text, ". Both panels share axes and point scales. ",
            encoding_text(any(both$gwas_capped)),
            if (!label_background) " Background loci are not labelled." else ""
        )
        writeLines(caption_2, file.path(figdir, "cs_support_tier1_vs_background_caption.txt"))
        message("Caption draft written: ", file.path(figdir, "cs_support_tier1_vs_background_caption.txt"))
    }
}

sessionInfo()