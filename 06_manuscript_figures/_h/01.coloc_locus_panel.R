#!/usr/bin/env Rscript
## 06_manuscript_figures/01.coloc_locus_panel.R
## Exemplar locus coloc panels for 1-3 Tier 1 exemplar genes (plus any other pp80 gene), in the brain regions where each gene is a Tier 1 locus:
##  a   Tier 1 evidence sources
##  b   GTEx credible-set support metrics (top SuSiE PIP, credible-set coverage by GWAS)
##  c   full coloc.abf posteriors (PP.H0-H4), primary vs exploratory loci marked
##  regional plot (separate figure): GWAS and eQTL association across cis window at each gene's best region
##
## Styling based on nn_manuscript_theme.R: no titles in panels, panel letters as tags, wording of thresholds and definitions in figure caption.
##
## Usage (rnaseq environment, from colocalization/06_manuscript_figures/_m):
##      sbatch ../_h/step_1.sh
##
##  Inputs (02_eqtl_gwas_coloc/_m):
##      exemplar_loci.tsv
##      coloc_eqtl_gwas_merged.tsv.gz
##      abf/tier1/<gene_id_base>__coloc_abf_variant_results.tsv.gz
##
##  Outputs (06_manuscript_figures/_m):
##      figures/coloc_locus_panel.{pdf,png}     a+b+c, full width
##      figures/coloc_locus_panel_{pp,cs,sources}.{pdf,png} each panel alone
##      figures/coloc_locus_regional.{pdf,png}  regional association plot
##      figures/coloc_locus_panel_caption.txt   draft caption with thresholds and definitions
##      coloc_locus_panel_values.tsv            every value plotted
##      coloc_tier1_pp_all_loci.tsv             PP.H0-H4 for every Tier 1 locus (supplementary)

suppressPackageStartupMessages({
    library(here)
    library(ggplot2)
    library(data.table)
    library(yaml)
})

# Settings
n_figure_genes <- 3L
add_other_pp80_genes <- TRUE
make_regional_plot <- TRUE
show_non_tier1_regions <- FALSE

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

TISSUE_COLORS <- c(Caudate = "#0173B2", DLPFC = "#029E73", Hippocampus = "#DE8F05")

base_theme <- nn_theme(base_size = BASE_SIZE)

# Hypothesis colors: H4 and H3 contain result; H0-H2 (no shared signal) are neutral greys.
hyp_labels <- c(
    PP.H4.abf = "H4: shared causal variant",
    PP.H3.abf = "H3: distinct causal variants",
    PP.H2.abf = "H2: eQTL signal only",
    PP.H1.abf = "H1: GWAS signal only",
    PP.H0.abf = "H0: no signal"
)
hyp_colors <- setNames(c("#2a78d6", "#eb6834", "#8c8b86", "#b5b4ae", "#dcdbd5"), hyp_labels)

# Paths and configuration
paths <- read_yaml(here("colocalization/common/paths.yaml"))
config <- read_yaml(here("colocalization/common/coloc_config.yaml"))
tissue_map <- read_yaml(here("colocalization/common/region_tissue_map.yaml"))

if (is.null(paths$colocalization$eqtl_gwas_summary)) {
    stop("Missing paths.yaml key under colocalization: eqtl_gwas_summary")
}

missing_config <- setdiff(c("primary_trait", "pp_h4_strong", "pip_support_threshold", "credible_set_coverage_min"), names(config))
if (length(missing_config) > 0L) {
    stop("Missing coloc_config.yaml keys: ", paste(missing_config, collapse = ", "))
}

primary_trait_id <- as.character(config$primary_trait)
pp_h4_strong <- as.numeric(config$pp_h4_strong)
pip_support_threshold <- as.numeric(config$pip_support_threshold)
credible_set_coverage_min <- as.numeric(config$credible_set_coverage_min)
if (!all(is.finite(c(pp_h4_strong, pip_support_threshold, credible_set_coverage_min)))) {
    stop("pp_h4_strong, pip_support_threshold and credible_set_coverage_min must be numbers in coloc_config.yaml")
}

tissue_order <- names(unlist(tissue_map$primary, use.names = TRUE))
if (length(tissue_order) == 0L) stop("No primary tissues in region_tissue_map.yaml")
missing_tissue_colors <- setdiff(tissue_order, names(TISSUE_COLORS))
if (length(missing_tissue_colors) > 0L) {
    stop("No color in TISSUE_COLORS for: ", paste(missing_tissue_colors, collapse = ", "))
}

coloc_dir <- dirname(here(paths$colocalization$eqtl_gwas_summary))
exemplar_file <- file.path(coloc_dir, "exemplar_loci.tsv")
merged_file <- file.path(coloc_dir, "coloc_eqtl_gwas_merged.tsv.gz")

figdir <- here("colocalization/06_manuscript_figures/_m/figures")
tabdir <- dirname(figdir)
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)

for (f in c(exemplar_file, merged_file)) {
    if (!file.exists(f)) stop("Input not found (check error message, file path and environment): ", f)
}

# Read inputs: 
exemplars <- fread(exemplar_file)
merged <- fread(merged_file)

missing_ex <- setdiff(c("gene_id_base", "review_rank", "figure_candidate"), names(exemplars))
if (length(missing_ex) > 0L) stop("exemplar_loci.tsv is missing columns: ", paste(missing_ex, collapse = ", "))

pp_cols <- names(hyp_labels)
required_merged <- c(
    "gene_id_base", "gene_name", "tissue", "target_class", "trait_id", "abf_status", "nsnps", pp_cols, "pp80", "pp90", "support_status", 
    "max_gtex_pip", "min_credible_set_coverage", "cs_supported", "evidence_tier", "tier_sources", "abf_top_snp", "abf_top_snp_pp_h4"
)
missing_merged <- setdiff(required_merged, names(merged))
if (length(missing_merged) > 0L) stop("Merged table is missing columns: ", paste(missing_merged, collapse = ", "))

tier1 <- merged[target_class == "tier1" & trait_id == primary_trait_id]
if (anyDuplicated(tier1, by = c("gene_id_base", "tissue"))) {
    stop("More than one Tier 1 row for at least one gene x tissue locus.")
}

# Primary family: Tier 1 loci with complete cs overlap.
# Exploratory: coloc.abf ran but cs_overlap incomplete.
tier1[, analysis_set := fcase(
    abf_status %in% "ok" & support_status %in% "cs_overlap_complete", "Primary",
    abf_status %in% "ok", "Exploratory",
    default = NA_character_
)]

# Supplementary table: full PP.H0-H4 for every Tier 1 locus where coloc.abf ran
pp_all <- tier1[abf_status %in% "ok", c("gene_name", "gene_id_base", "tissue", "analysis_set", "nsnps", pp_cols, "pp80", "pp90", "support_status", "evidence_tier"), with = FALSE]
setorder(pp_all, tissue, -PP.H4.abf)
pp_all_file <- file.path(tabdir, "coloc_tier1_pp_all_loci.tsv")
fwrite(pp_all, pp_all_file, sep = "\t", na = "NA")
message("Full PP.H0-H4 table for ", nrow(pp_all), " Tier 1 loci written: ", pp_all_file)

# Choose genes
fig_genes <- head(exemplars[figure_candidate == TRUE][order(review_rank)], n_figure_genes)$gene_id_base
if (length(fig_genes) == 0L) stop("No figure_candidate genes in exemplar_loci.tsv")

extra_genes <- character(0)
if (add_other_pp80_genes) {
    pp80_genes <- tier1[pp80 %in% TRUE, .(max_h4 = max(PP.H4.abf)), by = gene_id_base][order(-max_h4), gene_id_base]
    extra_genes <- setdiff(pp80_genes, fig_genes)
}
gene_order <- c(fig_genes, extra_genes)

# One row per gene x region, including regions where gene is not Tier 1 locus (non-Tier 1 regions are removed below unless show_non_tier1_regions is TRUE)
grid <- CJ(gene_id_base = gene_order, tissue = tissue_order, sorted = FALSE)
loci <- merge(grid, tier1, by = c("gene_id_base", "tissue"), all.x = TRUE, sort = FALSE)

gene_names <- unique(tier1[gene_id_base %in% gene_order, .(gene_id_base, gene_name)], by = "gene_id_base")
loci[gene_names, on = "gene_id_base", gene_name := i.gene_name]
gene_levels <- gene_names[match(gene_order, gene_id_base), gene_name]
message("Genes plotted (in order): ", paste(gene_levels, collapse = ", "))

loci[, is_tier1_locus := !is.na(target_class)]
loci[, gene_f := factor(gene_name, levels = gene_levels)]
loci[, tissue_f := factor(tissue, levels = rev(tissue_order))]
loci[, analysis_set := factor(analysis_set, levels = c("Primary", "Exploratory"))]
loci[, status_label := fcase(
    !is_tier1_locus, "Not a Tier 1 locus",
    abf_status != "ok", paste0("Not tested: ",gsub("_", " ", abf_status)),
    default = NA_character_
)]

# Top variant from coloc.abf (highest SNP PP.H4), shown as chr:position under PP.H4 value
loci[!is.na(abf_top_snp), top_variant_label := sub("^(chr[^_]+)_([0-9]+)_.*$", "\\1:\\2", abf_top_snp)]
loci[abf_status %in% "ok", h4_label := paste0(sprintf("%.2f", PP.H4.abf), "\n", top_variant_label)]

# Keep only regions where gene is a Tier 1 locus
if (!show_non_tier1_regions) {
    loci <- loci[is_tier1_locus == TRUE]
}

panel_height <- min(0.28 * nrow(loci) + 0.15 * length(gene_order) + 1.3, 9.72)

# Panel c: full coloc.abf posteriors
pp_long <- melt(
    loci[abf_status %in% "ok"],
    id.vars = c("gene_f", "tissue_f", "analysis_set"),
    measure.vars = pp_cols,
    variable.name = "hypothesis",
    value.name = "pp"
)
if (nrow(pp_long) == 0L) stop("None of the selected loci has a coloc.abf result.")
pp_long[, hypothesis := factor(hyp_labels[as.character(hypothesis)], levels = hyp_labels)]

pA <- ggplot(pp_long, aes(
    x = pp, y = tissue_f, fill = hypothesis, alpha = analysis_set)) + 
    geom_col(width = 0.7, color = "white", linewidth = 0.25, position = position_stack(reverse=TRUE)) + 
    geom_vline(xintercept = pp_h4_strong, linetype = "dashed", linewidth = 0.3, color = "grey30") +
    geom_text(data = loci[!is.na(h4_label)], aes(x = 1.02, y = tissue_f, label = h4_label), inherit.aes = FALSE, hjust = 0, size = label_size, lineheight = 0.9) +
    geom_text(data = loci[!is.na(status_label)], aes(x = 0, y = tissue_f, label = status_label), inherit.aes = FALSE, hjust = 0, size = label_size, color = "grey40") +
    scale_x_continuous(limits = c(0, 1.5), breaks = seq(0, 1, 0.25), expand = expansion(mult = 0)) +
    scale_y_discrete(drop = !show_non_tier1_regions) +
    scale_fill_manual(values = hyp_colors, name = NULL, drop = FALSE) + 
    scale_alpha_manual(values = c(Primary = 1, Exploratory = 0.45), name = "Analysis", drop = FALSE) + 
    facet_grid(rows = vars(gene_f), switch = "y", scales = "free_y", space = "free_y") +
    labs(x = "Posterior probability (coloc.abf)", y = NULL) + 
    base_theme + 
    theme(
        legend.position = "bottom", 
        legend.box = "vertical", 
        legend.margin = margin(0, 0, 0, 0),
        panel.grid.major.y = element_blank(),
        strip.text.y.left = element_text(angle = 0, face = "bold.italic"),
        panel.spacing.y = unit(0.35, "lines")
    ) +
    guides(
        fill = guide_legend(nrow = 2, byrow = TRUE, order = 1),
        alpha = guide_legend(order = 2, override.aes = list(fill = hyp_colors[[1]]))
    )

# Panel b: GTEx credible-set support metrics
metric_labels <- c(
    max_gtex_pip  = "Top SuSiE\nPIP",
    min_credible_set_coverage = "CS coverage\nby GWAS"
)
cs_long <- melt(
    loci, 
    id.vars = c("gene_f", "tissue", "tissue_f", "is_tier1_locus", "support_status"),
    measure.vars = names(metric_labels),
    variable.name = "metric", 
    value.name = "value"
)
cs_long[, metric := factor(metric_labels[as.character(metric)], levels = metric_labels)]
thresholds <- data.table(
    metric = factor(metric_labels, levels = metric_labels),
    threshold = c(pip_support_threshold, credible_set_coverage_min)
)
cs_long[thresholds, on = "metric", threshold := i.threshold]
cs_long[, meets := factor(fifelse(value >= threshold, "Meets threshold", "Below threshold"),
levels = c("Meets threshold", "Below threshold"))]
cs_long[is.na(value) & metric == metric_labels[[1]], missing_label := fcase(
    !is_tier1_locus, "Not Tier 1",
    support_status %in% "no_susie_credible_set", "No credible set", 
    default = "Not available"
)]

pB <- ggplot(cs_long[!is.na(value)], aes(x = value, y = tissue_f)) +
    geom_vline(data = thresholds, aes(xintercept = threshold), linetype = "dashed", linewidth = 0.3, color = "grey30") +
    geom_label(data = cs_long[!is.na(missing_label)], aes(x=0, y = tissue_f, label = missing_label),
        inherit.aes = FALSE, hjust = 0, size = label_size, color = "grey40",
        fill = "white", label.size = 0, label.padding = unit(0.05, "lines")) +
    geom_point(aes(shape = meets, color = tissue), size = 2, stroke = 0.6) +
    scale_shape_manual(values = c("Meets threshold" = 16, "Below threshold" = 1), name = NULL, drop = FALSE) +
    scale_color_manual(values = TISSUE_COLORS, guide = "none") +
    scale_x_continuous(limits = c(0, 1.05), breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1"),
        expand = expansion(mult = 0)) +
    scale_y_discrete(drop = !show_non_tier1_regions) +
    facet_grid(rows = vars(gene_f), cols = vars(metric), scales = "free_y", space = "free_y") +
    labs(x = NULL, y = NULL) +
    base_theme +
    theme(
        legend.position = "bottom",
        legend.margin = margin(0 ,0, 0, 0),
        panel.grid.major.y = element_blank(),
        panel.spacing.x = unit(1, "lines"),
        panel.spacing.y = unit(0.35, "lines"),
        strip.text.x = element_text(size = BASE_SIZE - 1, face = "bold", lineheight = 0.9),
        strip.text.y = element_text(angle = 0, face = "bold.italic", size = BASE_SIZE - 1)
    )

# Panel a: Tier 1 evidence sources
source_labels <- c(
    ase_dissection = "ASE dissection",
    ase_top100 = "ASE top 100",
    de_shortlist = "DE shortlist",
    ase_de_shared = "ASE/DE shared"
)
has_source <- function(x, source_name) {
    vapply(strsplit(as.character(x), "|", fixed = TRUE), function(s) source_name %in% s, logical(1))
}
for (s in names(source_labels)) {
    loci[, (s) := has_source(tier_sources, s)]
}
src_long <- melt(loci, id.vars = c("gene_f", "tissue_f"), measure.vars = names(source_labels),
    variable.name = "source", value.name = "present")
src_long[, source := factor(source_labels[as.character(source)], levels = source_labels)]
src_long[, present := factor(fifelse(present, "Yes", "No"), levels = c("Yes", "No"))]

pC <- ggplot(src_long, aes(x = source, y = tissue_f, fill = present)) +
    geom_tile(width = 0.9, height = 0.7, color = "white", linewidth = 0.3) +
    scale_fill_manual(values = c(Yes = "#52514e", No = "#ebeae5"), name = "Tier 1 source", drop = FALSE) +
    scale_y_discrete(drop = !show_non_tier1_regions) +
    facet_grid(rows = vars(gene_f), switch = "y", scales = "free_y", space = "free_y") + 
    labs(x = NULL, y = NULL) +
    base_theme +
    theme(
        legend.position = "bottom",
        legend.margin = margin(0, 0, 0, 0),
        panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1),
        strip.text.y.left = element_text(angle = 0, face = "bold.italic", size = BASE_SIZE - 1),
        panel.spacing.y = unit(0.35, "lines")
    )

# Save
save_figure <- function(plot, name, width, height) {
    for (ext in c("pdf", "png")) {
        dev <- if (ext == "pdf" && capabilities("cairo")) cairo_pdf else NULL
        ggsave(file.path(figdir, paste0(name, ".", ext)), plot,
            width = width, height = height, units = "in", dpi = FIG_DPI, device = dev)
    }
    message("Saved: ", file.path(figdir, paste0(name, ".{pdf,png}")))
}

save_figure(pA, "coloc_locus_panel_pp", width = FIG_W_HALF, height = panel_height)
save_figure(pB, "coloc_locus_panel_cs", width = FIG_W_HALF, height = panel_height)
save_figure(pC, "coloc_locus_panel_sources", width = FIG_W_HALF, height = panel_height + 0.3)

# Combined figure: left to right: a = Tier 1 sources, b = credible-set support, c = coloc.abf posteriors 
hide_gene_strip <- theme(strip.text.y = element_blank(), strip.text.y.left = element_blank())
hide_region_axis <- theme(axis.text.y = element_blank())
combined_widths <- c(1.7, 2.4, 2.7)
panel_list <- list(
    pC, 
    pB + hide_gene_strip + hide_region_axis,
    pA + hide_gene_strip + hide_region_axis
)
if (requireNamespace("patchwork", quietly = TRUE)) {
    combined <- patchwork::wrap_plots(panel_list, nrow = 1, widths = combined_widths) +
    patchwork::plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(face = "bold", size = BASE_SIZE + 2))
} else if (requireNamespace("ggpubr", quietly = TRUE)) {
    combined <- ggpubr::ggarrange(plotlist = panel_list, nrow = 1, widths = combined_widths, align = "h",
    labels = c("a", "b", "c"), font.label = list(size = BASE_SIZE + 2, face = "bold"))
} else {
    combined <- NULL
    message("NOTE: neither patchwork nor ggpubr is installed; combined figure skipped (panels saved separately).")
}
if (!is.null(combined)) {
    save_figure(combined, "coloc_locus_panel", width = FIG_W_FULL, height = panel_height + 0.3)
}

# Regional association plot (separate figure)
abf_dir_key <- paths$colocalization$eqtl_gwas_abf_dir
if (make_regional_plot && is.null(abf_dir_key)) {
    message("NOTE: paths.yaml has no eqtl_gwas_abf_dir; regional plot skipped.")
    make_regional_plot <- FALSE
}

if (make_regional_plot) {
    abf_dir <- here(abf_dir_key)
    best <- loci[abf_status %in% "ok", .SD[which.max(PP.H4.abf)], by = gene_id_base]
    variant_cols <- c("tissue", "position", "z.df1", "z.df2", "SNP.PP.H4")
    reg_list <- vector("list", nrow(best))
    
    for (i in seq_len(nrow(best))) {
        current_gene <- best$gene_id_base[[i]]
        current_tissue <- best$tissue[[i]]
        variant_file <- file.path(abf_dir, "tier1", paste0(current_gene, "__coloc_abf_variant_results.tsv.gz"))
        if (!file.exists(variant_file)) {
            message("NOTE: no variant results for ", best$gene_name[[i]], "; skipped in regional plot: ", variant_file)
            next
        }
        variants <- fread(variant_file)
        missing_variant_cols <- setdiff(variant_cols, names(variants))
        if (length(missing_variant_cols) > 0L) {
            message("NOTE: variant results for ", best$gene_name[[i]], " lack ", paste(missing_variant_cols, collapse = ", "), "; skipped.")
            next
        }
        variants <- variants[tissue == current_tissue]
        reg_list[[i]] <- variants[, .(
            gene_name = best$gene_name[[i]], tissue = current_tissue,
            snp, position, z_gwas = z.df1, z_eqtl = z.df2, SNP.PP.H4
        )]
    }

    reg <- rbindlist(reg_list)
    if (nrow(reg) == 0L) {
        message("NOTE: no variant results available; regional plot skipped.")
    } else {
        reg_long <- rbind(
            reg[, .(gene_name, tissue, snp, position, panel = "AD GWAS", z = z_gwas, SNP.PP.H4)],
            reg[, .(gene_name, tissue, snp, position, panel = paste0("GTEx eQTL, ", tissue), z = z_eqtl, SNP.PP.H4)]
        )
        # -log10(two-sided p) from z, computed on log scale (so large z doesn't disappear)
        reg_long[, neglog10p := -(pnorm(-abs(z), log.p = TRUE) + log(2)) / log(10)]
        reg_long[, position_mb := position / 1e6]
        reg_long[, facet_lab := paste0(gene_name, " | ", panel)]
        facet_levels <- unlist(lapply(intersect(gene_levels, reg_long$gene_name), function(g) {
            unique(reg_long[gene_name == g, facet_lab])[order(!grepl("AD GWAS", unique(reg_long[gene_name == g, facet_lab])))]
        }))
        reg_long[, facet_lab := factor(facet_lab, levels = facet_levels)]
        setorder(reg_long, SNP.PP.H4)
        top_snps <- reg_long[, .SD[which.max(SNP.PP.H4)], by = facet_lab]
        top_snps[, top_label := paste0(sub("^(chr[^_]+)_([0-9]+)_.*$", "\\1:\\2", snp), " (", sprintf("%.2f", SNP.PP.H4), ")")]

        pR <- ggplot(reg_long, aes(x = position_mb, y = neglog10p, color = SNP.PP.H4)) +
        geom_point(size = 0.7) +
        geom_point(data = top_snps, size = 2.2, shape = 21, fill = NA, color = "black", stroke = 0.5) +
        geom_text(data = top_snps, aes(label = top_label), color = "black", size = label_size, vjust = -1.2) +
        scale_color_gradient(low = "#c6d7ee", high = "#0b3c7d", limits = c(0, 1), name = "SNP PP.H4") +
        scale_y_continuous(expand = expansion(mult = c(0.02, 0.2))) +
        facet_wrap( ~ facet_lab, ncol = 2, scales = "free") +
        labs(x = "Position (Mb, GRCh38)", y = expression(-log[10](italic(P)))) +
        base_theme +
        theme(
            legend.position = "bottom", 
            strip.text = element_text(face = "bold", size = BASE_SIZE - 1, hjust = 0)
        )
        reg_height <- min(1.5 * length(unique(reg_long$gene_name)) + 0.8, 9.72)
        save_figure(pR, "coloc_locus_regional", width = FIG_W_FULL, height = reg_height)
    }
}

# Caption draft and value tables
caption <- c(
    "Colocalization of AD GWAS and GTEx v11 brain eQTL signals at exemplar Tier 1 loci. Only brain regions in which each gene is a Tier 1 locus are shown. ",
    "(a) BrainSeq evidence sources by which each gene entered Tier 1.", 
    paste0(
        "(b) GTEx SuSiE credible-set support: top posterior inclusion probability (PIP) and the minimum fraction of credible-set variants present in the GWAS. ",
        "Dashed lines: PIP = ", pip_support_threshold, " and coverage = ", credible_set_coverage_min, "; filled points meet the threshold."
    ),
    paste0(
        "(c) coloc.abf posterior probabilities for H0 (no association), H1 (GWAS only), H2 (eQTL only), H3 (both, distinct causal variants) and H4 (both, shared causal variant) in each brain region. ",
        "Dashed line: PP.H4 = ", pp_h4_strong, ". Numbers give PP.H4, and below the variant with the highest posterior of being the shared causal variant (chromosome:GRCh38 position). Primary: Tier 1 loci with complete GTEx credible-set overlap (pre-specified analysis family); exploratory (faded): coloc.abf results at loci with incomplete credible-set overlap."
    ),
    "Regional plot: -log10 P for AD GWAS and GTEx eQTL across the cis window in the region with the highest PP.H4; color shows each variant's posterior probability of being the shared causal variant; labelled by chromosome:position with its posterior in brackets; circled point, top variant."
    )
caption_file <- file.path(figdir, "coloc_locus_panel_caption.txt")
writeLines(caption, caption_file)
message("Caption draft written: ", caption_file)

values_cols <- c(
    "gene_name", "gene_id_base", "tissue", "is_tier1_locus", "analysis_set", "abf_status", "nsnps", pp_cols, "pp80", "pp90", "support_status", "max_gtex_pip", 
    "min_credible_set_coverage", "cs_supported", "evidence_tier", "tier_sources", "abf_top_snp", "abf_top_snp_pp_h4"
)
values <- loci[order(gene_f, match(tissue, tissue_order)), ..values_cols]
values_file <- file.path(tabdir, "coloc_locus_panel_values.tsv")
fwrite(values, values_file, sep = "\t", na = "NA")
message("Plotted values written: ", values_file)

sessionInfo()
message("Locus panel saved to _m/figures/")
