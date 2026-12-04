# Expected column schemas for colocalization outputs
# Validate your `_m/` files against these before proceeding to the next module.

## gtex_manifest.tsv (00_inputs)

| Column | Type | Description |
|---|---|---|
| gtex_tissue | character | GTEx tissue name |
| file_type | character | eGenes, eQTL_SuSiE, sGenes, sQTL_SuSiE, etc. |
| path | character | Resolved path |
| exists | logical | Symlink/file valid |
| n_samples | integer | From covariates file (optional) |

## sqtl_gene_map.tsv.gz (00_inputs)

| Column | Type | Description |
|---|---|---|
| gtex_tissue | character | GTEx tissue |
| phenotype_id | character | sQTL cluster ID |
| gene_id | character | Ensembl ID (versioned OK) |
| gene_id_base | character | Unversioned ENSG |

## gwas_coloc/{trait}.tsv.gz (00_inputs)

Harmonized genome-wide or locus-extracted GWAS for locus overlap or optional coloc:

| Column | Type | Description |
|---|---|---|
| variant_id | character | GTEx-compatible chr_pos_ref_alt_b38 |
| chr | character | chr1, chr2, ... |
| pos | integer | GRCh38 position |
| ref | character | Reference allele |
| alt | character | Alternate allele |
| effect_allele | character | Allele whose beta/log(OR) is reported |
| other_allele | character | Non-effect allele |
| beta | numeric | Effect allele beta |
| se | numeric | Standard error |
| pval | numeric | Two-sided p-value |
| eaf | numeric | Effect allele frequency, if available |
| maf | numeric | Minor allele frequency, derived only after allele checks |
| n | numeric | Total sample size |
| n_cases | numeric | Case count for case-control traits, if available |
| n_controls | numeric | Control count for case-control traits, if available |
| build | character | Genome build after harmonization |
| harmonization_status | character | ok, flipped, palindromic_removed, missing_alleles, etc. |

## gene_tiers.tsv.gz (01_gene_prioritization)

| Column | Type | Description |
|---|---|---|
| gene_id_base | character | Unversioned ENSG |
| gene_name | character | Symbol |
| tier | integer | 1, 2, or 3 |
| tier_sources | character | Pipe-delimited evidence tags |
| tissue | character | BrainSeq region (if tissue-specific) |
| ref_bias_flag | logical | TRUE if ASE reference-bias flagged |

## coloc_target_loci.tsv.gz (01_gene_prioritization)

| Column | Type | Description |
|---|---|---|
| gene_id_base | character | |
| gene_name | character | |
| chrom | character | |
| start | integer | Gene start (1-based) |
| end | integer | Gene end |
| tissue | character | BrainSeq region |
| gtex_tissue | character | Matched GTEx tissue |
| tier | integer | |
| target_class | character | tier1 or background |
| cis_start | integer | start - window |
| cis_end | integer | end + window |
| tier_sources | character | |

## background_target_loci.tsv.gz (01_gene_prioritization)

Same columns as `coloc_target_loci.tsv.gz`, with `target_class = "background"`
and matched `tier1_gene_id_base` / `match_id` columns to preserve the null design.

## coloc_eqtl_gwas_full.tsv.gz (02_eqtl_gwas_coloc)

| Column | Type | Description |
|---|---|---|
| gene_id_base | character | |
| gene_name | character | |
| tissue | character | |
| gtex_tissue | character | |
| trait_id | character | e.g. ad |
| tier | integer | |
| target_class | character | tier1 or background |
| method | character | cs_overlap by default; coloc_susie only when valid inputs exist |
| n_gtex_variants | integer | Variants in SuSiE summary extract |
| n_gwas_variants | integer | Variants in harmonized GWAS window |
| n_shared_variants | integer | Overlap count |
| shared_variant_fraction | numeric | Shared variants / eligible GTEx or GWAS variants, documented |
| cs_id | integer | GTEx credible set ID, if using cs_overlap |
| cs_size | integer | GTEx credible set size |
| cs_shared_variants | integer | Credible-set variants present in GWAS |
| cs_shared_fraction | numeric | `cs_shared_variants / cs_size` |
| max_gtex_pip | numeric | Maximum GTEx PIP among shared variants |
| top_shared_variant | character | Shared variant with highest GTEx PIP or coloc posterior |
| PP.H0 | numeric | Optional full-coloc posterior |
| PP.H1 | numeric | Optional full-coloc posterior |
| PP.H2 | numeric | Optional full-coloc posterior |
| PP.H3 | numeric | Optional full-coloc posterior |
| PP.H4 | numeric | Optional full-coloc posterior; do not fill for cs_overlap-only results |
| candidate_snp | character | Top SNP from coloc or top shared GTEx PIP, as documented |
| support_status | character | ok, insufficient_cs_coverage, insufficient_overlap, allele_mismatch, error |
| coloc_status | character | ok, insufficient_overlap, error |
| tier_sources | character | |

## coloc_sqtl_gwas_full.tsv.gz (03_sqtl_gwas_coloc)

Same as eqtl table plus:

| Column | Type | Description |
|---|---|---|
| phenotype_id | character | sQTL cluster tested |
| splicing_host_gene | character | Host gene from sqtl_gene_map |

## ase_gtex_cs_overlap.tsv.gz (04_ase_gtex_variant_coloc)

| Column | Type | Description |
|---|---|---|
| gene_id_base | character | |
| tissue | character | |
| gtex_tissue | character | |
| ase_lead_variant | character | From variant_dissection |
| gtex_cs_id | integer | SuSiE credible set ID |
| in_credible_set | logical | Lead variant has non-missing CS ID and passes CS/PIP rule |
| pip | numeric | GTEx PIP for the matched variant |
| ase_afr_frac | numeric | |
| ase_effect_allele | character | Allele/orientation used for ASE effect |
| gtex_effect_allele | character | GTEx ALT or documented effect allele |
| gtex_af | numeric | |
| gtex_afc | numeric | GTEx aFC if available |

## integrated_coloc_master.tsv.gz (05_cross_omic_integration)

Merge of coloc results + upstream flags:

| Column | Type | Description |
|---|---|---|
| (all coloc columns) | | |
| ase_sig | logical | |
| de_sig | logical | |
| ase_de_class | character | shared, ASE_only, etc. |
| gtex_egene_overlap | logical | From 07_gtex_overlap |
| wgcna_module | character | If in priority module |
| magma_ad_enriched | logical | Optional |

## coloc_enrichment.tsv (05_cross_omic_integration)

| Column | Type | Description |
|---|---|---|
| comparison | character | e.g. tier1_vs_background |
| qtl_type | character | eqtl or sqtl |
| trait_id | character | |
| n_query | integer | |
| n_background | integer | |
| n_supported_query | integer | CS-supported or PP.H4 >= 0.80, depending on method |
| n_supported_background | integer | |
| rate_query | numeric | |
| rate_background | numeric | |
| fisher_p | numeric | |
| odds_ratio | numeric | |
