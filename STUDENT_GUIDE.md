### Environment 

```bash
source /HEART-GeN_direc/env.sh
conda activate /HEART-GeN_direc/envs/rnaseq_env
# Verify packages (install if missing):
Rscript -e 'stopifnot(requireNamespace("coloc", quietly=TRUE))'
Rscript -e 'stopifnot(requireNamespace("arrow", quietly=TRUE))'
```

### Workflow checklist

Complete modules **in order**. 

### Phase 0 - Setup

- [ ] Read strategy sections in root ['README.md`](README.md)
- [ ] Review [`common/coloc_config.yaml`](common/coloc_config.yaml) and [`common/region_tissue_map.yaml`](common/region_tissue_map.yaml)
- [ ] Skim scaffold scripts in each `_h/` directory (using `# TODO` blocks)

### Phase 1 - Inputs (`00_inputs/`)

- [ ] Run GTEx manifest QC; confirm all 78 brain symlinks resolve
- [ ] Extract or link sQTL phenotype→gene map for matched tissues
- [ ] Harmonize AD GWAS (primary) to GRCh38 `variant_id` format with effect allele, beta/SE, EAF/MAF, and case-control metadata
- [ ] Document sample sizes and build in module README

**Output:** `00_inputs/_m/gtex_manifest.tsv`, `sqtl_gene_map.tsv.gz`, `gwas_coloc/ad.*`

### Phase 2 - Gene lists (`01_gene_prioritization/`)

- [ ] Build priority set from upstream paths (created one set with final results: Tier 1/2/3)
- [ ] Add gene coordinates from `inputs/brainseq/counts/gene-annotation.tsv`) provided in HEART-Gen root directory (not included here)
- [ ] Create length-matched background set for enrichment (Tier 1 vs background)
- [ ] Write both `coloc_target_loci.tsv.gz` and `background_target_loci.tsv.gz`

**Output:** tier tables + target loci with evidence flags

### Phase 3 - Primary eQTL Locus Support (`02_eqtl_gwas_coloc/`)
- [ ] For each Tier-1 and matched background gene x matched tissue: extract SuSiE credible-set variants
- [ ] Harmonize GWAS variants in cis window (±1 Mb primary)
- [ ] Default: quantify credible-set coverages, shared variants, and top shared GTEx PIP
- [ ] Run valid full-coloc `coloc.abf` results for PP.H0-H4 using `allpairs.parquet` GTEx v11 files

**Output:** `coloc_eqtl_gwas_full.tsv.gz`, summary table, exemplar candidates

## Phase 4 - Splicing coloc (`03_sqtl_gwas_coloc/`)
**(work in progress)**

## Phase 5 - ASE variant support (`04_ase_gtex_variant_coloc/`)
**(draft mode)**

### Phase 6 - Integration (`05_cross_omic_integration/`)
**(draft mode)**

## Phase 7 - Figures (`05_manuscript_figures/`)

- [ ] For Tier-1 supported loci: locus panel + enrichment summary
- [ ] Label primary vs exploratory in figure legends
- [ ] Show PP.H0-H4 supported loci and top shared GTEx PIP variants with credible-set coverage and shared variants
- [ ] 
