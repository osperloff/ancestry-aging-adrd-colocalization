# 00_inputs: GTEx and GWAS Input Preparation

**Status:** Student workbook — implement scripts in `_h/` before downstream modules.

## Biological Question

Are GTEx v11 brain QTL assets and external GWAS summary statistics **ready and
harmonized** for credible-set overlap/fine-mapping support and optional full
colocalization in matched BrainSeq tissues?

## Learning objectives

1. Inventory and validate GTEx symlinks under `inputs/gtex/`.
2. Build sQTL phenotype → host gene mapping for matched tissues.
3. Harmonize GWAS sumstats to GTEx `variant_id` format (GRCh38), including effect
   allele, beta/log(OR), SE, EAF/MAF, sample size, and case-control metadata.

## Prerequisites

- Read [`../STUDENT_GUIDE.md`](../STUDENT_GUIDE.md) Phase 1
- Config: [`../common/coloc_config.yaml`](../common/coloc_config.yaml)
- GWAS catalog: [`../common/gwas_traits.tsv`](../common/gwas_traits.tsv)

## Methods (`_h/`)

| Script | Your task |
|---|---|
| `01.gtex_manifest_qc.R` | Scan `inputs/gtex/`; verify 78 brain files; record paths and optional sample N from upstream covariates |
| `02.extract_sqtl_groups.R` | Link or extract `*.sQTL_phenotype_groups.txt.gz` for 3 matched tissues → `sqtl_gene_map.tsv.gz` |
| `03.prep_gwas_loci.R` | Harmonize primary trait **AD** (+ optional secondary traits) to coloc-ready format |

## Step-by-step instructions

### Step 1 — GTEx manifest QC

1. Open [`01.gtex_manifest_qc.R`](_h/01.gtex_manifest_qc.R).
2. Complete each `# TODO` block.
3. For each of 13 brain tissues, confirm 6 file types exist (eGenes, eQTL SuSiE, eQTL signif, sGenes, sQTL SuSiE, sQTL signif).
4. Optionally read sample N from:
   `/projects/b1213/resources/public_data/gtex_v11/GTEx_Analysis_v11_eQTL_covariates/`

**Checkpoint:** `gtex_manifest.tsv` has 78 rows with `exists == TRUE`.

### Step 2 — sQTL gene map

1. sQTL groups files live upstream, not in `inputs/gtex/`:
   ```
   /projects/b1213/resources/public_data/gtex_v11/GTEx_Analysis_v11_sQTL_phenotype_matrices/
   ```
2. For each matched tissue, parse phenotype_groups → gene_id mapping.
3. Add `gene_id_base` via `strip_ver()`.

**Checkpoint:** DLPFC map has >0 rows; spot-check one known splicing gene.

### Step 3 — GWAS harmonization

1. Start from `gwas_traits.tsv` — **AD primary** (`bellenguez2022`, hg38).
2. Standardize columns → schema in [`../templates/output_schemas.md`](../templates/output_schemas.md).
3. Build `variant_id` as `{chr}_{pos}_{ref}_{alt}_b38` to match GTEx.
4. For hg19 traits (MDD, ASD): liftOver or use harmonized hg38 versions if available.
5. Remove or flag palindromic ambiguous SNPs when allele frequency cannot resolve
   orientation; record allele flip and removal rates.

**Checkpoint:** AD file has >1M variants; beta/se/pval/effect_allele non-missing;
document N, case fraction, EAF/MAF source, and allele-harmonization status.

## Expected outputs

| File | Description |
|---|---|
| `_m/gtex_manifest.tsv` | GTEx file inventory |
| `_m/sqtl_gene_map.tsv.gz` | sQTL phenotype → gene |
| `_m/gwas_coloc/ad.tsv.gz` | Primary AD harmonized sumstats |
| `_m/gwas_coloc/{trait}.tsv.gz` | Secondary traits (optional) |
| `_m/logs/` | SLURM logs |

## Run

```bash
cd colocalization/00_inputs/_m
sbatch ../_h/step_1.sh   # 01.gtex_manifest_qc.R
sbatch ../_h/step_2.sh   # 02.extract_sqtl_groups.R
sbatch ../_h/step_3.sh   # 03.prep_gwas_loci.R
```

## Troubleshooting

| Issue | Suggestion |
|---|---|
| Broken symlink in inputs/gtex | Re-link from `/projects/b1213/resources/public_data/gtex_v11/` |
| sQTL groups missing | Extract from `archives/GTEx_Analysis_v11_sQTL_groups.tar` |
| Allele mismatch with GTEx | Flip beta/sign; document flip rate in README |
| hg19 GWAS | Lift to hg38 before coloc |

## Results
NA

## Analysis Summary
NA

### Biological Question
This module provides quality control and normalization of GWAS data to establish viable input data, checked for consistencies, errors, alignment harmonization with GTEx data, statistical data, and other necessary information for downstream biological and colocalization analysis. 

### Summary Answer
The data in this module supports that the harmonized GWAS data uses a consistent references and effect allele structure, with corresponding beta, effect allele frequency and consistent ENSEMBL ID (variant_id) formatting; over 99% of GWAS data is aligned for colocalization and GTEx eQTL/sQTL overlap analysis.

### Inputs
- gtex_dir <- here("inputs/gtex")
- cov_dir <- "/projects/b1213/resources/public_data/gtex_v11 / GTEx_Analysis_v11_eQTL_covariates"
- tissue_map <- read_yaml(here("colocalization/common/region_tissue_map.yaml"))
- traits_file <- here("colocalization/common/gwas_traits.tsv")
- outdir      <- here("colocalization/00_inputs/_m/gwas_coloc")

Note sample sizes / row counts
- Tissues from YAML: 13 | file types from YAML: 6
- Brain_.* files in gtex_dir: 78 | in manifest: 78
- Manifest rows: 78 | expected from YAML: 78 | reference: 78 (13 tissues x 6 file types)
- N range: 42140-487511; median case fraction: 0.176

### Sample Inclusion and Exclusion
-     EAF source: GWAS Catalog hm_effect_allele_frequency
-     MAF source: min(EAF, 1- EAF)

Exclusion counts (missing coords, insufficient variant overlap, etc.)
Inclusion: 
-    Number of rows after QC: 20848384
-    Number of retained flipped variants (re-oriented to GTEx ALT): 128
Exclusion: 
-    Missing beta/SE/effect-allele rate before filtering: 0.131%
QC-removed rows written to: /gpfs/projects/p32505/users/sula/ancestry-aging-adrd-risk/colocalization/00_inputs/_m/gwas_coloc/ad.qc_removed_variants.tsv.gz
-    Conflicting duplicate GWAS variant IDs: 3750
Conflicting duplicate audit file: /gpfs/projects/p32505/users/sula/ancestry-aging-adrd-risk/colocalization/00_inputs/_m/gwas_coloc/ad.conflicting_duplicate_variants.tsv.gz
-     Rows removed during QC (including unparseable IDs): 252638
-     QC removal percentage: 1.2%


### Preprocessing
- [ ] Harmonization steps (build, allele coding, variant ID format)
- Harmonization QC summary:
   harmonization_status        N      percent
1:              aligned 20855756 9.933213e+01
2:  palindromic_removed   112662 5.365884e-01
3:   missing_statistics    27435 1.306679e-01
4:              flipped      128 6.096405e-04
- other_allele: ref
- effect_allele: alt
- Build GRCh38
- variant_ID: chr_pos_ref_alt_b38

### Statistical Model
NA

### Covariates
GWAS metadata documented (effect allele, beta/log(OR), SE, EAF/MAF, N, case fraction)

### Multiple Testing
NA

### Primary Results
- [ ] Table links under `_m/`
- ad.conflicting_duplicate_variants.tsv.gz
- ad.qc_removed_variants.tsv.gz
- ad.tsv.gz
- ad.nparseable_variant_ids.tsv.gz

### Sensitivity Analyses
- [ ] Which sensitivities were run (if any)
- Trait ID: AD
- Conflicting duplicate variants (recorded)
- Unparseable variants (recorded)
- Quality control: ambiguous or missing allele, palindromic (palindrome_freq_cutoff = 0.42), unmatched variants, beta (based on effect orientation), missing statistics, MAF: pmin(eaf, 1 - eaf), GTEx match (chr, pos, ref, alt, bld)

### Replication or Validation
NA

### Figures and Tables
NA

### Interpretation
NA

### Limitations
- GTEx EUR, AD GWAS EUR

### Reproducibility
Environment: conda activate /projects/p32505/opt/envs/rnaseq
SLURM Job IDs: 
colocalization/00_inputs/_m/logs/step_1.9326151.log
colocalization/00_inputs/_m/logs/step_2.9327604.log
colocalization/00_inputs/_m/logs/step_3.9327809.log

Script names with Git HASH: 
colocalization/00_inputs/_h/01.gtex_manifest_qc.R: e8a9b437 2026-10-08 15:15 Add completed script from colocalization-saved branch.
colocalization/00_inputs/_h/02.extract_sqtl_groups.R: 290739f4 2026-10-09 13:59 Fix & to $ for configuration call.
colocalization/00_inputs/_h/03.prep_gwas_loci.R: 483ea47b 2026-10-08 15:46 Fix stray errors.
step_1.9326151.log: c8e8bb50 2026-10-09 13:30 Adjust header.
step_2.9327604.log: 1d3df648 2026-10-08 20:05 Final commit for .R script pipeline.
step_3.9327809.log: e3cb3a3f 2026-07-09 17:21 Adding student guided work for colocalization

sessionInfo: 
R version 4.4.3 (2025-02-28)
Platform: x86_64-conda-linux-gnu
Running under: Red Hat Enterprise Linux 8.10 (Ootpa)

Matrix products: default
BLAS/LAPACK: /gpfs/projects/p32505/opt/envs/rnaseq/lib/libopenblasp-r0.3.30.so;  LAPACK version 3.12.0

locale:
 [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
 [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
 [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
[10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   

time zone: America/Chicago
tzcode source: system (glibc)
-----
colocalization/00_inputs/_h/01.gtex_manifest_qc.R:
attached base packages:
[1] stats     graphics  grDevices utils     datasets  methods   base     

other attached packages:
[1] yaml_2.3.10       data.table_1.17.8 here_1.0.2       

loaded via a namespace (and not attached):
[1] compiler_4.4.3  rprojroot_2.1.1
-----
colocalization/00_inputs/_h/02.extract_sqtl_groups.R:
attached base packages:
[1] stats     graphics  grDevices utils     datasets  methods   base     

other attached packages:
[1] data.table_1.17.8 yaml_2.3.10       here_1.0.2       

loaded via a namespace (and not attached):
[1] compiler_4.4.3    rprojroot_2.1.1   tools_4.4.3       R.methodsS3_1.8.2
[5] R.utils_2.13.0    R.oo_1.27.1     
-----
colocalization/00_inputs/_h/03.prep_gwas_loci.R:
attached base packages:
[1] stats     graphics  grDevices utils     datasets  methods   base     

other attached packages:
[1] data.table_1.17.8 dplyr_1.1.4       arrow_21.0.0      yaml_2.3.10      
[5] here_1.0.2       

loaded via a namespace (and not attached):
 [1] assertthat_0.2.1 R6_2.6.1         bit_4.6.0        tidyselect_1.2.1
 [5] magrittr_2.0.4   glue_1.8.0       tibble_3.3.0     pkgconfig_2.0.3 
 [9] generics_0.1.4   bit64_4.6.0-1    lifecycle_1.0.4  cli_3.6.5       
[13] vctrs_0.6.5      withr_3.0.2      compiler_4.4.3   rprojroot_2.1.1 
[17] tools_4.4.3      purrr_1.1.0      pillar_1.11.1    rlang_1.1.6     
### Recommended Manuscript Placement
Methods: GTEx v11 asset description and GWAS harmonization (supplement).

## Recommended manuscript placement

Methods: GTEx v11 asset description and GWAS harmonization (supplement).
