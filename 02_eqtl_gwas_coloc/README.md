# 02_eqtl_gwas_coloc: GTEx cis-eQTL × GWAS (Analysis A)

**Status:** Student workbook — **primary eQTL locus-support analysis**.

## Biological Question

At Tier-1 priority loci, do GTEx brain cis-eQTL credible sets provide
**fine-mapping support near AD GWAS loci**, and is that support enriched relative
to evaluated matched background genes?

## Learning objectives

1. Extract GTEx v11 SuSiE summary rows for a single gene cis window.
2. Harmonize overlapping GWAS variants in the same window.
3. Quantify credible-set coverage, shared variants, and top shared GTEx PIP.
4. Understand when optional full `coloc.susie` is valid and how to label PP.H4.

## Prerequisites

- `00_inputs/_m/gwas_coloc/ad.tsv.gz`
- `01_gene_prioritization/_m/coloc_target_loci.tsv.gz`
- GTEx eQTL SuSiE: `inputs/gtex/{tissue}.v11.eQTLs.SuSiE_summary.parquet`
- GTEx eQTL allpairs: `inputs/gtex/GTEx_Analysis_v11_eQTL_all_associations/Brain_{tissue}.v11.allpairs.{chr}.parquet`

## Key method choice

GTEx v11 includes obtained allpairs files, and the local SuSiE parquets are summary files
with `pip`, `cs_id`, and `cs_size` columns. Use them for **credible-set overlap /
fine-mapping support** by default. See [`../common/reference_snippets.md`](../common/reference_snippets.md).

Do **not** run `coloc.abf` on `signif_pairs.parquet` alone — coverage is incomplete. 
- (Ammended: ran `coloc.abf` on `allpairs.parquet` files) for PP.H4.abf > 0.80
Do **not** report PP.H4 from SuSiE summary rows alone. Full `coloc.susie` is an
optional extension only if full SuSiE objects or LD-compatible full summary
statistics are available and documented.

## Methods (`_h/`)

| Script | Your task |
|---|---|
| `01.run_coloc_susie.R` | Loop Tier-1 + background loci × matched tissue; quantify CS/GWAS support; optional coloc |
| `02.prep_coloc_abf.R` | Prepare array for Tier-1 + background loci x matched tissue coloc.abf |
| `03.run_coloc_abf.R` | Run array for Tier-1 + background loci x matched tissue coloc.abf |
| `04.combine_coloc_abf.R` | Combine results from coloc.abf array Tier-1 + background x matched tissue |
| `02.summarize_results.R` | Support flags, optional PP.H4 flags, failure reasons |
| `03.exemplar_loci.R` | Rank top loci for figures (module 06) |

## Step-by-step instructions

### Step 1 — Pilot on one gene

Before scaling to all Tier-1 genes:

1. Pick **PLAGL1** (ASE top locus) or mentor-assigned exemplar.
2. Extract SuSiE summary rows for gene in matched GTEx tissue.
3. Subset AD GWAS to cis window (±1 Mb).
4. Harmonize variant IDs and allele orientation; count shared variants and CS coverage.
5. Record support metrics.
6. Run full coloc only if valid inputs are available.

**Checkpoint:** shared-variant fraction and CS coverage pass config thresholds;
method is labeled `cs_overlap` unless valid full-coloc inputs were used.

### Step 2 — Full Tier-1 loop

1. Iterate `coloc_target_loci.tsv.gz` and `background_target_loci.tsv.gz`.
2. Skip loci with insufficient overlap (`coloc_status = insufficient_overlap`).
3. Log progress every N genes. (N=100)

### Step 3 — Summarize

1. Define the primary family explicitly: Tier-1 AD CS-support tests, with the
   evaluated background reserved for enrichment.
2. Flag credible-set support using pre-specified CS coverage/PIP thresholds.
3. For optional full-coloc results only, flag PP.H4 ≥ 0.80 and ≥ 0.90 per config;
   do not apply p-value FDR to posterior probabilities.
4. Write summary table for README.

## Expected outputs

| File | Description |
|---|---|
| `_m/coloc_eqtl_gwas_full.tsv.gz` | Per-locus support and optional coloc results |
| `_m/coloc_eqtl_gwas_summary.tsv` | Support flags and optional PP.H4 flags |
| `_m/exemplar_loci.tsv` | Top candidates for figures |

## Run

```bash
cd colocalization/02_eqtl_gwas_coloc/_m
sbatch ../_h/step_1.sh   # 01.run_coloc_susie.R (may need array for scale)
sbatch ../_h/step_2.sh   # 02 + 03 summarize
```

## Sensitivity (optional extension)

- cis window ±100 kb
- Secondary traits: PD, SCZ, BMI (negative control)
- All 13 brain tissues vs 3 matched only

## Troubleshooting

| Issue | Suggestion |
|---|---|
| Zero shared variants | Verify variant_id format; check strand flips |
| Low CS coverage | Treat as insufficient support; document missingness instead of forcing interpretation |

## Results

## Analysis Summary

### Biological Question
This module addresses whether specific genes identified as BrainSeq Tier 1 genes (using DE shortlist, top 100 ASE loci by priority rank, ASE dissection targets and ASE/DE shared class of genes) contain shared variants within a cis region (±1Mb region) that are causal based on AD GWAS signal and brain eQTL signal in GTEx v11, separately in three brain regions (DLPFC, caudate and hippocampus), together with credible-set overlap from GTEx fine-mapping (SuSiE).

### Summary Answer
Colocazliation (`coloc.abf`) analysis isolated four genes supported by PP.H4.abf > 0.80, of which three from the DLPFC also included credible set overlap support (TSPAN14, PP.H4.abf = 0.976; SFI1, PP.H4.abf = 0.885; and PGBD1, PP.H4.abf = 0.855) and one from the Caudate containing strong pp80 support (EARS2, PP.H4.abf = 0.915). These results suggest 97.6% posterior probability that the variant driving AD risk at that locus is the same that changes TSPAN4 expresion in th DLPFC and 91.5% posterior probability that the same is true for the variant affecting EARS2 expression in the Caudate. 

### Inputs
- [ ] List all input files with paths
| File | Path | 
|---|---|
| paths | `colocalization/common/paths.yaml` |
| required_paths | `c("coloc_targets", "background_targets", "gwas_coloc_dir", "eqtl_gwas_abf_dir")` |
| tier1 | `paths$colocalization$coloc_targets` |
| background | `paths$colocalization$background_targets` |
| gwas_file | `paths$colocalization$gwas_coloc_dir`, `paste0(primary_trait_id`, `.tsv.gz` |
| gwas_dir | `paths$colocalization$gwas_coloc_dir`, `paste0(config$primary_trait`, `_by_chr` |
| config | `colocalization/common/coloc_config.yaml` |
| gtex_allpairs_dir | `config$gtex_allpairs_dir_eqtl` |
| susie_map | `colocalization/common/region_tissue_map.yaml` |
| eqtl_susie_suffix | `susie_map$file_patterns$eqtl_susie`

Inputs (Written by `02.prep_coloc_abf.R`):
`_m/abf/<target_class>/<gene_id_base>__manifest.tsv`
`_m/abf/<target_class>/<gene_id_base>__<tissue>__ad_eqtl_shared.tsv.gz`
`00_inputs/_m/gtex_manifest.tsv` (GTEx sample size per tissue, n_samples)

- [ ] Note sample sizes / row counts
| Results | File path | Rows |
|---|---|---|
| Merged results: | `/colocalization/02_eqtl_gwas_coloc/_m/coloc_eqtl_gwas_merged.tsv.gz` | 4796 rows |
| Ranked Tier 1 table written | `/colocalization/02_eqtl_gwas_coloc/_m/coloc_eqtl_gwas_tier1_ranked.tsv` | 723 rows |
| Exemplar loci written: | `/colocalization/02_eqtl_gwas_coloc/_m/exemplar_loci.tsv` | 10 genes; top 3 flagged as figure candidates|

--- 

### Sample Inclusion and Exclusion
- [ ] Gene tier definitions used
| Tier | Rule | Upstream path |
|---|---|---|
| **1** | ASE `dissection_target == TRUE` OR top 100 `locus_priority` OR in DE `manuscript_shortlist` OR ASE∩DE `class == shared` | See paths.yaml |
| **2** | Genes in MAGMA sets `DLPFC_PSI_*`, `*_TRANSCRIPT_USAGE_*`, `*_EXON_USAGE_*`; OR genes in WGCNA high-priority modules | MAGMA + WGCNA paths |
| **3** | ASE proj3win LFSR < 0.05 OR DE PSI proj3win LFSR < 0.05 (exploratory) | mash tables |
- [ ] Exclusion counts 
- [ ] missing coords, insufficient variant overlap, NA

---

### Preprocessing
- [ ] Harmonization steps (build, allele coding, variant ID format)
- other_allele: ref
- effect_allele: alt
- Build GRCh38
- variant_ID: chr_pos_ref_alt_b38
- [ ] cis window definition: 1,000,000 bp

### Statistical Model
- [ ] method documented: 
- CS overlap/fine-mapping support by default, 
- Full `coloc.abf` using allpairs GTEx eQTL inputs
- [ ] Primary trait tested:
- AD

### Covariates
- [ ] GWAS metadata documented (effect allele, beta/log(OR), SE, EAF/MAF, N, case fraction)

### Multiple Testing
- [ ] Primary family definition
- [ ] threshold strategy documented (CS/PIP support; PP.H4 thresholds only for valid full-coloc)
- PP.H4 > 0.80

### Primary Results
- [ ] Key numbers (n tested, n supported loci, top loci)
- Tier 1 AD loci: 723 (of 484 genes)
- Primary Tier 1 AD results contain 197 tested locus/tissue rows.
- Full summary table: `colocalization/02_eqtl_gwas_coloc/_m/coloc_eqtl_gwas_summary.tsv`

Loci by target class and support_status:
   target_class         support_status                N
   background           cs_overlap_complete           1203
   background           insufficient_cs_coverage      233
   background           insufficient_overlap          80
   background           no_susie_credible_set         2557
        tier1           cs_overlap_complete           197
        tier1           insufficient_cs_coverage      44
        tier1           insufficient_overlap          11
        tier1           no_susie_credible_set         471

coloc.abf family summary (all Tier 1 loci where coloc.abf ran), by tissue:
      tissue        n_abf_tested      n_cs_overlap_complete   n_cs_supported    n_pp80 n_pp90
      Caudate           345               103                     84             1      1
      DLPFC             133               47                      45             3      1
      Hippocampus       154               47                      41             0      0

Primary-family summary (Tier 1):
      evidence_tier     n_tested       n_cs_supported    n_cs_at_gwas_locus     n_pp80 n_pp90
      cs_and_pp80       3                 3                 1                       3      1
      cs_only           167               167               12                      0      0
      neither           26                0                 0                       0      0
      pp80_only         1                 0                 0                       1      1

   n_full_coloc_tested        mean_PP.H4        mean_PP.H3        mean_PP.H2        mean_PP.H1        mean_PP.H0
      3                       0.90565685        0.07468178        0.014236766       5.374973e-03      4.963075e-05
      167                     0.01470536        0.30876694        0.574931891       3.322238e-02      6.837343e-02
      26                      0.01214536        0.31426648        0.608436600       2.638218e-02      3.876938e-02
      1                       0.91500361        0.07957185        0.005424545       6.618151e-24      4.460412e-25
 
Tier 1 loci by evidence tier:
      evidence_rank     evidence_tier           N
            1              cs_and_pp80          3
            2              pp80_only            1
            3              cs_only              167
            4              neither              552

Exemplar loci for review (Tier 1):
    review_rank figure_candidate gene_name      tissue    evidence_tier       PP.H4.abf       max_gtex_pip        n_priority_sources
            1     TRUE              TSPAN14     DLPFC       cs_and_pp80       0.9762369379       0.20112652                  1
            2     TRUE              SFI1        DLPFC       cs_and_pp80       0.8852354198       0.25871730                  1
            3     TRUE              PGBD1       DLPFC       cs_and_pp80       0.8554981901       0.25405520                  1
            4     FALSE             EARS2       Caudate     pp80_only         0.9150036053       0.06423247                  1
            5     FALSE             LILRB4      DLPFC       cs_only           0.0610237993       0.97606874                  1
            6     FALSE             LINC00844   Caudate     cs_only           0.0283878802       0.74767667                  1
            7     FALSE             TACC3       DLPFC       cs_only           0.0043059986       0.17194259                  1
            8     FALSE             MIR4280HG   Caudate     cs_only           0.0034904189       0.34097242                  1
            9     FALSE             ZNF155      DLPFC       cs_only           0.0007216446       0.99825072                  1
           10     FALSE             CSNK1G2     Caudate     cs_only           0.0000708884       0.20335621                  1

Tier 1 loci passing the PP.H4 threshold:
   gene_name      gene_id_base      tissue      nsnps PP.H3.abf   PP.H4.abf   top_snp
      EARS2       ENSG00000103356   Caudate     6317  0.07957185  0.9150036   chr16_23518719_TA_T_b38
      TSPAN14     ENSG00000108219   DLPFC       8185  0.02205883  0.9762369   chr10_80494228_C_T_b38
      SFI1        ENSG00000198089   DLPFC       7342  0.07337950  0.8852354   chr22_31522687_C_T_b38
      PGBD1       ENSG00000137338   DLPFC       7009  0.12860701  0.8554982   chr6_28259100_G_A_b38

Tier 1 loci by target class and abf_status: 
   target_class         abf_status              N
      tier1           gene_not_in_tissue        90
      tier1           insufficient_overlap      1
      tier1           ok                        632
      background      insufficient_overlap      21
      background      ok                        4052

Background loci by tissue and coloc_status:
      tissue            coloc_status            N
      Caudate           insufficient_overlap    14
      Caudate           ok                      2149
      DLPFC             insufficient_overlap    5
      DLPFC             ok                      887
      Hippocampus       insufficient_overlap    2
      Hippocampus       ok                      1016

Background loci that ran coloc.abf, by tissue and pp80:
      tissue            pp80        N
      Caudate           FALSE       2143
      Caudate           TRUE        6
      DLPFC             FALSE       884
      DLPFC             TRUE        3
      Hippocampus       FALSE       1015
      Hippocampus       TRUE        1

Background loci passing the PP.H4 threshold:
    gene_name    gene_id_base      tissue nsnps   PP.H3.abf PP.H4.abf
 1:  SIGLEC11 ENSG00000161640     Caudate  7273 0.021219182 0.9584536
 2:  CD2AP-DT ENSG00000270761     Caudate  6504 0.093434586 0.9056268
 3:     KNOP1 ENSG00000103550     Caudate  6784 0.080042829 0.8973408
 4:    RNF185 ENSG00000138942     Caudate  6430 0.105807381 0.8337825
 5:  YPEL3-DT ENSG00000250616     Caudate  3095 0.159377567 0.8282232
 6:   PRKRIP1 ENSG00000128563     Caudate  5316 0.066324997 0.8057060
 7:    PABPC1 ENSG00000070756       DLPFC  6131 0.007169115 0.9922468
 8:  SERPINB1 ENSG00000021355       DLPFC  8166 0.053965571 0.9078973
 9:   ZSCAN31 ENSG00000235109       DLPFC  7009 0.140521243 0.8580290
10:  SERPINF2 ENSG00000167711 Hippocampus  7980 0.062215876 0.9316372

                     top_snp
 1:   chr19_49959041_G_C_b38
 2:    chr6_47511400_G_A_b38
 3:   chr16_19710484_C_T_b38
 4:   chr22_31486799_G_A_b38
 5:   chr16_30010081_C_T_b38
 6:   chr7_102362517_C_T_b38
 7:   chr8_100663356_T_C_b38
 8:     chr6_2841905_C_T_b38
 9:    chr6_28298372_T_C_b38
10: chr17_1728046_TGAG_T_b38

Loci with a coloc.abf posterior: 4684 of 4796

- [ ] Table links under `_m/`
      - Credibe-set summary written: "eqtl_gwas_cs_summary.tsv.gz" (2100 rows)
      - CS-overlap results: "coloc_eqtl_gwas_full.tsv.gz" (4796 rows, 51 columns)
      - Tier 1 coloc.abf summary: "/abf/tier1_coloc_abf_summary_combined.tsv" (723 rows)
      - Background coloc.abf summary: "abf/background_coloc_abf_summary_combined.tsv" (4073 rows)
      - Ranked Tier 1 table: "coloc_eqtl_gwas_tier1_ranked.tsv" (723 rows)
      - Exemplar loci: "exemplar_loci.tsv" (10 genes; top 3 flagged as figure candidates)
      - Merged results: "coloc_eqtl_gwas_merged.tsv.gz" (4796 rows)
      - Summary counts written: "coloc_eqtl_gwas_summary_counts.tsv" (4073 across 3550 genes | Expected loci: 4073 | missing: 0 | not in target file: 0)
      - coloc.abf family counts written: "coloc_eqtl_gwas_abf_family_counts.tsv"
      - Primary summary written: "coloc_eqtl_gwas_summary.tsv"


### Sensitivity Analyses
- [ ] Which sensitivities were run (if any)
- Tier 1
- cs_and pp80
- PP.H4.abf: PP.H4 ≥ 0.80
- ASE Dissection, DE shortlist, ASE vs DE shared

### Replication or Validation
NA

### Figures and Tables
colocalization/02_eqtl_gwas_coloc/_m/exemplar_loci.tsv
colocalization/02_eqtl_gwas_coloc/_m/coloc_eqtl_gwas_tier1_ranked.tsv
colocalization/02_eqtl_gwas_coloc/_m/coloc_eqtl_gwas_summary.tsv
colocalization/02_eqtl_gwas_coloc/_m/coloc_eqtl_gwas_summary_counts.tsv
colocalization/02_eqtl_gwas_coloc/_m/coloc_eqtl_gwas_abf_family_counts.tsv

### Interpretation
- [ ] Cautious tissue-appropriate language
- [ ] Distinguish primary vs exploratory

### Limitations
GTEx EUR, AD GWAS EUR, BrainSeq African-American ancestry

### Reproducibility
- [ ] Script names, SLURM job IDs, conda env, sessionInfo excerpt
- step_1.9331163.log (rnaseq)
- coloc_02_2_background.9335765_103550.log (rnaseq)
- coloc_02_2_tier1.9335697_1-484.log (rnaseq)
- coloc_02_3_background.9510537_1-3550.log (coloc) 
- coloc_02_3_tier1.9510598_1-484.log (coloc)
- step_4.9515937.log (rnaseq)
- step_5.9516360.log (rnaseq)
- step_6.9516523.log (rnaseq)

Script names and Hash:
colocalization/02_eqtl_gwas_coloc/_h/01.run_coloc_susie.R: 85da72c5 2026-10-09 10:40 Add new output file name to header summary.
colocalization/02_eqtl_gwas_coloc/_h/02.prep_coloc_abf.R: 086fae01 2026-10-08 14:40 Added changes and bug fixes to script. Checked if parse errors occur before commit.
colocalization/02_eqtl_gwas_coloc/_h/03.run_coloc_abf.R: ec0fd37d 2026-10-11 13:21 Requires arrow for tsv.gz file loading.
colocalization/02_eqtl_gwas_coloc/_h/04.combine_coloc_abf.R: 7e63e41c 2026-10-09 11:19 Update header for accurate file paths and use.
colocalization/02_eqtl_gwas_coloc/_h/05.summarize_results.R: d1de3cd4 2026-10-11 14:32 Correct script bug n_cs_overlap_complete.
colocalization/02_eqtl_gwas_coloc/_h/06.exemplar_loci.R: dc988586 2026-10-09 12:57 Check for typos that would stop script.
colocalization/02_eqtl_gwas_coloc/_h/step_1.sh: bfeacaec 2026-10-09 14:43 Change account and partition for job to run.
colocalization/02_eqtl_gwas_coloc/_h/step_2_background.sh: 5c3468fd 2026-10-09 15:22 Fix path name for gene_list.
colocalization/02_eqtl_gwas_coloc/_h/step_2_tier1.sh: 624ab34c 2026-10-09 15:16 Add tier 1 script for array.
colocalization/02_eqtl_gwas_coloc/_h/step_3_background.sh: 0b706c9f 2026-10-09 15:44 Create step 3 for background array coloc.
colocalization/02_eqtl_gwas_coloc/_h/step_3_tier1.sh: e221528f 2026-10-09 15:43 Create step 3 for coloc tier1.
colocalization/02_eqtl_gwas_coloc/_h/step_4.sh: 31e7ca7e 2026-10-09 15:57 Update log name at output.
colocalization/02_eqtl_gwas_coloc/_h/step_5.sh: d0aeb382 2026-10-09 15:57 Add script for summarizing results.
colocalization/02_eqtl_gwas_coloc/_h/step_6.sh: 2ac84044 2026-10-09 16:00 Add step 6 script for exemplar loci.
colocalization/02_eqtl_gwas_coloc/_m/coloc_eqtl_gwas_abf_family_counts.tsv: 6fdc1dc1 2026-10-12 13:03 Summary abf counts used for results.
d59f171d 2026-10-12 13:03 Summary counts used for results.
363396ac 2026-10-12 13:05 coloc summary results.
584e0a70 2026-10-12 13:04 tier 1 ranked results.
18d8c490 2026-10-12 13:02 exemplar loci used for results
5cfe0718 2026-10-12 13:06 Background coloc results.
fd9d561a 2026-10-12 13:06 Combined tier 1 coloc results.
-----
sessionInfo()
01.run_coloc_susie.R
attached base packages:
[1] stats     graphics  grDevices utils     datasets  methods   base     

other attached packages:
[1] yaml_2.3.10       arrow_21.0.0      data.table_1.17.8 here_1.0.2       

loaded via a namespace (and not attached):
 [1] assertthat_0.2.1  R6_2.6.1          bit_4.6.0         tidyselect_1.2.1 
 [5] magrittr_2.0.4    glue_1.8.0        R.utils_2.13.0    bit64_4.6.0-1    
 [9] lifecycle_1.0.4   cli_3.6.5         R.methodsS3_1.8.2 vctrs_0.6.5      
[13] compiler_4.4.3    R.oo_1.27.1       rprojroot_2.1.1   tools_4.4.3      
[17] purrr_1.1.0       rlang_1.1.6   
-----
02.prep_coloc_abf.R
attached base packages:
[1] stats     graphics  grDevices utils     datasets  methods   base     

other attached packages:
[1] arrow_21.0.0      yaml_2.3.10       data.table_1.17.8 here_1.0.2       

loaded via a namespace (and not attached):
 [1] assertthat_0.2.1  R6_2.6.1          bit_4.6.0         tidyselect_1.2.1 
 [5] magrittr_2.0.4    glue_1.8.0        tibble_3.3.0      R.utils_2.13.0   
 [9] pkgconfig_2.0.3   generics_0.1.4    dplyr_1.1.4       bit64_4.6.0-1    
[13] lifecycle_1.0.4   cli_3.6.5         R.methodsS3_1.8.2 vctrs_0.6.5      
[17] withr_3.0.2       compiler_4.4.3    R.oo_1.27.1       rprojroot_2.1.1  
[21] tools_4.4.3       purrr_1.1.0       pillar_1.11.1     rlang_1.1.6      
-----
03.run_coloc_abf.R
attached base packages:
[1] stats     graphics  grDevices utils     datasets  methods   base     

other attached packages:
[1] coloc_5.2.3         yaml_2.3.12         data.table_1.18.6.1
[4] here_1.0.2         

loaded via a namespace (and not attached):
 [1] Matrix_1.7-6       gtable_0.3.6       dplyr_1.2.1        compiler_4.4.3    
 [5] crayon_1.5.3       tidyselect_1.2.1   Rcpp_1.1.2         dichromat_2.0-1   
 [9] gridExtra_2.3.1    susieR_0.14.2      scales_1.4.0       lattice_0.23-1    
[13] ggplot2_4.0.3      R6_2.6.1           plyr_1.8.9         generics_0.1.4    
[17] mixsqp_0.3-54      viridis_0.6.5      tibble_3.3.1       rprojroot_2.1.1   
[21] pillar_1.11.1      RColorBrewer_1.1-3 rlang_1.3.0        reshape_0.8.10    
[25] S7_0.2.2           viridisLite_0.4.3  cli_3.6.6          magrittr_2.0.5    
[29] grid_4.4.3         irlba_2.3.7        lifecycle_1.0.5    vctrs_0.7.3       
[33] glue_1.8.1         farver_2.1.2       matrixStats_1.5.0  tools_4.4.3       
[37] pkgconfig_2.0.3   

-----
04.combine_coloc_abf.R
attached base packages:
[1] stats     graphics  grDevices utils     datasets  methods   base     

other attached packages:
[1] yaml_2.3.10       data.table_1.17.8 here_1.0.2       

loaded via a namespace (and not attached):
[1] compiler_4.4.3    rprojroot_2.1.1   tools_4.4.3       R.methodsS3_1.8.2
[5] R.utils_2.13.0    R.oo_1.27.1      
-----
05.summarize_results.R
attached base packages:
[1] stats     graphics  grDevices utils     datasets  methods   base     

other attached packages:
[1] yaml_2.3.10       data.table_1.17.8 here_1.0.2       

loaded via a namespace (and not attached):
[1] compiler_4.4.3    rprojroot_2.1.1   tools_4.4.3       R.methodsS3_1.8.2
[5] R.utils_2.13.0    R.oo_1.27.1      
-----
06.exemplar_loci.R
attached base packages:
[1] stats     graphics  grDevices utils     datasets  methods   base     

other attached packages:
[1] yaml_2.3.10       data.table_1.17.8 here_1.0.2       

loaded via a namespace (and not attached):
[1] compiler_4.4.3    rprojroot_2.1.1   tools_4.4.3       R.methodsS3_1.8.2
[5] R.utils_2.13.0    R.oo_1.27.1      
Review exemplar_loci.tsv with mentor before module 06.

### Recommended Manuscript Placement
- [ ] main text / supplement / exploratory only
primary results (Tier 1 AD colocalization and cs_overlap)

## Recommended manuscript placement

Supplement primary (Tier-1 AD locus-support table); main figure only for strong exemplar loci.
