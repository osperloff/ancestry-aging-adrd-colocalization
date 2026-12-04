# 01_gene_prioritization: Pre-Specified Coloc Target Lists

**Status:** Student workbook — freeze tiers **before** running coloc in modules 02–03.

## Biological Question

Which genes from DE, ASE, and WGCNA should enter colocalization as **pre-specified
priority targets**, and what matched background set supports enrichment testing?

## Learning objectives

1. Combine upstream evidence into Tier 1/2/3 without post hoc threshold tuning.
2. Attach genomic coordinates and cis windows for each target locus.
3. Build a length-matched background gene set and target-loci table for module 05.

## Prerequisites

- Phase 1 complete (`00_inputs/_m/gtex_manifest.tsv` exists)
- Path registry: [`../common/paths.yaml`](../common/paths.yaml)

## Tier definitions

| Tier | Rule | Upstream path |
|---|---|---|
| **1** | ASE `dissection_target == TRUE` OR top 100 `locus_priority` OR in DE `manuscript_shortlist` OR ASE∩DE `class == shared` | See `paths.yaml` |
| **2** | Genes in MAGMA sets `DLPFC_PSI_*`, `*_TRANSCRIPT_USAGE_*`, `*_EXON_USAGE_*`; OR genes in WGCNA high-priority modules | MAGMA + WGCNA paths |
| **3** | ASE proj3win LFSR < 0.05 OR DE PSI proj3win LFSR < 0.05 (exploratory) | mash tables |

### Definitions: 
- [ ] ASE: Allele specific expression
- [ ] DE: differential expression
- [ ] ASEnDE: Allele specific and differential expression
- [ ] DLPFC_PSI: Dorsolateral prefrontal cortex percent spliced in
- [ ] proj3win: lfsr < 0.05 using mash modeling 3 way interaction for age and ancestry across different brain regions
      
**Exclusions:** 
- [ ] reference-bias-flagged ASE genes;
- [ ] genes missing from `gene-annotation.tsv`.

## Methods (`_h/`)

| Script | Task |
|---|---|
| `01.build_gene_tiers.R` | Merge upstream tables; assign tier + `tier_sources` tags |
| `02.background_match.R` | Match Tier-1 genes to background by gene length / chromosome |

## Step-by-step workflow

### Step 1 — Build tiers

1. Load paths from [`../common/paths.yaml`](../common/paths.yaml).
2. Harmonize all gene IDs with `strip_ver()`.
3. For each tier rule, tag genes with source strings (e.g. `ase_dissection|de_shortlist`).
4. If a gene qualifies for multiple tiers, assign **lowest tier number** (1 > 2 > 3).
5. Join `gene-annotation.tsv` for chrom/start/end/strand/gene_name.

**Checkpoint:** Tier 1 size documented (expected ~100–500 depending on overlap); no duplicate gene_id_base × tissue rows unless tissue-specific entries intended.

### Step 2 — Background matching

1. From all genes tested in ASE or DE, exclude Tier 1–3 priority genes.
2. Match each Tier-1 gene to 5–10 background genes on:
   - same chromosome
   - similar gene length (±20%)
   - present in GTEx eGenes for matched tissue (optional filter)
3. Record match IDs for transparency.

**Checkpoint:** background count ≥ Tier-1 count and each background gene can be
evaluated with the same GTEx/GWAS workflow as its matched Tier-1 gene.

### Step 3 — Target loci table

For each Tier-1 gene × tissue:
- Set `gtex_tissue` from [`../common/region_tissue_map.yaml`](../common/region_tissue_map.yaml)
- Compute `cis_start`, `cis_end` using `cis_window_primary_bp` from config (±1 Mb)

For each matched background gene:
- Carry forward `tier1_gene_id_base`, `match_id`, `tissue`, and `gtex_tissue`
- Compute the same cis-window fields
- Set `target_class = "background"` so module 02 evaluates query and background
  loci using the same evidence rule

## Expected outputs

| File | Description |
|---|---|
| `_m/gene_tiers.tsv.gz` | All tiered genes |
| `_m/background_genes.tsv.gz` | Matched null set |
| `_m/coloc_target_loci.tsv.gz` | Tier-1 loci with coordinates and cis windows |
| `_m/background_target_loci.tsv.gz` | Background loci with coordinates and cis windows |

## Interpretation notes

- Tier 1 is the **only** set for primary coloc inference.
- Document overlap between tiers and upstream modules in README Results.

### Biological Question
Which genes from DE, ASE, and WGCNA should enter colocalization as **pre-specified
priority targets**, and what matched background set supports enrichment testing?

### Summary Answer
Tier 1 contains 484 genes of interest among which there are 375 Caudate, 159 DLPFC, and 189 hippocampus gene-region loci selected from ASE dissection targets, the top 100 ASE loci, DE manuscript shortlist and genes with shared ASE/DE signals, of which 620 loci matched to 7 background genes by chromosome, biotype, GTEx eGene status and gene length (±20%), providing 3,550 unique background genes (4,073 gene-region loci) for enrichment testing, evaluated in ±1 Mb cis windows. 

### Inputs
- [ ] List all input files with paths
| Call tag | Path |
|---|---|
| paths | `read_yaml(here("colocalization/common/paths.yaml"))` |
| config | `read_yaml(here("colocalization/common/coloc_config.yaml"))` |

| Dataset | Path |
|---|---|
| ase_locus_priority | `/ase_analysis/tissue_comparison/06_locus_dissection/_m/locus_priority.tsv.gz` |
| de_manuscript_shortlist | `/differential_expression/interaction_model/tissue_comparison/07_joint_usage_abundance/_m/prioritization/manuscript_shortlist.tsv` |
| ase_vs_de | `/ase_analysis/tissue_comparison/03_cross_model_de/_m/ase_vs_de.by_gene_tissue.tsv.gz` |
| wgcna_high_priority | `/network_analysis/wgcna/tissue_comparison/06_priority_modules/_m/high_priority_modules.tsv` |
| wgcna_caudate | `/network_analysis/wgcna/caudate/_m/modules.csv` |
| wgcna_dlpfc | `/network_analysis/wgcna/dlpfc/_m/modules.csv` |
| wgcna_hippocampus | `/network_analysis/wgcna/hippocampus/_m/modules.csv` |
| de_mash_summary | `/differential_expression/interaction_model/tissue_comparison/_m/genes/mash.interaction.summary.tsv.gz`

Outputs from `01.build_gene_tiers.R` and `02.background_match.R` serve as inputs for `03.prep_coloc_list.R`:
- `colocalization/01_gene_prioritization/_m/coloc_target_loci.tsv.gz`
- `colocalization/01_gene_prioritization/_m/background_target_loci.tsv.gz`
- `colocalization/01_gene_prioritization/_m/tier1_match_status.tsv.gz`

Note sample sizes / row counts
ASE Locus Priority:
- [ ] Number of rows: 15412
- [ ] Number of columns: 12
- [ ] ASE top-100 source contains 99 unique genes and 297 gene-tissue rows.
- [ ] ASE dissection source contains 99 unique genes and 297 gene-tissue rows.

DE Manuscript Shortlist:
- [ ] Number of rows: 79
- [ ] Number of columns: 19
- [ ] Shortlist contains 59 shortlist genes before filtering.
- [ ] DE-shortlist source contains 58 unique genes and 73 gene_tissue rows after QC filtering.

ASE vs DE:
- [ ] Number of rows: 39,402
- [ ] Number of columns: 13
- [ ] Missing values: none

ASE vs DE class value counts:
| Class | N |
|---|---|
| ASE_only | 7001 |
| DE_only | 3517 |
| neither | 28049 |
| shared | 835 |

**Summary:** ASE-DE shared source contains 753 unique genes and 835 gene-tissue rows.

WGCNA High Priority:
- Number of rows: 0
- Number of columns: 22

WGCNA DLPFC/caudate/hippocampus each have:
- Number of rows: 30001
- Number of columns: 2

DE MASH summary:
- Number of rows: 34627
- Number of columns: 31

Background gene x tissue rows: 4073 before deduplication, 4073 after.

### Sample Inclusion and Exclusion

| Tier | Rule | Upstream path |
|---|---|---|
| **1** | ASE `dissection_target == TRUE` OR top 100 `locus_priority` OR in DE `manuscript_shortlist` OR ASE∩DE `class == shared` | See `paths.yaml` |
| **2** | Genes in MAGMA sets `DLPFC_PSI_*`, `*_TRANSCRIPT_USAGE_*`, `*_EXON_USAGE_*`; OR genes in WGCNA high-priority modules | MAGMA + WGCNA paths |
| **3** | ASE proj3win LFSR < 0.05 OR DE PSI proj3win LFSR < 0.05 (exploratory) | mash tables |

**Exclusions:** reference-bias-flagged ASE genes; genes missing from `gene-annotation.tsv`.

ASE Dissection Target and Top 100 Locus Priority: 
- [ ] Score-availability filter removed 4702 rows (65.4%) that passed `ref_bias_clean` but had missing score.
- [ ] Top 100 genes by priority_rank all have non-missing score values: no shift expected from the new score filter in that subset.

**Summary:** This data reflects the top 100 genes from across three brain regions, not a genome-wide tissue specific locus priority that can be pulled from '`ase_variant_dissection_caudate`, `hippocampus`, `DLPFC`' files.

- PSI rows with more than one gene in gene_id: 0
- Reference-bias exclusion (`ase_evidence_only`): removed 4038 gene_tissue rows. 
- Tier 2 checkpoint passed: each gene_id_base x tissue combination occurs only once.
- Annotation filtering removed 0 gene-tissue rows.

Background Matching:
- Primary cis window (bp): 1000000
- Reference-bias exclusion mode: ase_evidence_only
- Reference-bias NA rule: flagged
- Background tier exclusion: tier1_only
- Background GTEx matching: egene_status
- Matches per Tier-1 target (k): 7
- Length windows tried in order: ±20%, ±30%, ±50%
- Random seed: 123
Reference-bias-flagged genes: 8220 (should match the count in 01.build_gene_tiers.R log).
Pool after excluding tiered genes (tier1_only): 40142 genes (484 excluded).
Pool genes with usable annotation: 40142 (0 dropped).
GTEx Brain_Caudate_basal_ganglia: 27741 genes, 13190 eGenes (qval < 0.05)
GTEx Brain_Frontal_Cortex_BA9: 27892 genes, 12989 eGenes (qval < 0.05)
GTEx Brain_Hippocampus: 27218 genes, 9369 eGenes (qval < 0.05)

### Preprocessing
ASE-DE shared source contains 753 unique genes and 835 gene-tissue rows.
Tier 1 contains 894 unique genes and 1185 unique gene-tissue rows (before reference-bias and annotation filters).
NOTE: Tier 1 contains: 894 unique genes, outside the approximate 100-500 expectation. The ASE-DE shared rule alone contributes 753 genes. No post hoc filtering was applied. Genes were selected based on priority score, ase_dissection target, DE manuscript shortlist, and shared gene specifications. Genes were not filtered for LFSR value for Tier 1.

Tier 1 checkpoint passed: each gene_id_base x tissue combination occurs only once.
      tissue        N
      Caudate       705
      DLPFC         205
      Hippocampus   275

Tier 1 evidence-source combinations:
    tier_sources                                N
    ase_de_shared                               815
    ase_dissection|ase_top100                   277
    de_shortlist                                73
    ase_de_shared|ase_dissection|ase_top100     20

17 of 20 selected Entrez IDs mapped to an Ensembl gene ID
Parsed 10 MAGMA gene sets and 136 gene-set membership rows.


103 Tier 1 targets have no background. Exclude these from the Tier 1 side of enrichment comparisons (use tier1_match_status.tsv.gz):
### Statistical Model
- [ ] method documented: CS overlap/fine-mapping support by default, optional full coloc only with valid inputs
- [ ] Primary trait and secondary traits tested

### Covariates
- [ ] GWAS metadata documented (effect allele, beta/log(OR), SE, EAF/MAF, N, case fraction)

### Multiple Testing
- [ ] Primary family definition
- [ ] threshold strategy documented (CS/PIP support; PP.H4 thresholds only for valid full-coloc)

### Primary Results
Tier Results (pre-filtering):
Final tier counts:
    tier    N
     1      723
     2      11
     3      3218

Final tier counts by tissue:
    tier    tissue        N
     1      Caudate       375
     1      DLPFC         159
     1      Hippocampus   189
     2      DLPFC         11
     3      Caudate       760
     3      DLPFC         1184
     3      Hippocampus   1274
-----
Tier 1:
Final Tier 1 rows by tissue and assigned-tier evidence scope:
      tissue        assigned_tier_scope                               N
      Caudate       cross_tissue_target_expansion                     85
      Caudate       cross_tissue_target_expansion|tissue_specific     14
      Caudate       tissue_specific                                   276
      DLPFC         cross_tissue_target_expansion                     96
      DLPFC         cross_tissue_target_expansion|tissue_specific     3
      DLPFC         tissue_specific                                   60
      Hippocampus   cross_tissue_target_expansion                     96
      Hippocampus   cross_tissue_target_expansion|tissue_specific     3
      Hippocampus   tissue_specific                                   90

Final unique Tier 1 genes: 484
-----
Tier 2:
Selected MAGMA gene sets:
    gene_set              N
    DLPFC_PSI_all         20
    DLPFC_PSI_negative    10
    DLPFC_PSI_positive    10

MAGMA Tier 2 evidence contains 17 unique genes and 34 gene-set membership rows.
WGCNA Tier 2 evidence contains 0 unique genes and 0 gene-module membership rows.

NOTE: Tier 2 has no evidence for: Caudate, Hippocampus. 
Selected MAGMA set tissues: DLPFC. 
WGCNA high-priority module regions. 
This reflects the upstream gene-set/module selection, not a filtering step here.

Tier 2 contains 17 unique genes and 17 unique gene-tissue rows.
Tier 2 row counts by tissue:
  tissue: DLPFC       N=17
Tier 2 evidence-source combinations:
  tier_sources: magma_interaction_set     N=17
-----
Tier 3:
Available ASE peak-window values:
[1] "early" "late"  "mid"  

ASE Tier 3 evidence contains 4486 unique genes and 7836 gene-tissue rows.

Available DE interaction feature types:
[1] "EXONS"       "GENES"       "PSI"         "TRANSCRIPTS"

Check: PSI tissue_min_lfsr == min(early, mid, late window LFSR), by tissue:
    tissue      n_rows      all_equal     n_na_mismatch   n_value_mismatch
    Caudate     403650      TRUE             0                0
    DLPFC       403650      TRUE             0                0
    Hippocampus 403650      TRUE             0                0
  
DE PSI Tier 3 evidence contains 42 unique genes and 50 gene-tissue rows.
Final Tier 3 candidate table contains 4520 unique genes and 7883 gene-tissue rows.

Tier 3 source combinations:
      tier_sources                              N
      ase_proj3win_lfsr                         7833
      de_psi_proj3win_lfsr                      47
      ase_proj3win_lfsr|de_psi_proj3win_lfsr    3
----

Background 
Background pool (GTEx-present genes) by tissue and biotype class:
      tissue        biotype_class       N
      Caudate       protein_coding      15695
      Caudate       lncRNA              8330
      Caudate       pseudogene          1036
      Caudate       other               402
      DLPFC         protein_coding      15713
      DLPFC         lncRNA              8468
      DLPFC         pseudogene          1018
      DLPFC         other               390
      Hippocampus   protein_coding      15704
      Hippocampus   lncRNA              8127
      Hippocampus   pseudogene          924
      Hippocampus   other               389

Tier 1 gene-tissue targets: 723

Tier 1 targets present in GTEx, by tissue:
      tissue      n_targets     n_gtex_tested   frac_gtex_tested
      Caudate     375           346             0.923
      DLPFC       159           133             0.836
      Hippocampus 189           154             0.815

Tier 1 match outcome by tissue:
    tissue            match_status                N
    Caudate           insufficient_candidates     9
    Caudate           matched                     316
    Caudate           matched_relaxed_window      21
    Caudate           not_in_gtex_tissue          29
    DLPFC             insufficient_candidates     2
    DLPFC             matched                     120
    DLPFC             matched_relaxed_window      11
    DLPFC             not_in_gtex_tissue          26
    Hippocampus       insufficient_candidates     2
    Hippocampus       matched                     142
    Hippocampus       matched_relaxed_window      10
    Hippocampus       not_in_gtex_tissue          35

Balance check, matched Tier 1 vs background (frac_gtex_egene is NaN if GTEx table has no qval column.)
  set           tissue        n_rows    frac_protein_coding   frac_gtex_egene     median_length   frac_ref_bias_flagged
  background    Caudate       2359      0.8100890             0.5875371           6055.0            0.30394235
  tier1         Caudate       337       0.8100890             0.5875371           6328.0            0.02670623
  background    DLPFC         917       0.7557252             0.5648855           5738.0            0.29770992
  tier1         DLPFC         131       0.7557252             0.5648855           5890.0            0.05343511
  background    Hippocampus   1064      0.7434211             0.5065789           5871.5            0.31296992
  tier1         Hippocampus   152       0.7434211             0.5065789           6208.0            0.06578947

Length ratio (background / Tier 1) summary:
   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
 0.5021  0.8689  0.9611  0.9683  1.0702  1.4799 

Background gene-tissue loci matched to more than one Tier 1 target: 244 (run once; mapping kept in background_genes.tsv.gz).

Background loci by their own tier (NA = untiered):
      tissue        tier      N
      Caudate       3         110
      Caudate       NA        2053
      DLPFC         2         1
      DLPFC         3         56
      DLPFC         NA        835
      Hippocampus   3         55
      Hippocampus   NA        963

Summary:
 Tier 1 gene-tissue targets: 723
 Tier 1 targets matched: 620 (42 with a relaxed length window)
 Background match records: 4340
 Unique background genes: 3550
 Unique background gene-tissue loci (coloc runs): 4073

Background gene x tissue rows: 4073 before dedupe, 4073 after.
Coloc run list by target class and tissue:
    target_class      tissue        n_loci          n_in_enrichment
    tier1             Caudate       375             337
    tier1             DLPFC         159             131
    tier1             Hippocampus   189             152
    background        Caudate       2163            2163
    background        DLPFC         892             892
    background        Hippocampus   1018            1018

- [ ] Table links under `_m/`
colocalization/01_gene_prioritization/_m/background_genes.tsv.gz
colocalization/01_gene_prioritization/_m/background_target_loci.tsv.gz
colocalization/01_gene_prioritization/_m/coloc_target_loci.tsv.gz
colocalization/01_gene_prioritization/_m/gene_tiers.tsv.gz
colocalization/01_gene_prioritization/_m/tier1_match_status.tsv.gz

Wrote 4796 loci: /colocalization/01_gene_prioritization/_m/coloc_run_list.tsv
Wrote 484 unique tier1 genes: /colocalization/01_gene_prioritization/_m/tier1_list.txt. Use --array=1-484%25 for this class.
Wrote 3550 unique background genes: /colocalization/01_gene_prioritization/_m/background_list.txt. Use --array=1-3550%25 for this class.

### Sensitivity Analyses
ASE sensitivity bias exclusion
Final top 100 ranked ASE locus priority genes included genes in original top 100 locus priority list
Annotation filtering (for chr, pos, ref, alt reference)

28 flagged gene-tissue rows (23 genes) have no ASE-derived source and are removed only under 'gene_wide'.
Tier migration of flagged rows under 'ase_evidence_only' (NA = dropped):
 tier_before      tier_ase_evidence_only      N
  1                     1                     26
  1                     NA                    462
  2                     2                     3
  3                     3                     6
  3                     NA                    3576

Tier sizes under each reference-bias mode (before annotation filtering):
  mode                tier      gene_tissue_rows    unique_genes
  ase_evidence_only     1               723             484
  ase_evidence_only     2               11              11
  ase_evidence_only     3               3218            1912
  before_exclusion      1               1185            894
  before_exclusion      2               11              11
  before_exclusion      3               6794            4099
  gene_wide             1               697             463
  gene_wide             2               8               8
  gene_wide             3               3212            1906

Tier 3 LFSR threshold: 0.05

### Replication or Validation
ASE sensitivity bias exclusion: Applied reference-bias mode 'ase_evidence_only': removed 4038 gene_tissue rows. 
PSI window check passed: tissue_min_lfsr equals the minimum of the three projected windows.

### Figures and Tables


### Interpretation
- [ ] Cautious tissue-appropriate language
- [ ] Distinguish primary vs exploratory

### Limitations
GTEx EUR, AD GWAS EUR, BrainSeq mixed ancestry

### Reproducibility
SLURM job IDs: 
colocalization/01_gene_prioritization/_m/logs/step_1.9330018.log
colocalization/01_gene_prioritization/_m/logs/step_2.9330951.log

Script names and HASH:
colocalization/01_gene_prioritization/_h/01.build_gene_tiers.R: a54552ed 2026-10-08 20:33 Fix bugs and typos in scirpt.
colocalization/01_gene_prioritization/_h/02.background_match.R: 8a334b1d 2026-10-08 20:48 Input script from colocalization-saved for background_match.R
colocalization/01_gene_prioritization/_h/03.prep_coloc_list.R: 5cc4e71c 2026-10-08 15:02 Add tier 1 and background list for coloc prep.
colocalization/01_gene_prioritization/_h/step_1.sh: ed9d8bcb 2026-10-08 20:53 Change job name to show coloc_01_1
colocalization/01_gene_prioritization/_h/step_2.sh: e592125d 2026-10-08 20:52 Add script for prep coloc list.R script.

-----
sessionInfo():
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
colocalization/01_gene_prioritization/_h/01.build_gene_tiers.R:
attached base packages:
[1] stats4    stats     graphics  grDevices utils     datasets  methods  
[8] base     

other attached packages:
[1] org.Hs.eg.db_3.20.0  AnnotationDbi_1.68.0 IRanges_2.40.0      
[4] S4Vectors_0.44.0     Biobase_2.66.0       BiocGenerics_0.52.0 
[7] yaml_2.3.10          data.table_1.17.8    here_1.0.2          

loaded via a namespace (and not attached):
 [1] crayon_1.5.3            vctrs_0.6.5             httr_1.4.7             
 [4] cli_3.6.5               rlang_1.1.6             DBI_1.2.3              
 [7] UCSC.utils_1.2.0        png_0.1-8               jsonlite_2.0.0         
[10] bit_4.6.0               Biostrings_2.74.0       rprojroot_2.1.1        
[13] KEGGREST_1.46.0         fastmap_1.2.0           GenomeInfoDb_1.42.0    
[16] memoise_2.0.1           compiler_4.4.3          RSQLite_2.4.3          
[19] blob_1.2.4              pkgconfig_2.0.3         XVector_0.46.0         
[22] R.oo_1.27.1             R.utils_2.13.0          R6_2.6.1               
[25] GenomeInfoDbData_1.2.13 R.methodsS3_1.8.2       tools_4.4.3            
[28] bit64_4.6.0-1           zlibbioc_1.52.0         cachem_1.1.0  

----- 
colocalization/01_gene_prioritization/_h/02.background_match.R:
attached base packages:
[1] stats     graphics  grDevices utils     datasets  methods   base     

other attached packages:
[1] yaml_2.3.10       data.table_1.17.8 here_1.0.2       

loaded via a namespace (and not attached):
[1] compiler_4.4.3    rprojroot_2.1.1   tools_4.4.3       R.methodsS3_1.8.2
[5] R.utils_2.13.0    R.oo_1.27.1   
-----
colocalization/01_gene_prioritization/_h/03.prep_coloc_list.R:
attached base packages:
[1] stats     graphics  grDevices utils     datasets  methods   base     

other attached packages:
[1] data.table_1.17.8 here_1.0.2       

loaded via a namespace (and not attached):
[1] compiler_4.4.3    rprojroot_2.1.1   tools_4.4.3       R.methodsS3_1.8.2
[5] R.utils_2.13.0    R.oo_1.27.1 

### Recommended Manuscript Placement
- methods
- supplement
## Recommended manuscript placement

Methods: gene prioritization criteria (main or supplement); full Tier 3 list supplement only.
