# Student guide: ASE lead variants × GTEx (module 04)

A step-by-step companion to the scaffold in this folder. It does **not** replace the
scaffold — the scaffold's `# TODO` lines are your exercises. This guide gives you the
concepts, the exact data locations, the environment, and code for the mechanical parts
(reading files, joining), so you can spend your effort on the analysis, not on plumbing.

Written 2026-08-08 as part of the ASE/cis_afd review. If anything here disagrees with the
scaffold `README.md`, this guide is newer (it fixes a wrong "no SuSiE credible sets" note).

---

## 1. The big picture — what you're doing and why it matters

Our headline finding is bulk-tissue: ancestry reshapes brain aging through glial/immune
splicing. The **ASE** analysis adds a *within-person, genetic* line of evidence — at
hundreds of genes, the two inherited copies (African- vs European-ancestry haplotypes) are
expressed at different levels, and that difference changes with age. That points to a
**cis-regulatory variant** (a DNA change near the gene) driving the effect.

Your job in module 04 is to ask: **do the specific variants our ASE analysis fingerprints
also show up as fine-mapped regulatory variants in an independent dataset (GTEx)?** If yes,
it corroborates that a real cis variant — not a technical artifact — underlies the ASE
signal, and it hands the causal variant to the next step (colocalization with Alzheimer's/
dementia GWAS, which tests whether the *same* variant that controls expression also controls
disease risk). That GWAS colocalization is the piece that could lift the paper from Nature
Aging to Nature Neuroscience, and your module is the bridge to it.

So the chain is:

```
ASE lead variant  →  is it a GTEx fine-mapped eQTL/sQTL variant?  (YOUR module 04)
                  →  does that GTEx signal colocalize with ADRD GWAS?  (next step)
```

---

## 2. Concepts you need (short, with links)

- **eQTL / sQTL** — a variant whose genotype associates with a gene's **expression** (eQTL)
  or its **splicing** (sQTL). GTEx measured these across tissues.
  → GTEx portal docs: https://gtexportal.org/home/documentationPage
- **Fine-mapping & credible sets** — a cis window has many correlated variants (LD), so the
  top-associated one is usually not *the* causal one. Fine-mapping (GTEx uses **SuSiE**)
  returns, per signal, a small **credible set (CS)**: the smallest group of variants that
  contains the causal one with ~95% probability.
  - `cs_id` — which credible set a variant belongs to (a gene can have several).
  - `cs_size` — how many variants are in that set (smaller = better resolved).
  - `pip` — **posterior inclusion probability**, 0–1, this variant's probability of being
    the causal one. A `pip` near 1 with `cs_size` 1 is a cleanly resolved causal variant.
  → SuSiE explainer: https://stephenslab.github.io/susieR/articles/finemapping.html
- **Effect direction** — for eQTL SuSiE, `afc` = **allelic fold change** (log2), signed:
  positive = ALT allele raises expression. (For all-pairs files the analogous field is
  `slope`.) You compare this sign to the ASE effect's sign.
- **Colocalization** — a formal test that two traits (e.g. GTEx expression and ADRD risk)
  share the *same* causal variant, not just nearby ones.
  → `coloc` vignette: https://chr1swallace.github.io/coloc/articles/a02_data.html
- **Allele harmonization / palindromic SNPs** — two datasets may list a variant's ref/alt in
  opposite order, or on opposite strands; A/T and C/G ("palindromic") SNPs are ambiguous.
  You must align alleles before comparing effect signs, or you'll get spurious 50%.
  → Background (TwoSampleMR harmonization): https://mrcieu.github.io/TwoSampleMR/articles/harmonise.html

---

## 3. The data (this is the part the scaffold got wrong)

GTEx v11 lives at `/projects/b1213/resources/public_data/gtex_v11` and ships **two views**
in **different directories**:

**(a) SuSiE fine-mapping / credible sets** — *this is what step 1 needs*
```
GTEx_Analysis_v11_eQTL/{Tissue}.v11.eQTLs.SuSiE_summary.parquet
GTEx_Analysis_v11_sQTL/{Tissue}.v11.sQTLs.SuSiE_summary.parquet
```
- eQTL SuSiE columns: `phenotype_id` (= versioned gene ENSG), `gene_name`, `biotype`,
  `variant_id`, `pip`, `af`, `cs_id`, `cs_size`, `afc`, `afc_se`.
- sQTL SuSiE columns: `phenotype_id` (= `chr:start:end:clu_x:ENSG…`, an intron cluster),
  **`gene_id`** (versioned ENSG — use this for the gene join), `gene_name`, `biotype`,
  `variant_id`, `pip`, `af`, `cs_id`, `cs_size`. (No `afc`; get sQTL direction from the
  all-pairs `slope` if you need it.)
- **Every row is already a credible-set member** (it has a `cs_id`). So "in a credible set"
  is essentially "the variant appears in this file for that gene". Use `pip`/`cs_size` to
  judge *how well resolved*, per the scaffold's "do not use pip>0 alone" note.

**(b) all-pairs (full cis summary stats)** — *for the stronger coloc in step 3 (optional)*
```
GTEx_Analysis_v11_{eQTL,sQTL}_all_associations/{Tissue}.v11.allpairs.chr*.parquet
```
columns `gene_id`, `variant_id`, `tss_distance`, `af`, `ma_samples`, `ma_count`,
`pval_nominal`, `slope`, `slope_se` (one file per chromosome).

**Our three regions map to GTEx tissues as:**
`caudate → Brain_Caudate_basal_ganglia`, `dlpfc → Brain_Frontal_Cortex_BA9`,
`hippocampus → Brain_Hippocampus`. (This mapping is already in your candidate table.)

**Your input from us — the candidate table (already built, do not modify):**
```
ase_analysis/tissue_comparison/12_handoff/_m/ase_coloc_candidates.tsv.gz
```
300 rows (100 lead variants × 3 regions). Key columns: `feature_id`, `gene_id_base`,
`gene_name`, `region`, `gtex_tissue`, `lead_variantID`, **`gtex_variant_id`** (already in
GTEx format, e.g. `chr6_143966081_C_T_b38`), `ase_effect_region` (signed; **positive = the
AFR-ancestry allele's relative expression increases with age**), `ase_peak_window_region`,
`priority_rank`, `cisafd_top_decile`. Column meanings are in
`ase_analysis/tissue_comparison/12_handoff/README.md`.

---

## 4. Environment (important — change this)

The GTEx files are **parquet**, and you'll want the `coloc` R package later. The scaffold's
step scripts activate `rnaseq`, which can read parquet (it has R `arrow`) but does **not**
have `coloc`. Use the **`coloc` env instead** — it has R `arrow`, `data.table`, and `coloc`:

```bash
conda activate /projects/p32505/opt/envs/coloc
```
Change the `conda activate …/rnaseq` line to `…/coloc` in `_h/step_1.sh` and `_h/step_2.sh`.

Read a parquet file in R like this:
```r
library(arrow); library(data.table)
su <- as.data.table(arrow::read_parquet(
  "/projects/b1213/resources/public_data/gtex_v11/GTEx_Analysis_v11_eQTL/Brain_Caudate_basal_ganglia.v11.eQTLs.SuSiE_summary.parquet"))
head(su)
```

Always run scripts **from the `_m/` directory** (project convention): `_h/` holds code,
`_m/` holds outputs, and the SLURM `#SBATCH --output=logs/...` line is relative to where you
submit. So: `cd _m && sbatch ../_h/step_1.sh`.

---

## 5. Step 1 walkthrough — credible-set overlap (`01.lead_variant_credible_set_overlap.R`)

Goal: for each ASE lead variant, is it in a GTEx credible set for the *same gene*, and how
well resolved is it? Fill the scaffold TODOs in this order.

**5.1 Load the candidate table.**
```r
cand <- fread("ase_analysis/tissue_comparison/12_handoff/_m/ase_coloc_candidates.tsv.gz")
```

**5.2 For each region, load the matching GTEx eQTL SuSiE summary** (and, separately, sQTL —
see 5.5). The scaffold's `tissue_map` gives the file stem. Loop over the 3 regions; read the
parquet as in section 4.

**5.3 Join on gene + variant.** Match your `gtex_variant_id` to SuSiE `variant_id`, and your
gene to SuSiE `phenotype_id` (eQTL) — but join on the **base** ENSG, because GTEx's gene
*version* (`.NN`) can differ from ours:
```r
cand[, gene_base := sub("\\..*$", "", feature_id)]
su[,   gene_base := sub("\\..*$", "", phenotype_id)]   # sQTL: use gene_id instead
hit <- merge(cand[region == r], su,
             by.x = c("gene_base", "gtex_variant_id"),
             by.y = c("gene_base", "variant_id"))
```
**Your analytic decision (the TODO):** define `in_credible_set`. Every matched row already
has a `cs_id`, so decide your rule for *calling it real* — e.g. `pip >= 0.1` OR
`cs_size <= 10` — and write down why. Do **not** count `pip > 0` alone (the scaffold warns
against this; a variant can be in a huge, unresolved set with tiny pip).

**5.4 Also record the "gene present but variant absent" case.** A gene can be a GTEx eGene
yet your specific lead variant isn't in its credible set (very common — see the limits
section). Keep those rows with `in_credible_set = FALSE` so your denominator is honest.

**5.5 Do sQTL too.** Repeat 5.2–5.4 with the `_sQTL` SuSiE files (join gene on `gene_id`).
sQTL matches our splicing story and is the more relevant layer — report eQTL and sQTL
separately.

**5.6 Save** `_m/ase_gtex_cs_overlap.tsv.gz` with, per variant: region, tissue, gene,
`gtex_variant_id`, `qtl_type` (eQTL/sQTL), `pip`, `cs_id`, `cs_size`, `afc` (eQTL),
`in_credible_set`, plus the ASE columns (`ase_effect_region`, `priority_rank`).

**Sanity checks before you trust it:** total rows = 300 per qtl_type; number of genes found
in GTEx should be most of them; print how many are `in_credible_set`. (In a quick check ~7/8
genes were present in GTEx but only ~2/8 lead variants were the GTEx lead — so expect a
modest membership rate. That's a real result, not a bug.)

---

## 6. Step 2 walkthrough — allelic direction (`02.allelic_direction_concordance.R`)

Goal: at variants in both, does the ASE direction agree with GTEx's direction? This is where
**allele harmonization** matters.

**6.1 Load** `_m/ase_gtex_cs_overlap.tsv.gz`.

**6.2 Parse alleles** from the id `chr_pos_REF_ALT_b38`:
```r
parts <- tstrsplit(dt$gtex_variant_id, "_")
dt[, `:=`(ref = parts[[3]], alt = parts[[4]])]
```
Since you joined on the *identical* `variant_id` string, ref/alt already match GTEx — so no
flip is needed **as long as you keep the ASE effect defined on the same allele**. Write down
which allele each effect is oriented to:
- GTEx `afc` (or `slope`): positive = **ALT** raises expression.
- ASE `ase_effect_region`: positive = the **AFR-ancestry allele** rises with age. This is an
  *ancestry-haplotype* direction, not an allele-of-record direction — so the honest
  comparison is "does the AFR-haplotype-up direction line up with the ALT-up direction?".
  Document this carefully; it is the subtle part of the whole module.

**6.3 Flag palindromic SNPs** (ref/alt ∈ {A/T, C/G}) and exclude or annotate them — strand
is ambiguous there.

**6.4 Concordance** = `sign(ase_effect) == sign(afc)`. Summarize the rate **overall** and
**within credible-set hits only**, by tissue and qtl_type.

**6.5 Compare to baseline.** Gene-level concordance in `07_gtex_overlap` was ~0.50 (chance).
Above 0.5 among credible-set hits supports a shared cis variant; ~0.5 does **not** invalidate
ASE (GTEx is age-agnostic and mostly European — see limits). Save
`_m/ase_gtex_allelic_concordance.tsv`.

---

## 7. Interpretation & limits (put these in your results text)

- GTEx is **age-agnostic**; our ASE effect is an age × local-ancestry interaction. A shared
  variant can exist even if GTEx's average-effect direction doesn't match ours.
- GTEx is **predominantly European-ancestry**; our signal is about AFR-vs-EUR haplotypes.
- **Membership is annotation, not proof.** The formal claim comes from colocalization
  (step 3 / the next module), not from a lead variant landing in a credible set.

---

## 8. Going further — the stronger analysis (Level 2, optional but valuable)

Credible-set membership (steps 1–2) is the quick version. The main-text-grade version is a
**colocalization** over the cis window, which uses the **all-pairs** files (section 3b) and
the `coloc` package (already in the `coloc` env):

- For each candidate gene, pull all cis variants for that gene from the region's all-pairs
  parquet (filter `gene_id` on the base ENSG), giving `slope`, `slope_se`, `pval_nominal`.
- Run `coloc.abf()` between that GTEx signal and the trait you're testing against. Note:
  ASE itself is a per-gene allelic test, **not** a variant-level scan, so the natural coloc
  is **GTEx eQTL/sQTL × ADRD GWAS** at the ASE-nominated loci — i.e. your module tells the
  bigger colocalization *which loci to run*. Coordinate with the main `colocalization/`
  effort so you're using the same GWAS and the same `coloc` settings.

Don't start Level 2 until steps 1–2 run cleanly.

---

## 9. Getting unstuck — checklist & rules

- [ ] Used the `coloc` env (not `rnaseq`)?
- [ ] Ran from the `_m/` directory?
- [ ] Joined genes on **base** ENSG (stripped `.NN`)?
- [ ] Kept "gene present, variant absent" rows (honest denominator)?
- [ ] Reported eQTL and sQTL separately?
- [ ] Wrote down the allele/direction orientation explicitly?
- **Do not edit** the hand-off table or any `12_handoff/` file — it's an input.
- Keep `_h/` = code, `_m/` = outputs; never hand-edit files in `_m/`.
- When you get an error, read the last line first, then check: does the file path exist
  (`file.exists(...)`)? are the join keys spelled/typed the same? print `head()` and
  `nrow()` after every merge.

**Ask for help early** if you're stuck for more than ~30 min on plumbing — the science is
the point, not fighting file formats. Good next reads: the `coloc` vignettes (linked above)
and `ase_analysis/tissue_comparison/07_gtex_overlap/README.md` (the gene-level version of
this analysis you're extending to variants).
