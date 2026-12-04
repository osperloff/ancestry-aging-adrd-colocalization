# 06_manuscript_figures: Colocalization Figure Panels

**Status:** Student workbook — **run only if Tier-1 coloc hits warrant figures**.

## Biological Question

How should colocalization results be visualized to support the manuscript narrative
without overplotting weak or exploratory loci?

## Prerequisites

- Module 05 complete
- At least one Tier-1 locus with pre-specified CS support or valid PP.H4 ≥ 0.80
  (or mentor approval to show null result)
- Theme: `differential_expression/.../15_manuscript_figures/_h/nn_manuscript_theme.R`

## Recommended panels

| Panel | Content | Analysis tier |
|---|---|---|
| **A** | Regional CS-support/optional PP.H0–H4 panel for 1–3 exemplar loci | Primary (Tier 1) |
| **B** | Enrichment bar: supported loci in Tier 1 vs background | Primary |
| **C** | Optional: sQTL vs eQTL coloc rate among DLPFC PSI genes | Secondary |

## Methods (`_h/`)

| Script | Your task |
|---|---|
| `01.coloc_locus_panel.R` | Locus schematic + PP bar for exemplars from module 02/03 |
| `02.enrichment_summary.R` | Bar/point plot from `coloc_enrichment.tsv` |

## Figure specifications

- Full width: 7.09 in (180 mm); half: 3.46 in (88 mm)
- Minimum font: 6 pt; `base_size = 8`
- Save `.pdf` and `.png` at 300 dpi to `_m/figures/`
- Legend must label **primary vs exploratory** results

## Run

```bash
cd colocalization/06_manuscript_figures/_m
sbatch ../_h/step_1.sh
```

## If no strong coloc hits

Document null result in README; optional supplementary figure showing attempted loci
and enrichment test only. Do not force main-text figure.

## Results

_[Fill after completion]_
Uses standard deviation of max pp.h4 by gene ID base
## Recommended manuscript placement

- Strong exemplar: main Fig 4/5 extension or supplement figure
- Enrichment only: supplement
