# Module README completion checklist

After finishing each module, update its `README.md` with these sections.
Copy this template into the module README **Results** area once you have outputs.

---

## Analysis Summary

### Biological Question
[One sentence — what uncertainty does this module address?]

### Summary Answer
[One sentence — what did you find? Use "supports" / "consistent with"; avoid "proves"]

### Inputs
- [ ] List all input files with paths
- [ ] Note sample sizes / row counts

### Sample Inclusion and Exclusion
- [ ] Gene tier definitions used
- [ ] Exclusion counts (missing coords, insufficient variant overlap, etc.)

### Preprocessing
- [ ] Harmonization steps (build, allele coding, variant ID format)
- [ ] cis window definition

### Statistical Model
- [ ] method documented: CS overlap/fine-mapping support by default, optional full coloc only with valid inputs
- [ ] Primary trait and secondary traits tested

### Covariates
- [ ] GWAS metadata documented (effect allele, beta/log(OR), SE, EAF/MAF, N, case fraction)

### Multiple Testing
- [ ] Primary family definition
- [ ] threshold strategy documented (CS/PIP support; PP.H4 thresholds only for valid full-coloc)

### Primary Results
- [ ] Key numbers (n tested, n supported loci, top loci)
- [ ] Table links under `_m/`

### Sensitivity Analyses
- [ ] Which sensitivities were run (if any)

### Replication or Validation
- [ ] Link to orthogonal checks (ASE overlap, MAGMA, etc.)

### Figures and Tables
- [ ] Paths to figures/tables

### Interpretation
- [ ] Cautious tissue-appropriate language
- [ ] Distinguish primary vs exploratory

### Limitations
- [ ] GTEx EUR, age-agnostic, LD reference, etc.

### Reproducibility
- [ ] Script names, SLURM job IDs, conda env, sessionInfo excerpt

### Recommended Manuscript Placement
- [ ] main text / supplement / exploratory only
