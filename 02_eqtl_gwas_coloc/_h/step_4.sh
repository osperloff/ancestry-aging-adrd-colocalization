#!/bin/bash
#SBATCH --account=b1042
#SBATCH --partition=genomics
#SBATCH --job-name=coloc_02_4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8gb
#SBATCH --output=logs/step_4.%j.log
#SBATCH --time=00:30:00
## Usage (from 02_eqtl_gwas_coloc/_m):
##  sbatch ../_h/step_4.sh
## Run only after both step 3 arrays have finished.

set -euo pipefail
module purge
source /projects/p32505/opt/miniforge3/etc/profile.d/conda.sh
conda activate /projects/p32505/opt/envs/rnaseq

Rscript ../_h/04.combine_coloc_abf.R tier1
Rscript ../_h/04.combine_coloc_abf.R background

conda deactivate