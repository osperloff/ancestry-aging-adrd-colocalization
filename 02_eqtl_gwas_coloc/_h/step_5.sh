#!/bin/bash
#SBATCH --account=b1042
#SBATCH --partition=genomics
#SBATCH --job-name=coloc_02_5
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8gb
#SBATCH --output=logs/step_5.%j.log
#SBATCH --time=00:30:00
## Usage (from 02_eqtl_gwas_coloc/_m):
##  sbatch ../_h/step_5.sh

set -euo pipefail
module purge
source /projects/p32505/opt/miniforge3/etc/profile.d/conda.sh
conda activate /projects/p32505/opt/envs/rnaseq

Rscript ../_h/05.summarize_results.R

conda deactivate