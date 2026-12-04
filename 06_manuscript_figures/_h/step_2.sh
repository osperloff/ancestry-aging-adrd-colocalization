#!/bin/bash
#SBATCH --account=p32505
#SBATCH --partition=short
#SBATCH --job-name=coloc_06_6
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8gb
#SBATCH --output=logs/step_4.%j.log
#SBATCH --time=01:00:00
set -euo pipefail
module purge
source /projects/p32505/opt/miniforge3/etc/profile.d/conda.sh
conda activate /projects/p32505/opt/envs/rnaseq
mkdir -p logs figures
# Rscript ../_h/04.gwas_manhattan.R
# Rscript ../_h/05.cs_support_overview.R
Rscript ../_h/06.coloc_vs_finemapping.R
conda deactivate
