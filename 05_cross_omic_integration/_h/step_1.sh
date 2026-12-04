#!/bin/bash
#SBATCH --account=p32505
#SBATCH --partition=short
#SBATCH --job-name=coloc_05
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8gb
#SBATCH --output=logs/step_1.%j.log
#SBATCH --time=01:00:00
set -euo pipefail
module purge
source /projects/p32505/opt/miniforge3/etc/profile.d/conda.sh
conda activate /projects/p32505/opt/envs/rnaseq
mkdir -p logs
Rscript ../_h/01.merge_coloc_with_upstream.R
Rscript ../_h/02.coloc_enrichment.R
conda deactivate
