#!/bin/bash
#SBATCH --account=p32505
#SBATCH --partition=short
#SBATCH --job-name=coloc_00_2
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16gb
#SBATCH --output=logs/step_2.%j.log
#SBATCH --time=01:00:00
set -euo pipefail
module purge
source /projects/p32505/opt/miniforge3/etc/profile.d/conda.sh
conda activate /projects/p32505/opt/envs/rnaseq
mkdir -p logs
Rscript ../_h/02.extract_sqtl_groups.R
conda deactivate

