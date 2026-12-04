#!/bin/bash
#SBATCH --account=b1042
#SBATCH --partition=genomics
#SBATCH --job-name=coloc_01_1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16gb
#SBATCH --output=logs/step_1.%j.log
#SBATCH --time=01:00:00
set -euo pipefail
module purge
source /projects/p32505/opt/miniforge3/etc/profile.d/conda.sh
conda activate /projects/p32505/opt/envs/rnaseq
mkdir -p logs
Rscript ../_h/01.build_gene_tiers.R
Rscript ../_h/02.background_match.R
conda deactivate
