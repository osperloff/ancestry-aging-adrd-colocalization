#!/bin/bash
#SBATCH --account=b1042
#SBATCH --partition=genomics
#SBATCH --job-name=coloc_02_2_tier1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32gb
#SBATCH --output=logs/%x.%A_%a.log
#SBATCH --time=06:00:00
## Usage (from 02_eqtl_gwas_coloc_new/_m):
##  bash ../_h/step_2_tier1.sh
## Script counts the lines in tier1_list.txt and submits itself as an array of that size.

set -euo pipefail

CLASS=tier1
GENE_LIST=../../01_gene_prioritization/_m/tier1_list.txt

# Not inside a SLURM job yet: count the genes, submit this script as an array, and stop.
if [[ -z "${SLURM_JOB_ID:-}" ]]; then
    N_GENES=$(wc -l < "$GENE_LIST")
    echo "Submitting ${N_GENES} array tasks for class ${CLASS} from ${GENE_LIST}"
    sbatch --array=1-${N_GENES}%25 "$0"
    exit 0
fi

module purge
source /projects/p32505/opt/miniforge3/etc/profile.d/conda.sh
conda activate /projects/p32505/opt/envs/rnaseq

LINE=${SLURM_ARRAY_TASK_ID}
GENE=$(sed -n "${LINE}p" "$GENE_LIST")

if [[ -z "$GENE" ]]; then
    echo "No gene found at line ${LINE} of ${GENE_LIST}" >&2
    exit 1
fi

echo "Class ${CLASS} | task ${SLURM_ARRAY_TASK_ID} | line ${LINE} -> gene: ${GENE}"

Rscript ../_h/02.prep_coloc_abf.R "$GENE" "$CLASS"

conda deactivate