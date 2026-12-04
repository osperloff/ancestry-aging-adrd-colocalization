#!/bin/bash
#SBATCH --account=b1042
#SBATCH --partition=genomics
#SBATCH --job-name=coloc_02_3_background
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8gb
#SBATCH --output=logs/%x.%A_%a.log
#SBATCH --time=01:00:00
## Usage (from colocalization/02_eqtl_gwas_coloc/_m):
##   bash ../_h/step_3_background.sh
## The script counts the lines in background_list.txt and submits itself as an array of that size.
## Run only after the prep array for this class has completed. To queue it behind a running prep array:
##   bash ../_h/step_3_background.sh --dependency=afterok:<prep job ID>

set -euo pipefail

CLASS=background
GENE_LIST=../../01_gene_prioritization/_m/background_list.txt

if [[ ! -f "$GENE_LIST" ]]; then
    echo "Gene list not found: ${GENE_LIST}" >&2
    echo "Run this script from colocalization/02_eqtl_gwas_coloc/_m." >&2
    exit 1
fi

# Not inside a SLURM job yet: count the genes, submit this script as an array, and stop.
if [[ -z "${SLURM_JOB_ID:-}" ]]; then
    N_GENES=$(wc -l < "$GENE_LIST")
    echo "Submitting ${N_GENES} array tasks for class ${CLASS} from ${GENE_LIST}"
    sbatch --array=1-${N_GENES}%25 "$@" "$0"
    exit 0
fi

if [[ -z "${SLURM_ARRAY_TASK_ID:-}" ]]; then
    echo "This script was submitted without an array. Run it with 'bash', not 'sbatch'." >&2
    exit 1
fi

module purge
source /projects/p32505/opt/miniforge3/etc/profile.d/conda.sh
conda activate /projects/p32505/opt/envs/coloc

LINE=${SLURM_ARRAY_TASK_ID}
GENE=$(sed -n "${LINE}p" "$GENE_LIST")

if [[ -z "$GENE" ]]; then
    echo "No gene found at line ${LINE} of ${GENE_LIST}" >&2
    exit 1
fi

echo "Class ${CLASS} | task ${SLURM_ARRAY_TASK_ID} | line ${LINE} -> gene: ${GENE}"

Rscript ../_h/03.run_coloc_abf.R "$GENE" "$CLASS"

conda deactivate