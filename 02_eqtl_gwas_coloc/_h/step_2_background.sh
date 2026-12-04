#!/bin/bash
#SBATCH --account=b1042
#SBATCH --partition=genomics
#SBATCH --job-name=coloc_02_2_background
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32gb
#SBATCH --output=logs/%x.%A_%a.log
#SBATCH --time=06:00:00
## Usage (from 02_eqtl_gwas_coloc_new/_m). The array size is taken from the gene list, not hard-coded:
##   GENE_LIST=colocalization/01_gene_prioritization/_m/background_list.txt
##   sbatch --array=1-$(wc -l < "$GENE_LIST")%25 ../_h/step_2_background.sh
## If the gene count exceeds MaxArraySize, submit in chunks with an offset, e.g.:
##   sbatch --array=1-1000%25 ../_h/step_2_background.sh 1000   # lines 1001-2000

set -euo pipefail
CLASS=background
GENE_LIST=../../01_gene_prioritization/_m/background_list.txt

if [[ -z "${SLURM_JOB_ID:-}" ]]; then
N_GENES=$(wc -l < "$GENE_LIST")
echo "Submitting ${N_GENES} array tasks for class ${CLASS} from ${GENE_LIST}"
sbatch --array=1-${N_GENES}%25 "$0" "$@"
exit 0
fi

module purge
source /projects/p32505/opt/miniforge3/etc/profile.d/conda.sh
conda activate /projects/p32505/opt/envs/rnaseq

OFFSET=${1:-0}
LINE=$(( SLURM_ARRAY_TASK_ID + OFFSET ))
GENE=$(sed -n "${LINE}p" "$GENE_LIST")

if [[ -z "$GENE" ]]; then
    echo "No gene found at line ${LINE} of ${GENE_LIST}" >&2
    exit 1
fi

echo "Class ${CLASS} | task ${SLURM_ARRAY_TASK_ID} | line ${LINE} -> gene: ${GENE}"

Rscript ../_h/02.prep_coloc_abf.R "$GENE" "$CLASS"

conda deactivate