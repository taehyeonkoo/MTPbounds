#!/usr/bin/env bash
#SBATCH --partition=cpu
#SBATCH --job-name=mtp_app_final
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=12:00:00
#SBATCH --no-requeue
#SBATCH --array=0-41%2
#SBATCH --output=out/app_final.%A.%a.out
#SBATCH --error=out/app_final.%A.%a.err
set -euo pipefail
umask 077
cd "${MTP_PROJ:-${SLURM_SUBMIT_DIR:-.}}"
module_name=${MTP_R_MODULE-R/4.2.1}
if [[ -n "$module_name" ]]; then module load "$module_name"; fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
: "${CHAM_DATA:?Set CHAM_DATA to the approved aligned input}"
: "${CHAM_ARM:?Set CHAM_ARM to main_Hull, visit5_Hull, main_HDR, or crossfit_Hull}"
: "${CHAM_RESULTS:?Set CHAM_RESULTS to a new private output directory}"
Rscript --vanilla application/run_publication.R "$CHAM_DATA" "$CHAM_RESULTS" \
  "$CHAM_ARM" "${SLURM_ARRAY_TASK_ID:?Run as an array task}"
