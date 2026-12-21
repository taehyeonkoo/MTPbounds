#!/usr/bin/env bash
#SBATCH --partition=cpu
#SBATCH --job-name=mtp_dgp3_final
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=48
#SBATCH --mem=96G
#SBATCH --time=24:00:00
#SBATCH --no-requeue
#SBATCH --array=0-63%2
#SBATCH --output=out/dgp3_final.%A.%a.out
#SBATCH --error=out/dgp3_final.%A.%a.err
set -euo pipefail
cd "${MTP_PROJ:-${SLURM_SUBMIT_DIR:-.}}"
id=${SLURM_ARRAY_TASK_ID:?Run as an array task}
module_name=${MTP_R_MODULE-R/4.2.1}
if [[ -n "$module_name" ]]; then module load "$module_name"; fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export GEOM=exact CERTIFY_GEOMETRY=1 MC_PRESCHEDULE=0 P_DIM=2
export SMOOTH_DIR=outward SPLIT_FRAC=0 RHO=0.05 Q_LIP=0.99 HDR_ALPHA=0.01
export EPS_MIN_FRAC=0.002 L_SCALE=1 J_EPS=5 B_REPS=500
export N_MC_TRUE=1000000 TRUE_TAU_SEED=271828 REP_TIMEOUT_SEC=3600 MTP_REP_IDS=''
export RUN_TAG=${RUN_TAG:-publication_${SLURM_ARRAY_JOB_ID}}
export MTP_RESULTS=${MTP_RESULTS:-results/$RUN_TAG}
mkdir -p "$MTP_RESULTS/status"
lock="$MTP_RESULTS/status/task_$id"
mkdir "$lock" || { echo "Already attempted: inspect $lock" >&2; exit 1; }
line=$(awk -F '\t' -v id="$id" 'NR>1 && $1==id {print}' publication/dgp3_grid.tsv)
[[ -n "$line" ]] || { echo "Invalid task" >&2; exit 1; }
IFS=$'\t' read -r task n dgp c q method region estimator job cv rep_ids reps <<< "$line"
for test in test_classifier_guard.R test_pipeline_failures.R test_estimating_equations.R; do
  Rscript --vanilla "tests/$test"
done
printf '%s\n' "$n" "$dgp" "$c" "$q" "$method" "$region" "$estimator" "$job" "$cv" |
  Rscript --vanilla -e 'source("simulation/run_simulation.R")'
touch "$lock/PASS"
