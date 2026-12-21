# Replication notes

Run the commands from the repository root and use a new output directory
for each run. Keep CHAMACOS data and all files derived from them outside
the repository. Do not commit them.

We used R 4.2.1 for estimation. The [package list](validated_server_packages.tsv)
records the versions used on the server. The plotting scripts also use
`ggplot2`, `patchwork`, `scales` and `ggcorrplot`.

## Simulation figures without refitting

```sh
Rscript --vanilla simulation/publication_figures.R publication figures/publication
```

This produces `sim_cov_width_trim_Hull_CV1_c0.7.pdf` (main Figure 2) and six
coverage/width panels for HDR/CV1, Hull/CV0, and HDR/CV0. HDR denotes the
trimmed-hull construction. `simulation_summary.tsv` and `trimming_summary.tsv`
contain synthetic simulation aggregates, not study data. Each row summarizes
500 successful repetitions. Rendering does not rerun the experiments or
establish new coverage results.

## Validation scope and provenance

- `R/classifier_guard.R` matches the frozen server implementation,
  `guarded_discrete_logloss_trial_20261102`.
- All 64 DGP3 Proposal cells were rerun with 500 repetitions each (32,000
  total). These replace the corresponding publication rows. Other methods
  and DGP1/DGP2 retain their previously verified results; `source_run`
  records the distinction. They were not all rerun with the final classifier.
  A fresh full-grid rerun may differ from the retained publication rows.
- The full-sample application rerun passed 126 tasks (504 Proposal and 126
  Naive MTP fits). The cross-fitted rerun passed 42 tasks (168 Proposal and
  42 Naive MTP fits). These are completed server runs, not public result files.
- `validated_server_packages.tsv` records the R/package versions. Match
  that environment for numerical replication. Versions, numerical libraries,
  and platforms can affect exact reproducibility.

The classifier uses grouped CV so paired rows from the same source observation
stay together. For CV log-loss only, the observed-class probability is clipped
to `[1e-15, 1-1e-15]`. Finite boundary predictions receive a finite penalty;
invalid predictions and explicit nonconvergence still reject a candidate.
The valid candidate with the smallest CV risk is selected, and failures are
recorded. If all candidates fail, estimation stops instead of silently setting
the outside correction to zero. Held-out cross-fitting rows do not select
the learner.

This CV-scoring safeguard is separate from the estimator's existing
`prob_clip = 1e-3`. The fewer-than-five outside-row skip rule is unchanged and
recorded. Neither rule is a theoretical coverage guarantee. Outward smoothing
and full-sample fitting remain empirical implementation choices. The
cross-fitted application estimates its metric within training folds and is
not asserted to satisfy every fixed-metric condition of the corollary.

## Running the simulations

The main grid contains 768 settings and the trimming comparison contains 48.
Each Slurm task runs 500 replications for one setting. Adjust the R module
in the batch scripts for your cluster.

```sh
mkdir -p out
python3 slurm/input-gen.py slurm/inputs/sim_main/input
sbatch slurm/run_sim_exact
python3 slurm/input-gen.py slurm/inputs/sim_trimmed/input
sbatch slurm/run_sim_trimmed
```

After generating the main inputs, you can run one setting locally with
20 replications:

```sh
B_REPS=20 Rscript --vanilla -e 'source("simulation/run_simulation.R")' \
  < slurm/inputs/sim_main/input.0
```

Check the failure flags before using the results. The script saves
diagnostics even when it exits with an error. Set `CERTIFY_GEOMETRY=1`
to reject uncertified geometry.

Run `Rscript --vanilla simulation/true_overlap_hdr.R` for the population
overlap illustration.

## Rerun the validated DGP3 grid

The array uses `dgp3_grid.tsv`. Each task requests 48 CPUs/96 GB; at most two
run concurrently by default. Adjust resources and `MTP_R_MODULE` for your
approved cluster environment.

```sh
mkdir -p out
sbatch slurm/run_dgp3_publication.sh
```

Each submission uses a separate results directory. After all tasks finish,
check and aggregate the printed directory:

```sh
Rscript --vanilla simulation/update_publication_summary.R \
  results/publication_JOB_ID results/new_publication_summary
Rscript --vanilla simulation/publication_figures.R \
  results/new_publication_summary figures/new_publication
```

The checker requires all 64 cells and 500 valid repetitions per cell. It
updates only DGP3 Proposal rows; the other publication rows remain archived
values. Full-grid drivers are available in `slurm/` for broader reruns but
are not automatically mixed into this publication summary.

## Synthetic application

The example in the [repository README](../README.md) generates data from
a fixed seed (73041) using base R. It reads no study data and does not
resample participants. Every ID starts with `SYNTHETIC-`. The file is a
stand-in for the **aligned** input, not a reconstruction of raw study visits.
The generator refuses to overwrite a file. Choose a new output path for
each run and keep synthetic results separate from study results.

The example follows the aggregate counts in Section 7 and Supplement D.1.
It draws seven correlated exposures from a mixture of lognormal distributions,
uses four earlier-period vectors in place of missing third-period values and
caps each exposure at its 95th percentile across 303 rows. Of the 259 eligible rows,
39 have a positive third-period outcome. The runner uses the period-5
outcome for 230 rows, period 4 for nine and period 3 for twenty. The
covariate distributions, exposure scales, outcome mechanism and reasons
for excluding the other 44 rows are illustrative.

The two shared factors and a low-exposure component approximate the
reported exposure correlations (Figure S10) and inside proportions for
the joint and neonicotinoid-only policies at 1%, 5%, 10% and 20% reductions
(Table S4). Calibration uses only the manuscript's aggregate targets and the
fixed example seed. It does not target health effects or confidence
intervals. Synthetic results are not estimates for the cohort.

For a quick check of input generation and selection in all four arms, no
model fitting is required:

```sh
Rscript --vanilla tests/test_synthetic_application.R
```

For numerical checks, the README runs one complete task (four Proposal
fits plus Naive MTP) with the publication settings. This may take several
minutes. The last command validates the input fingerprint, diagnostics,
confidence intervals, and bound centres and widths across L. Use task 16
for a joint 16% reduction, or substitute any arm and task below. A full
grid is substantially more expensive (168 tasks for all four arms). To
run it, use the array and summary commands below with separate paths:

```sh
export CHAM_DATA="$PWD/results/synthetic/input_synthetic.rds"
export CHAM_RESULTS="$PWD/results/synthetic/full_grid"
```

The summary script requires 42 complete tasks per requested arm. The plot
script uses the study filenames even for artificial data. Use a separate
synthetic output directory for each step; never report these plots as
CHAMACOS results.

For the legacy exposure-correlation plot and hull diagnostics alone, set
`CHAM_DIR` to an unused synthetic path so Part A skips earlier fitted
objects. Part C compares the outward expansion with the **raw** hull
(rho = 0), not an inward-smoothed hull. It uses the same vertex projection
and dual facet norms as the publication estimator.

```sh
CHAM_DATA=results/synthetic/input_synthetic.rds \
  CHAM_DIR=results/synthetic/no_legacy_results PLOT_DIR=results/synthetic/diagnostics \
  Rscript --vanilla application/chamacos_supplement_figures.R
```

## Restricted application reproduction

Use an approved environment and the study's already preprocessed
`longitudinal_data_aligned.rds`. The code does not reconstruct wave alignment
from raw records. Period indices are participant-relative, and the input
already incorporates preprocessing. `visit5_Hull` is a historical code label
for the 230-person processed-period-5 subset, not an MC1-only analysis.

| Arm | Participants | Region | Cross-fitting |
| --- | ---: | --- | --- |
| `main_Hull` | 259 | Outward-smoothed hull | No |
| `visit5_Hull` | 230 | Outward-smoothed hull | No |
| `main_HDR` | 259 | Outward-smoothed trimmed hull | No |
| `crossfit_Hull` | 259 | Outward-smoothed hull | 5 folds |

The runner preserves the validated settings: two policies (all seven exposures
or neonicotinoids only), reductions 0--20%, `L = 0, 0.15, 0.3, 0.6`,
`rho = 0.05`, five displacement levels, 200 Rademacher draws, and 95% CIs.
Each fit starts with seed 5. Outcome learners are earth, GLM, GAM, and GLM
with two-way interactions; classifiers are cross-validated glmnet and BART.
The metric uses inverse variances in the fitting sample (training folds for
CV1). Internal learner CV is distinct from estimator cross-fitting.

One task has four Proposal fits and one Naive MTP fit. IDs 0--20 are joint
reductions 0--20%; IDs 21--41 are neonicotinoid reductions 0--20%:

```sh
export CHAM_DATA=/approved/private/longitudinal_data_aligned.rds
export CHAM_RESULTS=/approved/private/new_application_results
Rscript --vanilla application/run_publication.R \
  "$CHAM_DATA" "$CHAM_RESULTS" main_Hull 16
```

For arrays, submit each arm once (all four share `CHAM_RESULTS`):

```sh
mkdir -p out
CHAM_ARM=main_Hull sbatch slurm/run_application_publication.sh
CHAM_ARM=visit5_Hull sbatch slurm/run_application_publication.sh
CHAM_ARM=main_HDR sbatch slurm/run_application_publication.sh
CHAM_ARM=crossfit_Hull sbatch slurm/run_application_publication.sh
```

After all requested arms finish:

```sh
Rscript --vanilla application/summarize_publication.R \
  "$CHAM_RESULTS" /approved/private/new_summary \
  main_Hull visit5_Hull main_HDR crossfit_Hull
Rscript --vanilla application/publication_figures.R \
  /approved/private/new_summary/application_results_updated.csv \
  /approved/private/new_summary/comparison.csv /approved/private/new_figures
```

The four PDFs include main Figure 3 (`CHAMACOS_Lsens_grp.pdf`) and three
additional application panels. All application inputs and outputs remain
restricted, including observation-level diagnostics, aggregate CSVs, fitted
objects, and figures. Do not commit them.

## Local checks

```sh
Rscript --vanilla tests/test_classifier_guard.R
Rscript --vanilla tests/test_estimating_equations.R
Rscript --vanilla tests/test_pipeline_failures.R
Rscript --vanilla tests/test_geometry.R
Rscript --vanilla tests/test_publication_inputs.R
Rscript --vanilla tests/test_synthetic_application.R
```

These test implementation behavior, not coverage. The publication plot
scripts were also checked against current manuscript PDFs: all seven
simulation and four application figures matched pixel-for-pixel at 100 dpi.
Restricted input equivalence and selected estimator regression checks are
performed locally; their participant-level inputs are never committed.
