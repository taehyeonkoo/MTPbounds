# MTPbounds

R Code for **[Causal Effects of Modified Treatment Policies under Positivity
Violations: Partial Identification and Inference (Koo, Stuart, Rudolph, and
Miles)](https://arxiv.org/abs/2608.23971)**. The repository contains the estimator library, the simulation study,
and the CHAMACOS data-application pipeline.

## Reproducing the manuscript

Start with [publication/README.md](publication/README.md). It distinguishes
recreating the current figures from rerunning the Monte Carlo experiments,
records the validation scope, and gives the final application commands.

```sh
# No study data or model fitting: main Figure 2 and six simulation panels.
Rscript --vanilla simulation/publication_figures.R
```

**Try the application without study data.** Run `Rscript --vanilla tests/test_synthetic_application.R`
for a quick input check with base R. For a complete example with the
[estimation packages](#requirements), generate an artificial aligned input
and run the same estimator as in the paper:

```sh
Rscript --vanilla application/generate_synthetic.R results/synthetic/input_synthetic.rds
Rscript --vanilla application/run_publication.R \
  results/synthetic/input_synthetic.rds results/synthetic/tasks main_Hull 37
Rscript --vanilla tests/test_synthetic_application.R \
  results/synthetic/input_synthetic.rds results/synthetic/tasks/main_Hull/task_037.rds
```

This runs a 16% reduction in neonicotinoids, **not** a replication of the
study estimates. See [synthetic data and checks](publication/README.md#synthetic-application)
for the design, other analyses and a quick test without fitting.

Reproducing the reported application results requires authorized access
to the aligned study data. No CHAMACOS records, summaries, fitted objects
or figures are distributed. The example input is generated locally.

## Layout

```
R/                      Estimator library
  partial_id.R          reg_proj_PI(): bounds, influence-function estimators,
                        multiplier-bootstrap confidence intervals
  region_projection.R   Region geometry: convex hulls, smoothed membership,
                        metric and interior-displaced projections
  density_ratio.R       Density-ratio estimation (classification-based)
  classifier_guard.R    Validated classifier selection and diagnostics
  trimmed_mtp.R         Density-trimmed standard MTP estimator (comparator)
  kde.R                 Kernel density utilities (HDR regions)
  simulate_data.R       Simulation DGPs, outcome models, Monte Carlo truth
simulation/
  run_simulation.R      One simulation cell (reads 9 stdin lines; see header)
  run_trimmed.R         One trimming-comparator cell (same 9 stdin lines)
  update_publication_summary.R  Checks and aggregates DGP3 reruns
  publication_figures.R Current manuscript panels from scalar summaries
  true_overlap_hdr.R    True-density HDR contour figure (hdr_DGP2.pdf)
application/
  chamacos_supplement_figures.R  Exposure correlations and hull diagnostics
  publication_helpers.R  Analysis samples, fit settings and diagnostics
  generate_synthetic.R  Standalone artificial input generator (no file inputs)
  run_publication.R     Final four-arm application task runner
  summarize_publication.R  Checks grids and exports private summaries
  publication_figures.R Current application panels from private summaries
publication/            Synthetic summaries, provenance, instructions
slurm/                  SLURM array scripts, input generator, input grids
tests/
  Test scripts for geometry, estimators, classifiers and application inputs
```

Run all commands from the repository root. Keep application inputs and
outputs separate from the code and from the synthetic example.

## Requirements

R (>= 4.2) with: `MASS`, `mvtnorm`, `dplyr`, `tibble`, `tidyr`, `geometry`,
`quadprog`, `ks`, `ggplot2`, `patchwork`, `scales`, `ggcorrplot`, and the
learner stack `mlr3`, `mlr3learners`, `mlr3superlearner`, `mlr3pipelines`,
`mlr3extralearners`, `mlr3measures`, `earth`, `mgcv`, `glmnet`, `dbarts`,
`lgr`, `R6` and `data.table`. See the [validated server versions](publication/validated_server_packages.tsv).
SLURM is optional for individual runs; adjust module names for your cluster.

## Simulation study

Each array task runs one design cell (one `sim_*.RData` file, 500
replications). Generate the per-task input files, then submit:

```sh
mkdir -p out
python3 slurm/input-gen.py slurm/inputs/sim_main/input
sbatch slurm/run_sim_exact              # main grid, 768 cells
python3 slurm/input-gen.py slurm/inputs/sim_trimmed/input
sbatch slurm/run_sim_trimmed            # trimming comparator, 48 cells
```

A single cell also runs without SLURM (about 1.5 min serial for an OR cell,
hours for a DR cell):

```sh
B_REPS=20 Rscript --vanilla -e 'source("simulation/run_simulation.R")' \
  < slurm/inputs/sim_main/input.0      # smoke test; _B20 output suffix
```

`CERTIFY_GEOMETRY=1` rejects uncertified geometry. The final driver saves
failures for diagnosis and exits with an error; a saved file alone is not
evidence of success. Check completeness, failure flags, and diagnostics.
The final DGP3 array and strict summary checker are documented in
`publication/README.md`.

To generate the population overlap illustration, run
`Rscript --vanilla simulation/true_overlap_hdr.R`.

## Data availability

The CHAMACOS data are available from the study investigators upon request
and under an approved data use agreement. No CHAMACOS data, and no file
derived from them, may be committed to this repository. The `.gitignore`
excludes common data/output paths but is not an anonymization or access
control mechanism. Inspect staged files before every commit. Keep private
inputs and outputs outside the repository or in its ignored directories.
