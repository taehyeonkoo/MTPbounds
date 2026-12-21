# MTPbounds

R code for [Causal Effects of Modified Treatment Policies under Positivity Violations:
Partial Identification and Inference](https://arxiv.org/abs/2608.23971)
by Taehyeon Koo, Elizabeth A. Stuart, Kara E. Rudolph and Caleb H. Miles.

The main function, [`reg_proj_PI()`](R/partial_id.R), estimates bounds on
the policy mean and its contrast with the observed mean.

Run the commands below from the repository root with R 4.2 or later.
See the [replication notes](publication/README.md) for package versions,
simulation settings and the full analysis.

## Simulations

To reproduce Figure 2 and the supplementary coverage and interval width
plots from the saved simulation results, run:

```sh
Rscript --vanilla simulation/publication_figures.R
```

The plots are saved in `figures/publication/`.

## CHAMACOS analysis

The CHAMACOS data are available from the study investigators upon request
and under an approved data use agreement. They are not included here.

The example below uses [synthetic data](publication/README.md#synthetic-application)
to run the analysis for a 16% reduction in neonicotinoid exposure (task 37).
It uses the same estimators as Section 7 but does not reproduce the cohort estimates.

```sh
Rscript --vanilla application/generate_synthetic.R results/synthetic/input_synthetic.rds
Rscript --vanilla application/run_publication.R \
  results/synthetic/input_synthetic.rds results/synthetic/tasks main_Hull 37
Rscript --vanilla tests/test_synthetic_application.R \
  results/synthetic/input_synthetic.rds results/synthetic/tasks/main_Hull/task_037.rds
```
