# =============================================================================
# run_trimmed.R
# Simulation driver for the density-trimmed standard MTP estimator
# (R/trimmed_mtp.R). Same stdin interface, seeding, data generation, and file
# naming as simulation/run_simulation.R, so every replication sees the SAME dataset
# as the oracle / estimated / positivity arms of the main grid (paired
# comparison). Reads exactly 9 lines from stdin:
#   n, dgp, c_val, q_mod, method, est_method, estimator_type, job_id, CV
# method must be "trimmed"; est_method is ignored (no region is built).
#
# Per replication and trim level t it records the trimmed estimate of the
# contrast, its normal-based CI, coverage of tau^d (the original target) and of
# tau_S(t) (the population trimmed target, computed once per cell by Monte
# Carlo with the true density), the fraction of policy values kept, and the
# unnormalised inside contrast. t = 0 is the standard MTP estimator.
#
# Output: <MTP_RESULTS>/sim_trimmed<sens_tag>/sim_<...>_trimmed_<est>_<estimator>_job<j>.RData
# Env: TRIM_LEVELS (comma separated, default "0,0.01,0.05,0.1,0.2"), B_REPS,
#      RUN_TAG, REP_TIMEOUT_SEC, MC_PRESCHEDULE, N_MC_TRUE, TRUE_TAU_SEED, P_DIM.
# =============================================================================

library(MASS)
library(mvtnorm)
library(dplyr)
library(parallel)

# Run from the repository root (or set MTP_PROJ to it). Results are written
# under MTP_RESULTS (default "results/").
PROJ <- Sys.getenv("MTP_PROJ", ".")
setwd(PROJ)
RESULTS_DIR <- Sys.getenv("MTP_RESULTS", "results")

source("R/simulate_data.R")
source("R/partial_id.R")
source("R/trimmed_mtp.R")

K_FOLDS   <- 5
ALPHA     <- 0.05
PROB_CLIP <- 1e-3
TRIM_LEVELS <- as.numeric(strsplit(Sys.getenv("TRIM_LEVELS", "0,0.01,0.05,0.1,0.2"), ",")[[1]])
stopifnot(all(is.finite(TRIM_LEVELS)), all(TRIM_LEVELS >= 0), all(TRIM_LEVELS < 1))
RUN_TAG <- Sys.getenv("RUN_TAG", "")
if (nzchar(RUN_TAG) && !grepl("^[A-Za-z0-9_.-]+$", RUN_TAG))
  stop("RUN_TAG may contain only letters, numbers, dots, underscores, and hyphens.")
N_MC_TRUE     <- as.integer(Sys.getenv("N_MC_TRUE", "1000000"))
TRUE_TAU_SEED <- as.integer(Sys.getenv("TRUE_TAU_SEED", "271828"))
WHICH_EXPOSE  <- 1
# TRIM_ORACLE=1 replaces the kernel density and its sample quantile with the
# true conditional density and its population quantile, so the trimming set is
# the true (1 - t) highest density region of the observed law. The estimator
# then targets tau_S exactly, which isolates the estimand shift from the
# estimation of the set. Output goes to <MTP_RESULTS>/sim_trimmed<...>_oracleS.
TRIM_ORACLE   <- identical(Sys.getenv("TRIM_ORACLE", "0"), "1")

gi <- file("stdin"); open(gi)
n              <- as.integer(trimws(readLines(gi, n = 1)))
dgp            <- trimws(readLines(gi, n = 1))
c_val          <- as.numeric(trimws(readLines(gi, n = 1)))
q_mod          <- trimws(readLines(gi, n = 1))
method         <- trimws(readLines(gi, n = 1))
est_method     <- trimws(readLines(gi, n = 1))
estimator_type <- trimws(readLines(gi, n = 1))
job_id         <- as.integer(trimws(readLines(gi, n = 1)))
uniform        <- 1
CV             <- as.numeric(trimws(readLines(gi, n = 1)))
close(gi)
if (method != "trimmed") stop("run_trimmed.R only runs method = 'trimmed'.")
stopifnot(estimator_type %in% c("DR", "OR"))

B <- as.integer(Sys.getenv("B_REPS", "500"))

dgp_p <- dgp_params[[dgp]]
if (is.null(dgp_p)) stop(sprintf("Unknown DGP '%s'.", dgp))
Q_fun <- outcome_models[[q_mod]]$fun
if (is.null(Q_fun)) stop(sprintf("Unknown q_mod '%s'.", q_mod))
trunc_lo <- if (!is.null(dgp_p$trunc_lower)) dgp_p$trunc_lower else c(-Inf, -Inf)

cat(sprintf("=== TRIMMED | n=%d | DGP=%s | c=%.2f | Q=%s | estimator=%s | CV=%d | job=%d | B=%d | t=%s | S=%s ===\n",
            n, dgp, c_val, q_mod, estimator_type, CV, job_id, B, paste(TRIM_LEVELS, collapse = ","),
            if (TRIM_ORACLE) "oracle" else "kde"))

# ── Fixed Monte Carlo truths: tau^d and the population trimmed targets ───────
# tau_S(t): threshold the TRUE conditional density of A given X_D at its
# t-quantile under the observed law within each stratum (the population
# analogue of the sample construction), then average the contrast over the
# policy values whose density exceeds it.
compute_true_tau_trimmed <- function(delta, dist, df_t, c_val, Q_fun, trim_levels,
                                     n_mc, seed, which_expose, trunc_lower) {
  set.seed(seed)
  df_mc <- generate_sample(n_mc, delta = delta, dist = dist, df = df_t, trunc_lower = trunc_lower)
  A_obs <- as.matrix(df_mc[, paste0("A", seq_len(P_DIM))])
  A_int <- A_obs
  if (1 %in% which_expose) A_int[, 1] <- c_val * A_int[, 1]
  if (2 %in% which_expose) A_int[, 2] <- c_val * A_int[, 2]
  contr <- Q_fun(A_int, df_mc$X_D) - Q_fun(A_obs, df_mc$X_D)
  dens_obs <- dens_int <- rep(NA_real_, n_mc)
  for (grp in c(0, 1)) {
    ii  <- which(df_mc$X_D == grp)
    Sig <- Sigma_XD[[as.character(grp)]]
    mu  <- mu_A(grp, delta)[1, ]
    dens_obs[ii] <- eval_true_density(A_obs[ii, , drop = FALSE], mu, Sig, dist, df_t, trunc_lower)
    dens_int[ii] <- eval_true_density(A_int[ii, , drop = FALSE], mu, Sig, dist, df_t, trunc_lower)
  }
  out <- data.frame(t = trim_levels, tau_S = NA_real_, p_S = NA_real_,
                    c_t_0 = -Inf, c_t_1 = -Inf)   # population cutoffs per stratum
  for (j in seq_along(trim_levels)) {
    tj <- trim_levels[j]
    S  <- rep(TRUE, n_mc)
    if (tj > 0) for (grp in c(0, 1)) {
      ii <- which(df_mc$X_D == grp)
      c_t <- as.numeric(stats::quantile(dens_obs[ii], probs = tj))
      out[[sprintf("c_t_%d", grp)]][j] <- c_t
      S[ii] <- dens_int[ii] >= c_t
    }
    out$p_S[j]   <- mean(S)
    out$tau_S[j] <- if (any(S)) mean(contr[S]) else NA_real_
  }
  out
}

truth_start <- proc.time()[["elapsed"]]
tau_true_cell <- compute_true_tau(delta = dgp_p$delta, dist = dgp_p$dist, df_t = dgp_p$df,
                                  c_val = c_val, Q_fun = Q_fun, n_mc = N_MC_TRUE,
                                  seed = TRUE_TAU_SEED, which_expose = WHICH_EXPOSE,
                                  trunc_lower = trunc_lo)
truth_trim <- compute_true_tau_trimmed(delta = dgp_p$delta, dist = dgp_p$dist, df_t = dgp_p$df,
                                       c_val = c_val, Q_fun = Q_fun, trim_levels = TRIM_LEVELS,
                                       n_mc = N_MC_TRUE, seed = TRUE_TAU_SEED,
                                       which_expose = WHICH_EXPOSE, trunc_lower = trunc_lo)
cat(sprintf("Truth: tau=%.6f; trimmed targets: %s (%.1f s)\n", tau_true_cell,
            paste(sprintf("t=%g: tau_S=%.6f, p_S=%.3f", truth_trim$t, truth_trim$tau_S, truth_trim$p_S), collapse = "; "),
            proc.time()[["elapsed"]] - truth_start))

Q_oracle_fn <- if (estimator_type == "OR") {
  function(W) Q_fun(W[, seq_len(P_DIM), drop = FALSE], W[, P_DIM + 1])
} else NULL

# Oracle trimming set: the same density and the same population quantile that
# define tau_S above, handed to the estimator in place of the kernel fit.
dens_oracle_fn <- if (TRIM_ORACLE) function(C, lev) {
  grp <- as.integer(lev$X_D)
  eval_true_density(C, mu = mu_A(grp, dgp_p$delta)[1, ],
                    Sig = Sigma_XD[[as.character(grp)]],
                    dist = dgp_p$dist, df_t = dgp_p$df, trunc_lower = trunc_lo)
} else NULL
thr_oracle_fn <- if (TRIM_ORACLE) function(lev, t) {
  j <- match(t, truth_trim$t)
  if (is.na(j)) stop(sprintf("no population cutoff for t = %g", t))
  truth_trim[[sprintf("c_t_%d", as.integer(lev$X_D))]][j]
} else NULL

one_rep <- function(rep_id) {
  rep_timeout <- suppressWarnings(as.numeric(Sys.getenv("REP_TIMEOUT_SEC", "900")))
  # Forked workers only; see the note in simulation/run_simulation.R.
  if (N_CORES > 1L && is.finite(rep_timeout) && rep_timeout > 0)
    setTimeLimit(cpu = rep_timeout, elapsed = rep_timeout, transient = TRUE)
  if (rep_id %% 25 == 1) cat(sprintf("[rep %d] start %s\n", rep_id, format(Sys.time(), "%H:%M:%S")))

  set.seed(rep_id)
  df <- generate_sample(n, delta = dgp_p$delta, dist = dgp_p$dist, df = dgp_p$df, trunc_lower = trunc_lo)
  df <- attach_outcome(df, Q_fun)
  df <- attach_intervention(df, c_val, which_expose = WHICH_EXPOSE)
  p_info <- compute_p_H(df)

  Y  <- df$Y
  A  <- as.matrix(df[, paste0("A", seq_len(P_DIM))])
  Xd <- data.frame(X_D = df$X_D)
  cv <- c_val
  d_fn <- function(a, Xc = NULL, Xd = NULL) {
    a_new <- a
    if (1 %in% WHICH_EXPOSE) a_new[, 1] <- cv * a_new[, 1]
    if (2 %in% WHICH_EXPOSE) a_new[, 2] <- cv * a_new[, 2]
    a_new
  }

  base <- data.frame(rep = rep_id, dgp = dgp, q_mod = q_mod, n = n, c_val = c_val,
                     method = "trimmed", estimator = estimator_type, CV = CV,
                     trim_set = if (TRIM_ORACLE) "oracle" else "kde",
                     tau_true = tau_true_cell, p_H = p_info$overall)
  res <- tryCatch(
    trimmed_mtp(Y = Y, A = A, Xc = NULL, Xd = Xd, d_fun = d_fn,
                trim_levels = TRIM_LEVELS, CV = CV, K = K_FOLDS, alpha = ALPHA,
                method = estimator_type, prob_clip = PROB_CLIP,
                Q_oracle = Q_oracle_fn,
                density_oracle = dens_oracle_fn, threshold_oracle = thr_oracle_fn,
                verbose = FALSE),
    error = function(e) e)
  if (inherits(res, "error")) {
    message(sprintf("  rep %d TRIMMED ERROR: %s", rep_id, conditionMessage(e <- res)))
    return(cbind(base, data.frame(t = TRIM_LEVELS, tau_S_true = truth_trim$tau_S, p_S_true = truth_trim$p_S,
                                  p_S = NA_real_, prop_obs_trimmed = NA_real_, est = NA_real_, se = NA_real_,
                                  ci_l = NA_real_, ci_u = NA_real_, covered_tau = NA, covered_tauS = NA,
                                  est_in = NA_real_, se_in = NA_real_, max_r_in = NA_real_,
                                  error = TRUE, error_message = conditionMessage(res))))
  }
  tb <- res$table
  cbind(base, data.frame(
    t = tb$t, tau_S_true = truth_trim$tau_S, p_S_true = truth_trim$p_S,
    p_S = tb$p_S, prop_obs_trimmed = tb$prop_obs_trimmed,
    est = tb$est, se = tb$se, ci_l = tb$ci_l, ci_u = tb$ci_u,
    covered_tau  = as.integer(tb$ci_l <= tau_true_cell & tau_true_cell <= tb$ci_u),
    covered_tauS = as.integer(tb$ci_l <= truth_trim$tau_S & truth_trim$tau_S <= tb$ci_u),
    est_in = tb$est_in, se_in = tb$se_in,
    max_r_in = max(res$r_in, na.rm = TRUE),
    error = FALSE, error_message = NA_character_))
}

N_CORES <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "48")))
if (is.na(N_CORES) || N_CORES < 1) N_CORES <- 1L
N_CORES <- min(N_CORES, B)
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1")
suppressWarnings(try(data.table::setDTthreads(1), silent = TRUE))
suppressWarnings(try(RhpcBLASctl::blas_set_num_threads(1), silent = TRUE))
suppressWarnings(try(RhpcBLASctl::omp_set_num_threads(1), silent = TRUE))
MC_PRESCHEDULE <- identical(Sys.getenv("MC_PRESCHEDULE", "1"), "1")
cat(sprintf("Parallel: %d reps over %d cores\n", B, N_CORES))

run_start <- proc.time()[["elapsed"]]
res_list <- mclapply(seq_len(B), function(b) one_rep((job_id - 1) * B + b),
                     mc.cores = N_CORES, mc.preschedule = MC_PRESCHEDULE)
crashed <- vapply(res_list, function(x) inherits(x, "try-error"), logical(1))
if (any(crashed)) {
  cat(sprintf("WARNING: %d/%d reps crashed in workers\n", sum(crashed), B))
  res_list <- res_list[!crashed]
}
results <- bind_rows(res_list)
cat(sprintf("Done. %d rows | error rate: %.1f%% | elapsed: %.1f min\n",
            nrow(results), 100 * mean(results$error), (proc.time()[["elapsed"]] - run_start) / 60))

filename <- sprintf("sim_%s_%s_n%d_c%.2f_CV%d_unif%d_trimmed_%s_%s_job%d.RData",
                    dgp, q_mod, n, c_val, CV, uniform, est_method, estimator_type, job_id)
sens_tag <- paste0(if (B != 500L) sprintf("_B%d", B) else "",
                   if (P_DIM != 2L) sprintf("_p%d", P_DIM) else "",
                   if (nzchar(RUN_TAG)) sprintf("_%s", RUN_TAG) else "",
                   if (TRIM_ORACLE) "_oracleS" else "")
out_dir <- file.path(RESULTS_DIR, paste0("sim_trimmed", sens_tag))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
run_metadata <- list(trim_levels = TRIM_LEVELS, trim_oracle = TRIM_ORACLE,
                     true_tau = tau_true_cell, truth_trimmed = truth_trim,
                     true_tau_n_mc = N_MC_TRUE, true_tau_seed = TRUE_TAU_SEED, p_dim = P_DIM,
                     run_tag = RUN_TAG, prob_clip = PROB_CLIP, k_folds = K_FOLDS)
save(results, run_metadata, file = file.path(out_dir, filename))
cat(sprintf("Saved: %s\n", file.path(out_dir, filename)))
