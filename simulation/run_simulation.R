# =============================================================================
# run_simulation_server.R
# Simulation study — CHAMACOS-style stdin interface.
#
# Reads (one per line from stdin) — always exactly 9 lines:
#   n              : sample size, e.g. 500
#   dgp            : "DGP1" or "DGP2"
#   c_val          : MTP multiplicative shift, e.g. 0.8
#   q_mod          : outcome model, "Q1" (linear) or "Q2" (nonlinear Scenario II)
#   method         : "oracle", "oracle_Q", "estimated", "positivity", or "hard"
#                    ("oracle_Q" = oracle-L + oracle-Q + estimated-H + DR;
#                     "hard" = estimated-Q + oracle-L + hard projection (eps=0);
#                     returns PI point estimates only, no CI. The oracle-Q
#                     "true PI" benchmark is computed downstream in
#                     view_simulation_results.R for bias-aware CI construction.)
#   est_method     : hull estimation method, "Hull" or "HDR"
#   estimator_type : "DR" or "OR"
#   job_id         : seed-offset for chunked runs. With B=500 use job_id=1 (one
#                    job per setting). To chunk, set B=100 and submit job_id 1..5.
#   CV             : 0 for a full-sample region, 1 for cross-fitting.
#
# Oracle L is looked up automatically from q_mod (true L* per stratum).
# Each result file contains B reps for exactly one cell.
# =============================================================================

library(MASS)
library(mvtnorm)
library(dplyr)
library(parallel)

# Source this driver before forking; run from the repository root.
PROJ <- normalizePath(Sys.getenv("MTP_PROJ", "."), mustWork = TRUE)
SOURCE_DIR <- normalizePath(file.path(PROJ, "R"), mustWork = TRUE)
setwd(PROJ)
RESULTS_DIR <- Sys.getenv("MTP_RESULTS", "results")

source(file.path(SOURCE_DIR, "simulate_data.R"))
source(file.path(SOURCE_DIR, "partial_id.R"))
SOURCE_MD5 <- tools::md5sum(list.files(SOURCE_DIR, pattern = "\\.R$", full.names = TRUE))

dir.create(file.path(PROJ, "results"), showWarnings = FALSE)

# ── Tuning constants ──────────────────────────────────────────────────────────
K_FOLDS      <- 5
J_EPS        <- as.integer(Sys.getenv("J_EPS", "5"))  # eps-grid size; bounds/SE smooth across eps so 5 suffices. Override via env (e.g. J_EPS=10) for the grid-density robustness check.
M_BOOT       <- 200
ALPHA        <- 0.05
RHO          <- as.numeric(Sys.getenv("RHO", "0.05"))       # smoothing radius; override (e.g. RHO=0.025) for the rho-sensitivity runs
EPS_MAX_FRAC <- 0.95    # cap the eps grid at EPS_MAX_FRAC*rho (just below the injectivity boundary eps=rho); see the eps-selection remark in the draft.
Q_LIP        <- as.numeric(Sys.getenv("Q_LIP", "0.99"))     # derivative quantile for the data-driven L-hat; override (e.g. Q_LIP=0.95) for the q-robustness check
HDR_ALPHA    <- as.numeric(Sys.getenv("HDR_ALPHA", "0.01")) # trimmed-hull density-trim fraction t (default = 99% HDR, matching reg_proj_PI); override for the t-sensitivity runs
EPS_MIN_FRAC <- as.numeric(Sys.getenv("EPS_MIN_FRAC", "0.002")) # eps-grid FLOOR as a fraction of rho. eps is a distance, so its floor should scale with the geometry rather than sit at an absolute constant. Default 0.002 reproduces the previous hard-coded 1e-4 exactly at RHO=0.05; use EPS_MIN_FRAC=0.05 for the floor-sensitivity run.
L_SCALE      <- as.numeric(Sys.getenv("L_SCALE", "1"))      # multiplies the ORACLE L before it is passed to the estimator. L_SCALE<1 deliberately undercalibrates the sensitivity parameter (Assumption 3 fails by the shortfall) so coverage can be shown to degrade. Default 1 = no change.
SMOOTH_DIR   <- Sys.getenv("SMOOTH_DIR", "outward")          # {"outward","inward"}. "inward" erodes H by rho before the rho-expansion, so the smoothed region is the opening (H - rho*B) + rho*B, which is CONTAINED IN H. Satisfies Definition 1 at a hard support boundary, where the outward shell does not. Default "outward" = current behaviour.
SPLIT_FRAC   <- as.numeric(Sys.getenv("SPLIT_FRAC", "0"))   # 0 = off (current behaviour). >0 = fraction held out as D0, which builds H and calibrates (L,V) and does nothing else; Algorithm 1 then runs on D1 alone. This is the configuration Corollary 2 covers.
stopifnot(SMOOTH_DIR %in% c("outward", "inward"))
GEOM         <- Sys.getenv("GEOM", "exact")   # "exact" is the paper's metric parallel body; "offset" reproduces legacy facet-offset runs.
stopifnot(GEOM %in% c("offset", "exact"))
stopifnot(SPLIT_FRAC >= 0, SPLIT_FRAC < 1)
CERTIFY_GEOMETRY <- identical(Sys.getenv("CERTIFY_GEOMETRY", "0"), "1")
RUN_TAG <- Sys.getenv("RUN_TAG", "")
if (nzchar(RUN_TAG) && !grepl("^[A-Za-z0-9_.-]+$", RUN_TAG))
  stop("RUN_TAG may contain only letters, numbers, dots, underscores, and hyphens.")

N_MC_TRUE    <- as.integer(Sys.getenv("N_MC_TRUE", "1000000"))
TRUE_TAU_SEED <- as.integer(Sys.getenv("TRUE_TAU_SEED", "271828"))
stopifnot(N_MC_TRUE >= 1000L, is.finite(TRUE_TAU_SEED))
WHICH_EXPOSE <- 1       # Define which component(s) to shift: 1 for A1 only

# ── Read parameters from stdin ────────────────────────────────────────────────
gi <- file("stdin")
open(gi)

n              <- as.integer(trimws(readLines(gi, n = 1)))   # {500,1000,2000,5000} 
dgp            <- trimws(readLines(gi, n = 1))               # {"DGP1","DGP2", "DGP3"}
c_val          <- as.numeric(trimws(readLines(gi, n = 1)))   # {0.7,0.8} 
q_mod          <- trimws(readLines(gi, n = 1))               # {"Q1", "Q2"}
method         <- trimws(readLines(gi, n = 1))               # {"oracle", "estimated", "positivity"} 
est_method     <- trimws(readLines(gi, n = 1))               # {"Hull", "HDR"}
estimator_type <- trimws(readLines(gi, n = 1))               # {"DR", "OR"} \ {"OR"}
job_id         <- as.integer(trimws(readLines(gi, n = 1)))   # {1, 2, 3, 4, 5}
uniform       <- 1#as.numeric(trimws(readLines(gi, n = 1)))   # {0,1} 
CV          <- as.numeric(trimws(readLines(gi, n = 1)))   # {0,1}
close(gi)

# Oracle (L+Q) runs as the OR plug-in regardless of the stdin estimator line:
# with the true Q the augmentation term is conditionally mean-zero given W and
# only adds variance (the plug-in IS the EIF-efficient estimator when Q is
# known), and method = "OR" skips density-ratio estimation entirely, so the
# oracle benchmark carries no clipped-ratio noise. Overriding here keeps the
# saved filename (which embeds estimator_type) honest.
if (method == "oracle_Q") estimator_type <- "OR"



# Oracle L* per stratum (X_D=0, X_D=1), derived analytically from each Q model.
oracle_L_table <- list(
  Q1 = c(sqrt(0.61), sqrt(0.61)),   # purely additive linear; exact, no rounding
  Q2 = c(1.345, 1.942),             # Scenario II; box-dependent, not global (see note)
  Q3 = c(sqrt(1.64), sqrt(2))       # nonlinear, globally Lipschitz; exact by separability
)
L_oracle <- if (method %in% c("oracle", "hard", "oracle_Q")) oracle_L_table[[q_mod]] else NULL
# Deliberate undercalibration for the breaking-point run. L_SCALE < 1 hands the
# estimator a Lipschitz constant smaller than the truth, so Assumption 3 is
# violated by exactly the shortfall and the bounds are too narrow by a known
# amount. Only bites on the L-oracle methods; the "estimated" method calibrates
# L from data and is undercalibrated through Q_LIP instead.
if (!is.null(L_oracle) && L_SCALE != 1) L_oracle <- L_oracle * L_SCALE

B <- as.integer(Sys.getenv("B_REPS", "500"))  # replications per setting. Override with B_REPS for smoke tests; any value other than 500 adds a _B<n> suffix to the output directory so a short run can never overwrite a real result. Run ONE job (job_id=1) per cell; the
           # inner B-loop is parallelized over SLURM_CPUS_PER_TASK cores below.
           # (To chunk instead, set B=100 and submit job_id 1..5 per cell.)
rep_ids <- Sys.getenv("MTP_REP_IDS", "")
if (nzchar(rep_ids)) {
  if (!nzchar(RUN_TAG)) stop("Selected-replication tests require a distinct RUN_TAG.")
  rep_ids <- as.integer(strsplit(rep_ids, ",", fixed = TRUE)[[1]])
  stopifnot(length(rep_ids) > 0L, !anyNA(rep_ids), all(rep_ids > 0L), !anyDuplicated(rep_ids))
  B <- length(rep_ids)
} else {
  rep_ids <- (job_id - 1L) * B + seq_len(B)
}

cat(sprintf(
  "=== n=%d | DGP=%s | c=%.2f | Q=%s | method=%s | est=%s | estimator=%s%s | job=%d | B=%d | geom=%s | certify=%s ===\n",
  n, dgp, c_val, q_mod, method, est_method, estimator_type,
  if (!is.null(L_oracle)) paste0(" [L=", paste(sprintf("%.3f", L_oracle), collapse = ","), "]") else "",
  job_id, B, GEOM, CERTIFY_GEOMETRY
))

# ── Resolve DGP and outcome model once ───────────────────────────────────────
dgp_p <- dgp_params[[dgp]]
if (is.null(dgp_p))
  stop(sprintf("Unknown DGP '%s'. Valid keys: %s", dgp, paste(names(dgp_params), collapse = ", ")))
Q_fun <- outcome_models[[q_mod]]$fun
if (is.null(Q_fun))
  stop(sprintf("Unknown q_mod '%s'. Valid keys: %s", q_mod, paste(names(outcome_models), collapse = ", ")))

# tau^d is constant within this design cell. Estimate it once at high precision
# and let forked workers inherit the scalar; recomputing a noisy 50,000-draw
# approximation in every repetition previously added 25 million draws per task.
trunc_lo <- if (!is.null(dgp_p$trunc_lower)) dgp_p$trunc_lower else c(-Inf, -Inf)
truth_start <- proc.time()[["elapsed"]]
tau_true_cell <- compute_true_tau(
  delta = dgp_p$delta, dist = dgp_p$dist, df_t = dgp_p$df,
  c_val = c_val, Q_fun = Q_fun,
  n_mc = N_MC_TRUE, seed = TRUE_TAU_SEED,
  which_expose = WHICH_EXPOSE,
  trunc_lower = trunc_lo
)
cat(sprintf(
  "Fixed Monte Carlo truth: tau=%.8f from %s draws (%.2f s)\n",
  tau_true_cell, format(N_MC_TRUE, big.mark = ",", scientific = FALSE),
  proc.time()[["elapsed"]] - truth_start
))

# ── Oracle Q wrapper (for oracle_Q method) ───────────────────────────────────
# Q_oracle receives W = cbind(A, Xd) and returns Q(A, X_D) using the true
# outcome model. H is estimated from data (not oracle), so density ratios
# stay well-behaved.
Q_oracle_fn <- if (method == "oracle_Q") {
  function(W) {
    A_mat <- W[, seq_len(P_DIM), drop = FALSE]
    # X_D sits immediately after the P_DIM exposure columns. Reading column 3
    # is right only at P_DIM = 2 and hands the wrapper an exposure coordinate
    # at P_DIM = 4 or 8, which is why the L+Q oracle covered 100% at p = 2 and
    # 0% above it (2026-09-04).
    X_D   <- W[, P_DIM + 1L]
    Q_fun(A_mat, X_D)
  }
} else {
  NULL
}

# ── Single-rep function ───────────────────────────────────────────────────────
one_rep <- function(rep_id) {

  # Guard: convert a hung replication into a caught error instead of letting it
  # block the whole task (all 48 oracle_Q cells hit the 12h wall with zero reps
  # logged, 2026-08-25; the hang sits after the mclapply launch line). The call
  # re-arms per replication, so each rep gets its own budget. REP_TIMEOUT_SEC=0
  # disables. Timeout errors are caught by the existing tryCatch in run_pi and
  # become estimator_error rows; the run completes and localizes the failure.
  rep_timeout <- suppressWarnings(as.numeric(Sys.getenv("REP_TIMEOUT_SEC", "900")))
  if (is.finite(rep_timeout) && rep_timeout > 0)
    setTimeLimit(cpu = rep_timeout, elapsed = rep_timeout, transient = TRUE)
  if (rep_id %% 25 == 1)
    cat(sprintf("[rep %d] start %s\n", rep_id, format(Sys.time(), "%H:%M:%S")))

  set.seed(rep_id)
  df <- generate_sample(n, delta = dgp_p$delta, dist = dgp_p$dist, df = dgp_p$df,
                        trunc_lower = trunc_lo)
  df <- attach_outcome(df, Q_fun)
  
  # Uses WHICH_EXPOSE cleanly via your helper function
  df <- attach_intervention(df, c_val, which_expose = WHICH_EXPOSE)
  
  tau_true <- tau_true_cell
  
  p_info <- compute_p_H(df)
  
  Y    <- df$Y
  A    <- as.matrix(df[, paste0("A", seq_len(P_DIM))])
  Xd   <- data.frame(X_D = df$X_D)
  cv   <- c_val
  
  # Clean d_fn relying on the WHICH_EXPOSE parameter
  d_fn <- function(a, Xc = NULL, Xd = NULL) {
    a_new <- a
    if (1 %in% WHICH_EXPOSE) a_new[, 1] <- cv * a_new[, 1]
    if (2 %in% WHICH_EXPOSE) a_new[, 2] <- cv * a_new[, 2]
    return(a_new)
  }

  estimator_error <- function(e) {
    structure(
      list(
        error_message = conditionMessage(e),
        error_call = paste(deparse(conditionCall(e)), collapse = " "),
        classifier_audit = e$classifier_audit
      ),
      class = "reg_proj_error"
    )
  }
  
  # wrapper: run estimator, catch errors
  run_pi <- function(L.vec = NULL, positivity = FALSE, hard = FALSE,
                     Q_oracle = NULL) {
    tag <- if (hard) "hard"
    else if (positivity) "positivity"
    else if (!is.null(Q_oracle)) "oracle_Q"
    else if (is.null(L.vec)) "estimated"
    else "oracle"
    V_matrix <- if (tag %in% c("oracle", "hard", "oracle_Q")) diag(ncol(A)) else NULL

    eps_init_val <- if (hard) 0     else EPS_MIN_FRAC * RHO
    eps_end_val  <- if (hard) 0     else EPS_MAX_FRAC * RHO   # cap below the injectivity boundary eps=rho
    rho_val      <- if (hard) 1e-8  else RHO
    estim_used   <- estimator_type
    J_val        <- if (hard || positivity) 1L else J_EPS

    if (SPLIT_FRAC > 0 && est_method != "Hull")
      stop("SPLIT_FRAC is implemented for est_method='Hull' only.")

    if (SPLIT_FRAC > 0) {
      # ---- M2: the configuration Corollary 2 covers ----------------------
      # D0 builds the region and calibrates (L, V) and does nothing else.
      # D1 gets Algorithm 1 with those held fixed. D0 and D1 are independent,
      # so the fixed-input theory applies conditionally on D0.
      return(tryCatch({
        n_obs <- length(Y)
        i0    <- seq_len(floor(SPLIT_FRAC * n_obs))
        i1    <- setdiff(seq_len(n_obs), i0)

        # Xd is a data.frame, so subset it by ROW, not by [i]. Key H0 on D1's
        # strata in the order enumerate_strata() produces, because that is the
        # order reg_proj_PI uses when it reads H_oracle[[d]] on D1.
        C0      <- as.matrix(A[i0, , drop = FALSE])  # Xc is NULL in these designs
        Xd0     <- Xd[i0, , drop = FALSE]
        Xd1     <- Xd[i1, , drop = FALSE]
        strata1 <- enumerate_strata(Xd1)
        H0      <- lapply(seq_len(nrow(strata1)), function(d) {
          lev <- row_to_xd_level(strata1[d, , drop = FALSE])
          Cd  <- C0[which(mask_for_xd_level(Xd0, lev)), , drop = FALSE]
          if (nrow(Cd) <= ncol(Cd)) return(NULL)
          tryCatch(get_Ab_from_convhulln(Cd), error = function(e) NULL)
        })
        if (any(vapply(H0, is.null, logical(1))))
          stop(sprintf("D0 hull failed in %d of %d strata; raise n or lower SPLIT_FRAC",
                       sum(vapply(H0, is.null, logical(1))), length(H0)))

        if (is.null(L.vec)) {
          fit0 <- reg_proj_PI(
            Y = Y[i0], A = A[i0, , drop = FALSE], Xc = NULL, Xd = Xd0, d_fun = d_fn,
            CV = 0, K = 1, alpha = ALPHA, rho = rho_val,
            eps_init = eps_init_val, eps_end = eps_end_val,
            L.vec = NULL, q_Lip = Q_LIP, J = 1L, M = 1L,
            uniform = 0, verbose = FALSE, positivity = positivity,
            boot_dist = "Rademacher", est_method = est_method,
            smooth_dir = SMOOTH_DIR, geom = GEOM,
            hdr_alpha = HDR_ALPHA, method = estim_used,
            Vmat = V_matrix, Q_oracle = NULL, H_oracle = NULL
          )
          L_split <- fit0$L_q_vector
          V_split <- fit0$Vmat
        } else {
          L_split <- L.vec
          V_split <- V_matrix
        }

        reg_proj_PI(
          Y = Y[i1], A = A[i1, , drop = FALSE], Xc = NULL, Xd = Xd1, d_fun = d_fn,
          CV = CV, K = K_FOLDS, alpha = ALPHA, rho = rho_val,
          eps_init = eps_init_val, eps_end = eps_end_val,
          L.vec = L_split, q_Lip = Q_LIP, J = J_val, M = M_BOOT,
          uniform = uniform, verbose = FALSE, positivity = positivity,
          boot_dist = "Rademacher", est_method = est_method,
          smooth_dir = SMOOTH_DIR, geom = GEOM,
          hdr_alpha = HDR_ALPHA, method = estim_used,
          Vmat = V_split, Q_oracle = Q_oracle, H_oracle = H0
        )
      }, error = function(e) {
        message(sprintf("  rep %d [%s - %s] SPLIT ERROR: %s",
                        rep_id, tag, estim_used, conditionMessage(e)))
        estimator_error(e)
      }))
    }

    tryCatch(
      reg_proj_PI(
        Y = Y, A = A, Xc = NULL, Xd = Xd, d_fun = d_fn,
        CV = CV, K = K_FOLDS,
        alpha = ALPHA, rho = rho_val,
        smooth_dir = SMOOTH_DIR,
        eps_init = eps_init_val, eps_end = eps_end_val,
        L.vec = L.vec, q_Lip = Q_LIP,
        J = J_val, M = M_BOOT,
        uniform = uniform, verbose = FALSE,
        positivity = positivity,
        boot_dist = "Rademacher", est_method = est_method,
        # est_method = "HDR" now always uses the trimmed high-density hull.
        hdr_alpha = HDR_ALPHA,
        geom = GEOM,
        method = estim_used,
        Vmat = V_matrix,
        Q_oracle = Q_oracle,
        H_oracle = NULL
      ),
      error = function(e) {
        message(sprintf("  rep %d [%s - %s] ERROR: %s | call: %s",
                        rep_id, tag, estim_used, conditionMessage(e),
                        paste(deparse(conditionCall(e)), collapse = " ")))
        estimator_error(e)
      }
    )
  }
  
  # compact summary row for one method
  make_row <- function(res, method_tag) {
    base <- data.frame(
      rep       = rep_id,   dgp   = dgp,    q_mod = q_mod,
      n         = n,        c_val = c_val,  method = method_tag,
      estimator = estimator_type,
      tau_true  = tau_true,
      p_H       = p_info$overall,
      p_H_XD0   = p_info$by_group["0"],
      p_H_XD1   = p_info$by_group["1"]
    )
    if (is.null(res) || inherits(res, "reg_proj_error")) {
      error_message <- if (inherits(res, "reg_proj_error")) res$error_message else "unknown estimator error"
      cbind(base, tibble::tibble(
        PI_l = NA, PI_u = NA, CI_lower = NA, CI_upper = NA,
        covered = NA, bound_width = NA, L_hat_XD0 = NA, L_hat_XD1 = NA, error = TRUE,
        prop_outside = NA_real_, prop_clip_in = NA_real_, prop_clip_out = NA_real_,
        geom = GEOM, geometry_certified = FALSE,
        hull_failures = as.integer(grepl("HULL_FAILURE", error_message, fixed = TRUE)),
        membership_solver_fallbacks = NA_integer_,
        projection_solver_fallbacks = NA_integer_,
        projection_failures = as.integer(grepl("PROJECTION_FAILURE", error_message, fixed = TRUE)),
        r_out_small_class_events = NA_integer_, r_out_fit_failures = NA_integer_,
        error_message = error_message,
        classifier_audit = list(res$classifier_audit),
        r_in_weights = list(NA_real_), r_out_weights = list(NA_real_),
        PI_contr_l_vec = list(NA_real_), PI_contr_u_vec = list(NA_real_)
      ))
    } else {
      L_hat <- if (!is.null(res$L_q_vector)) res$L_q_vector else c(NA_real_, NA_real_)
      
      # Calculate the theoretical max clip threshold
      max_w <- (1 - res$prob_clip) / res$prob_clip - 1e-4
      pi_lower <- max(res$PI_contr_l, na.rm = TRUE)
      pi_upper <- min(res$PI_contr_u, na.rm = TRUE)
      dg <- res$diagnostics
      
      cbind(base, tibble::tibble(
        # The reported interval is the intersection over epsilon, not the union.
        PI_l        = pi_lower,
        PI_u        = pi_upper,
        CI_lower    = res$CI_contr[1],
        CI_upper    = res$CI_contr[2],
        covered     = as.integer(res$CI_contr[1] <= tau_true & tau_true <= res$CI_contr[2]),
        bound_width = pi_upper - pi_lower,
        L_hat_XD0   = L_hat[1],
        L_hat_XD1   = L_hat[2],
        error       = FALSE,
        prop_outside  = if (!is.null(res$prop_outside)) res$prop_outside else NA_real_,
        prop_clip_in  = mean(res$r_in_global >= max_w, na.rm = TRUE),
        prop_clip_out = mean(res$r_out_global_j1 >= max_w, na.rm = TRUE),
        geom = res$geom,
        geometry_certified = isTRUE(dg$geometry_certified),
        hull_failures = as.integer(dg$hull_failures),
        membership_solver_fallbacks = as.integer(dg$membership_solver_fallbacks),
        projection_solver_fallbacks = as.integer(dg$projection_solver_fallbacks),
        projection_failures = as.integer(dg$projection_failures),
        r_out_small_class_events = as.integer(dg$r_out_small_class_events),
        r_out_fit_failures = as.integer(dg$r_out_fit_failures),
        error_message = NA_character_,
        classifier_audit = list(res$classifier_audit),
        r_in_weights  = list(res$r_in_global),
        r_out_weights = list(res$r_out_global_j1),
        PI_contr_l_vec = list(res$PI_contr_l),
        PI_contr_u_vec = list(res$PI_contr_u)
      ))
    }
  }
  
  if (method == "oracle") {
    make_row(run_pi(L.vec = L_oracle), "oracle")
  } else if (method == "oracle_Q") {
    make_row(run_pi(L.vec = L_oracle, Q_oracle = Q_oracle_fn), "oracle_Q")
  } else if (method == "estimated") {
    make_row(run_pi(), "estimated")
  } else if (method == "positivity") {
    make_row(run_pi(positivity = TRUE), "positivity")
  } else if (method == "hard") {
    make_row(run_pi(L.vec = L_oracle, hard = TRUE), "hard")
  } else {
    stop(sprintf("Unknown method '%s'. Valid: oracle | oracle_Q | estimated | positivity | hard", method))
  }
}

# ── Run B replications ────────────────────────────────────────────────────────
# ── Parallel setup ────────────────────────────────────────────────────────────
# Inner B-loop is parallelized over cores. Each rep seeds itself
# (set.seed(rep_number) inside one_rep), so results are bit-reproducible
# regardless of core count. mclapply forks => loaded packages carry into workers.
N_CORES <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "48")))
if (is.na(N_CORES) || N_CORES < 1) N_CORES <- 1L
N_CORES <- min(N_CORES, B)

# CRITICAL: pin every inner learner / BLAS to 1 thread. With N_CORES R workers
# each spawning multithreaded fits (bart, lightgbm, xgboost, BLAS) you get
# N_CORES x N_CORES thread oversubscription and it runs slower, not faster.
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1",
           MKL_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1")
suppressWarnings(try(data.table::setDTthreads(1), silent = TRUE))
suppressWarnings(try(RhpcBLASctl::blas_set_num_threads(1), silent = TRUE))
suppressWarnings(try(RhpcBLASctl::omp_set_num_threads(1), silent = TRUE))

MC_PRESCHEDULE <- identical(Sys.getenv("MC_PRESCHEDULE", "1"), "1")
cat(sprintf(
  "Parallel: %d reps over %d cores (preschedule=%s)\n",
  B, N_CORES, MC_PRESCHEDULE
))

run_start <- proc.time()[["elapsed"]]
res_list <- mclapply(seq_len(B), function(b) {
  # Global rep number so seeds don't overlap across jobs
  rep_number <- rep_ids[b]
  one_rep(rep_number)
}, mc.cores = N_CORES, mc.preschedule = MC_PRESCHEDULE)

# Surface hard worker crashes (one_rep already catches estimator errors and
# returns an error=TRUE row; a try-error here means the fork itself died).
crashed <- vapply(res_list, function(x) inherits(x, "try-error"), logical(1))
if (any(crashed)) {
  cat(sprintf("WARNING: %d/%d reps crashed in workers:\n", sum(crashed), B))
  for (w in which(crashed)) cat("  rep", w, ":", conditionMessage(attr(res_list[[w]], "condition")), "\n")
  res_list <- res_list[!crashed]
}

results <- bind_rows(res_list)
if (any(crashed) || any(results$error)) {
  failure_path <- tempfile("classifier_guard_failed_run_", file.path(PROJ, "results"), ".rds")
  saveRDS(list(results = results, crashed_rep_ids = rep_ids[crashed],
    settings = list(n = n, dgp = dgp, q_mod = q_mod, c_val = c_val, CV = CV,
      est_method = est_method, rep_ids = rep_ids, run_tag = RUN_TAG)), failure_path)
  cat("Failure details saved:", failure_path, "\n")
}

run_elapsed <- proc.time()[["elapsed"]] - run_start
cat(sprintf(
  "Done. %d rows | error rate: %.1f%% | elapsed: %.1f min (%.2f reps/min)\n",
  nrow(results), 100 * mean(results$error, na.rm = TRUE),
  run_elapsed / 60, nrow(results) / max(run_elapsed / 60, .Machine$double.eps)
))

if (CERTIFY_GEOMETRY) {
  if (nrow(results) != B || any(results$error)) {
    stop(sprintf(
      "GEOMETRY_CERTIFICATION_FAILED: expected %d successful repetitions, obtained %d rows with %d errors.",
      B, nrow(results), sum(results$error)
    ))
  }
  if (any(!results$geometry_certified)) {
    stop(sprintf(
      paste0("GEOMETRY_CERTIFICATION_FAILED: membership fallbacks=%d, ",
             "projection fallbacks=%d, projection failures=%d."),
      sum(results$membership_solver_fallbacks),
      sum(results$projection_solver_fallbacks),
      sum(results$projection_failures)
    ))
  }
  cat(sprintf(
    paste0("GEOMETRY_CERTIFIED: %d/%d repetitions; hull/projection failures=0; ",
           "membership fallbacks=%d; projection fallbacks=%d; ",
           "r_out small-class events=%d; r_out fit failures=%d\n"),
    nrow(results), B,
    sum(results$membership_solver_fallbacks),
    sum(results$projection_solver_fallbacks),
    sum(results$r_out_small_class_events),
    sum(results$r_out_fit_failures)
  ))
}

# ── Save ──────────────────────────────────────────────────────────────────────
method_tag <- switch(method,
                     oracle     = "oracle",
                     oracle_Q   = "oracleQ",
                     estimated  = "est",
                     positivity = "overlap",
                     hard       = "hard")

# Appended job_id to filename to prevent overwriting
filename   <- sprintf("sim_%s_%s_n%d_c%.2f_CV%d_unif%d_%s_%s_%s_job%d.RData",
                      dgp, q_mod, n, c_val, CV, uniform, method_tag, est_method, estimator_type, job_id)
# 0703: full-grid rerun (CV 0 and 1) after the EIF augmentation-indicator fix
# in Partial_id.R (obs_in_test). Hull CV=0 cells are bit-identical to 0611
# EXCEPT oracle_Q, which now runs as the OR plug-in (see override above);
# HDR and CV=1 cells change. Previous results: resource/0611.
# Sensitivity runs (non-default env overrides) get their own suffixed dir so
# they never overwrite the baseline files.
sens_tag <- paste0(
  "_classifier_guard_v2",
  if (J_EPS != 5L)       sprintf("_J%d",   J_EPS)     else "",
  if (RHO != 0.05)       sprintf("_rho%g", RHO)       else "",
  if (Q_LIP != 0.99)     sprintf("_q%g",   Q_LIP)     else "",
  if (HDR_ALPHA != 0.01) sprintf("_t%g",   HDR_ALPHA) else "",
  if (EPS_MIN_FRAC != 0.002) sprintf("_epsmin%g", EPS_MIN_FRAC) else "",
  if (L_SCALE != 1)      sprintf("_Lx%g",  L_SCALE)   else "",
  if (SMOOTH_DIR != "outward") sprintf("_%s", SMOOTH_DIR) else "",
  if (GEOM != "offset")        sprintf("_%s", GEOM)       else "",
  if (SPLIT_FRAC > 0)    sprintf("_split%g", SPLIT_FRAC) else "",
  if (B != 500L)         sprintf("_B%d", B)              else "",
  if (nzchar(RUN_TAG))    sprintf("_%s", RUN_TAG)         else ""
)
out_dir <- file.path(RESULTS_DIR, paste0("sim", sens_tag))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
run_metadata <- list(
  classifier_implementation = MTP_CLASSIFIER_VERSION,
  classifier_rare_class_threshold = 30L,
  classifier_all_candidates_fail = "error",
  classifier_small_class_rule = "unchanged: fewer than five outside rows skip correction",
  classifier_loss = "grouped binomial log-loss; observed-class probability clipped to [1e-15, 1-1e-15] for CV scoring only",
  classifier_cv_logloss_eps = MTP_CV_LOGLOSS_EPS,
  classifier_convergence_rule = "reject explicit training nonconvergence; require converged earth binomial GLMs",
  source_md5 = SOURCE_MD5,
  rep_ids = rep_ids,
  settings = list(n = n, dgp = dgp, q_mod = q_mod, c_val = c_val, method = method,
    region = est_method, estimator = estimator_type, job_id = job_id, CV = as.integer(CV),
    p_dim = P_DIM, which_expose = WHICH_EXPOSE, K = K_FOLDS, J = J_EPS, M = M_BOOT,
    alpha = ALPHA, rho = RHO, q_lip = Q_LIP, hdr_alpha = HDR_ALPHA,
    eps_min_frac = EPS_MIN_FRAC, eps_max_frac = EPS_MAX_FRAC, l_scale = L_SCALE),
  geometry = GEOM,
  geometry_implementation = "parallel_body_v2_fail_closed",
  certify_geometry = CERTIFY_GEOMETRY,
  run_tag = RUN_TAG,
  smooth_dir = SMOOTH_DIR,
  split_frac = SPLIT_FRAC,
  true_tau = tau_true_cell,
  true_tau_n_mc = N_MC_TRUE,
  true_tau_seed = TRUE_TAU_SEED,
  mc_preschedule = MC_PRESCHEDULE
)
if (file.exists(file.path(out_dir, filename))) stop("Output already exists. Choose a new RUN_TAG.")
save(results, run_metadata, file = file.path(out_dir, filename))
cat(sprintf("Saved: %s\n", file.path(out_dir, filename)))
if (any(crashed) || nrow(results) != B || any(results$error))
  stop("SIMULATION_FAILED: inspect saved failures before using this run.")
