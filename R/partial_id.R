# ============================================================
# Libraries
# ============================================================
library(geometry)     # convhulln(), inhulln()
library(ks)
library(quadprog)     # solve.QP() for convex-combination projection
library(mlr3superlearner)
library(mlr3extralearners)
library(mlr3pipelines)
library(dplyr)
lgr::get_logger("mlr3")$set_threshold("error")

# ------------------------------------------------------------
# Register `glm_int` = (g)lm over ALL two-way interactions, i.e.
#   modelmatrix(~ .^2) -> regr.lm (continuous) / classif.log_reg (binomial),
# and teach mlr3superlearner's library to accept the name "glm_int".
# Correctly specifies main-effects + pairwise interactions and, unlike
# tree/MARS learners, extrapolates linearly into the counterfactual region.
# ------------------------------------------------------------
.register_glm_int <- function() {
  if (!"regr.glm_int" %in% mlr3::mlr_learners$keys())
    mlr3::mlr_learners$add("regr.glm_int", function() {
      l <- mlr3::as_learner(mlr3pipelines::po("modelmatrix", formula = ~ .^2) %>>%
                              mlr3::lrn("regr.lm")); l$id <- "regr.glm_int"; l })
  if (!"classif.glm_int" %in% mlr3::mlr_learners$keys())
    mlr3::mlr_learners$add("classif.glm_int", function() {
      l <- mlr3::as_learner(mlr3pipelines::po("modelmatrix", formula = ~ .^2) %>>%
                              mlr3::lrn("classif.log_reg")); l$id <- "classif.glm_int"; l })
  ns <- asNamespace("mlr3superlearner")
  patch <- function(which, mlrkey) {
    orig <- get(which, envir = ns)
    if (!"glm_int" %in% orig()$learner) {
      newfn <- function() rbind(orig(), data.table::data.table(
        learner = "glm_int", mlr3_learner = mlrkey,
        mlr3_package = "mlr3pipelines", learner_package = "stats"))
      assignInNamespace(which, newfn, ns = "mlr3superlearner")
    }
  }
  patch("available_learners_regr",    "regr.glm_int")
  patch("available_learners_classif", "classif.glm_int")
  invisible(TRUE)
}
.register_glm_int()
# ============================================================
# Helpers
# ============================================================
.mtp_source_files <- vapply(sys.frames(), function(e) if (is.null(e$ofile)) "" else e$ofile, "")
.mtp_source_dir <- dirname(normalizePath(tail(.mtp_source_files[nzchar(.mtp_source_files)], 1L)))
source(file.path(.mtp_source_dir, "region_projection.R"), local = TRUE)
source(file.path(.mtp_source_dir, "density_ratio.R"), local = TRUE)
source(file.path(.mtp_source_dir, "kde.R"), local = TRUE)

## enumerate strata ##

enumerate_strata <- function(Xd) {
  if (is.null(Xd)) return(data.frame(.stratum = 1L))
  Xd <- as.data.frame(Xd)
  if (nrow(Xd) == 0) stop("Xd has 0 rows.")
  strata <- unique(Xd)
  strata[do.call(order, strata), , drop = FALSE]
}

row_to_xd_level <- function(stratum_row) {
  as.list(stratum_row)
}

mask_for_xd_level <- function(Xd, xd_level) {
  Xd <- as.data.frame(Xd)
  m <- rep(TRUE, nrow(Xd))
  for (v in names(xd_level)) {
    m <- m & (Xd[[v]] == xd_level[[v]])
  }
  m
}

# make_X_df is defined locally inside reg_proj_PI (it closes over Xc/Xd).

#----------------------------------------------------------------------
# Quantile for Confidence Interval
#----------------------------------------------------------------------

calculate_crit_val_im <- function(N, delta_hat, sigma_max, alpha = 0.05) {
  k <- sqrt(N) * delta_hat / sigma_max
  
  objective_fun <- function(C) {
    pnorm(C + k) - pnorm(-C) - (1-alpha)
  }
  
  result <- tryCatch(
    uniroot(objective_fun, interval = c(0, 10)),
    error = function(e) { stop("No solution") }
  )
  return(result$root)
}

reg_proj_PI <- function(
    Y, A, Xc = NULL, Xd = NULL, d_fun,
    CV = TRUE, K = 10,
    alpha = 0.05,
    est_method = c("Hull", "HDR"), rho = 0.05,
    smooth_dir = c("outward", "inward"),
    geom = Sys.getenv("GEOM", "exact"),
    hdr_alpha = 0.01,
    # est_method = "HDR" builds the convex set H for projection from a *trimmed*
    # convex hull. "Trimmed" = we estimate the KDE density at each training
    # point, trim away (discard) the lowest hdr_alpha fraction -- the low-density
    # tail that a plain hull would over-extend to -- and take the convex hull of
    # the surviving high-density points. This is the HDR (highest-density region)
    # superlevel set up to convexification: at zero shift ~(1 - hdr_alpha) of the
    # sample sits inside, and H stays convex so the projection step works.
    #
    # (A legacy "radial" mode -- ray-shooting the HDR boundary from the mode and
    # hulling those boundary points -- was retired: in d >= 7 the convex hull of
    # a few hundred boundary points collapses to a tiny inscribed polytope, so it
    # under-covers badly. The trimmed hull does not collapse in high dimension.
    # The radial helpers still live in my_kde.R for the standalone HDR figures.)
    Vmat = NULL, L.vec = NULL, q_Lip = 0.9,
    eps_init = 1e-4, eps_end = NULL, eps_max_frac = 0.95, phi_type = c("exp", "rational"),
    positivity = FALSE,   
    uniform = TRUE,   
    boot_dist = c("Rademacher", "Gaussian"),
    J = 200, M = 500,
    tol = 1e-8, ridge = 1e-10, 
    method = c("DR","OR"),
    prob_clip = 1e-3,
    outcome_library =  c("glm_int", "earth", "glm", "cv_glmnet", "gam"),
    classification_library = c("cv_glmnet", "bart", "earth"),
    verbose = TRUE,
    # --- Oracle mode ---------------------------------------------------------
    # Q_oracle: optional function (W_matrix) -> numeric vector of length nrow(W).
    # When supplied, all outcome-regression predictions use Q_oracle(W) instead
    # of the fitted Q model. Intended for simulation studies where the true Q
    # is known; paired with L.vec (oracle Lipschitz) and method = "OR" and
    # eps_init = 0 (hard projection) it yields the "true" plug-in PI
    #   PI_l = E[Q(W_d) I(W_d in H)] +
    #          E[(Q(g(W_d)) - L(X_d)||W_d - g(W_d)||_V) I(W_d not in H)]
    #   PI_u = E[Q(W_d) I(W_d in H)] +
    #          E[(Q(g(W_d)) + L(X_d)||W_d - g(W_d)||_V) I(W_d not in H)]
    # using the (data-estimated) H. g is hard projection onto H (rho small).
    Q_oracle = NULL,
    # H_oracle: optional list of pre-computed hulls (one per stratum).
    # Each element has $A, $b from get_Ab_from_convhulln.
    # When supplied, hull estimation is skipped and the oracle H is used.
    H_oracle = NULL
) {
  phi_type              <- match.arg(phi_type)
  est_method            <- match.arg(est_method)
  smooth_dir            <- match.arg(smooth_dir)
  geom                  <- match.arg(geom, c("exact", "offset"))
  boot_dist             <- match.arg(boot_dist)
  method                <- match.arg(method)

  # eps_max: cap the eps grid at eps_max_frac * rho (default 0.95*rho), staying
  # below the injectivity boundary eps = rho where the regularized metric
  # projection loses local injectivity and the bound location is unstable.
  if (is.null(eps_end)) eps_end <- eps_max_frac * rho

  is_binary  <- all(Y %in% c(0, 1))
  cbind_nn <- function(...) {
    args <- Filter(Negate(is.null), list(...))
    if (length(args) == 0L) return(NULL)
    if (length(args) == 1L) return(args[[1L]])
    do.call(cbind, args)
  }
  
  W          <- cbind_nn(A, Xc, Xd)
  W_d        <- cbind_nn(d_fun(A, Xc, Xd), Xc, Xd)
  C          <- cbind_nn(A, Xc)
  n          <- nrow(W)
  colnames_W <- make.names(colnames(W))

  make_default_V <- function(C_ref) {
    C_ref <- as.matrix(C_ref)
    variances <- apply(C_ref, 2, stats::var)
    if (any(!is.finite(variances)) || any(variances <= 0))
      stop("Cannot estimate V: every continuous coordinate must have positive finite variance.")
    diag(1 / variances, nrow = ncol(C_ref), ncol = ncol(C_ref))
  }
  validate_V <- function(V, p) {
    V <- as.matrix(V)
    if (!all(dim(V) == c(p, p)) || any(!is.finite(V)))
      stop("Vmat must be a finite square matrix matching the continuous dimension.")
    if (max(abs(V - t(V))) > 1e-8)
      stop("Vmat must be symmetric.")
    tryCatch(chol(V), error = function(e) stop("Vmat must be positive definite."))
    V
  }
  Vmat_supplied <- !is.null(Vmat)
  Vmat_fixed <- if (Vmat_supplied) {
    validate_V(Vmat, ncol(C))
  } else if (!CV) {
    make_default_V(C)
  } else {
    NULL
  }

  # When Xd is NULL, treat all observations as one stratum
  Xd_strat <- if (is.null(Xd)) data.frame(.stratum = rep(1L, n)) else as.data.frame(Xd)
  Xd_sub   <- function(idx) if (is.null(Xd)) NULL else Xd[idx, , drop = FALSE]

  # Skip this warning in hard-projection mode (eps = 0 by design) or when
  # rho = 0 (the hard-projection-onto-H setting the user may pair with eps>0).
  if (rho > 0 && eps_init > 0 && eps_end > rho)
    warning("eps_end is greater than rho. Local injectivity may not be guaranteed.")
  
  if (positivity) {
    uniform <- FALSE
  }

  # --- Hard-projection mode (epsilon = 0) ------------------------------------
  # When eps_init == 0 the user is asking for hard projection onto H_rho with
  # no inner regularization band. In that case:
  #   (i)  force uniform = FALSE (the uniformity grid is over eps>0 only);
  #   (ii) set J = 1, eps.grid = 0;
  #   (iii) skip the bootstrap CI — with eps=0 outside points project onto the
  #        H_rho boundary, so the density-ratio classifier sees near-singular
  #        overlap and produces unreliable weights. The point estimate of the
  #        partial-id interval is still returned; CI entries are set to NA.
  hard_proj <- isTRUE(eps_init == 0)
  if (hard_proj) {
    if (uniform) {
      if (verbose) message("eps_init = 0: disabling uniform mode (only a single eps=0 value).")
      uniform <- FALSE
    }
    J <- 1L
    eps.grid <- 0
    if (verbose) message("Hard-projection mode (eps=0): bootstrap CI will be skipped; CI entries returned as NA.")
  } else if (uniform) {
    eps.grid <- exp(seq(log(eps_init), log(eps_end), length.out = J))
  } else {
    eps.grid <- eps_init
    J <- 1L
  }

  # --- Oracle-Q validation ----------------------------------------------------
  if (!is.null(Q_oracle)) {
    if (!is.function(Q_oracle))
      stop("Q_oracle must be a function (W_matrix) -> numeric vector.")
    if (is.null(L.vec))
      warning("Q_oracle supplied but L.vec is NULL; oracle PI is only well-defined with an oracle L. Proceeding with data-driven L.")
  }
  
  if (!CV) {
    idx <- rep(1L, n)
  } else {
    idx <- sample(rep(seq_len(K), length.out = n))
  }
  K_actual <- if (!CV) 1L else K
  
  # Initialize global weight trackers
  r_in_global  <- rep(0, n)
  r_out_global <- matrix(0, nrow = n, ncol = J)
  
  psi_l_mat       <- matrix(NA_real_, nrow = n, ncol = J)
  psi_u_mat       <- matrix(NA_real_, nrow = n, ncol = J)
  contr_psi_l_mat <- matrix(NA_real_, nrow = n, ncol = J)
  contr_psi_u_mat <- matrix(NA_real_, nrow = n, ncol = J)
  contr_in_vec    <- rep(NA_real_, n)   # inside contribution of the contrast (no anchors, no bound)
  
  L_q_vector      <- L.vec
  n_outside_total <- 0L
  diag_fold       <- vector("list", K_actual)
  Vmat_folds      <- vector("list", K_actual)
  classifier_audit <- list()
  diagnostics <- list(
    geom = geom,
    hull_failures = 0L,
    membership_solver_fallbacks = 0L,
    projection_solver_fallbacks = 0L,
    projection_failures = 0L,
    base_projection_attempts = 0L,
    r_out_small_class_events = 0L,
    r_out_fit_failures = 0L
  )
  
  make_X_df <- function(rows) {
    if (!is.null(Xc) && !is.null(Xd))
      cbind(as.data.frame(Xc[rows, , drop = FALSE]), Xd[rows, , drop = FALSE])
    else if (!is.null(Xc))
      as.data.frame(Xc[rows, , drop = FALSE])
    else if (!is.null(Xd))
      Xd[rows, , drop = FALSE]
    else NULL
  }
  
  predict_Q <- function(fit, newdata, binary) {
    newdata_df <- as.data.frame(newdata)
    colnames(newdata_df) <- colnames_W
    as.numeric(predict(fit, newdata_df))
  }

  # Effective outcome predictor: oracle if supplied, else fitted Q model.
  # Q_oracle receives the full W matrix (columns = cbind(A or d(A) or proj, Xc, Xd));
  # same column layout as predict_Q, so existing call sites pass the same object.
  predict_Q_eff <- function(fit, newdata) {
    if (!is.null(Q_oracle)) {
      nd_mat <- as.matrix(newdata)
      colnames(nd_mat) <- colnames_W
      as.numeric(Q_oracle(nd_mat))
    } else {
      predict_Q(fit, newdata, is_binary)
    }
  }

  # When Q is oracle AND L is oracle, Q_fit is never used — skip training.
  skip_Q_fit <- !is.null(Q_oracle) && !is.null(L.vec)
  Q_type <- if (is_binary) "binomial" else "continuous"
  
  strata_tbl_global <- enumerate_strata(Xd_strat)
  # Positivity-only estimation has no outside contribution, so neither L nor
  # the metric geometry enters its estimand. Avoid the otherwise quadratic
  # pairwise-slope calibration when callers do not supply an L vector.
  if (positivity && is.null(L.vec)) {
    L.vec <- rep(0, nrow(strata_tbl_global))
    L_q_vector <- L.vec
  }
  L_q_folds <- matrix(
    NA_real_, nrow = K_actual, ncol = nrow(strata_tbl_global),
    dimnames = list(paste0("fold", seq_len(K_actual)), NULL)
  )

  stratum_id_vec <- integer(n)
  for (d in seq_len(nrow(strata_tbl_global))) {
    m_str <- mask_for_xd_level(Xd_strat, row_to_xd_level(strata_tbl_global[d, , drop = FALSE]))
    stratum_id_vec[which(m_str)] <- d
  }
  
  W_tilde_list <- lapply(seq_len(J), function(x) as.matrix(W_d))
  dist_V_list  <- lapply(seq_len(J), function(x) rep(0, n))
  
  # ════════════════════════════════════════════════════════════════════════════
  # FOLD LOOP: STRICT CROSS-VALIDATION
  # ════════════════════════════════════════════════════════════════════════════
  for (k in seq_len(K_actual)) {
    idx.train <- if (!CV) seq_len(n) else which(idx != k)
    idx.test  <- if (!CV) seq_len(n) else which(idx == k)

    # If V is estimated, construct it from this fold's training observations.
    # A user-supplied V remains fixed, as required by the fixed-input analysis.
    Vmat_k <- if (Vmat_supplied || !CV) {
      Vmat_fixed
    } else {
      make_default_V(C[idx.train, , drop = FALSE])
    }
    Vmat_k <- validate_V(Vmat_k, ncol(C))
    Vmat_folds[[k]] <- Vmat_k
    diag_start <- unlist(diagnostics[c(
      "membership_solver_fallbacks", "projection_solver_fallbacks",
      "projection_failures", "r_out_small_class_events", "r_out_fit_failures"
    )], use.names = TRUE)
    
    X_Q_train <- as.data.frame(W[idx.train, , drop = FALSE])
    colnames(X_Q_train) <- colnames_W

    if (skip_Q_fit) {
      Q_fit <- NULL
    } else {
      Q_train_df <- cbind(X_Q_train, Y = Y[idx.train])
      invisible(capture.output(suppressWarnings(suppressMessages(
        Q_fit <- mlr3superlearner::mlr3superlearner(
          data = Q_train_df, target = "Y",
          library = outcome_library, outcome_type = Q_type
        )
      ))))
    }

    if (is.null(L.vec)) {
      num_strata       <- nrow(strata_tbl_global)
      L_q_fold         <- numeric(num_strata)
      metric_root      <- t(chol(Vmat_k))
      Xd_strat_train   <- Xd_strat[idx.train, , drop = FALSE]
      C_train          <- C[idx.train,  , drop = FALSE]
      Xd_collapsed     <- as.character(interaction(as.data.frame(Xd_strat_train), drop = TRUE))
      strata_collapsed <- as.character(interaction(as.data.frame(strata_tbl_global), drop = FALSE))
      
      for (d in seq_len(num_strata)) {
        idx_d <- which(Xd_collapsed == strata_collapsed[d])
        if (length(idx_d) < 2) { L_q_fold[d] <- NA; next }
        C_sub   <- as.matrix(C_train[idx_d, , drop = FALSE])
        X_sub   <- X_Q_train[idx_d, , drop = FALSE]
        preds   <- predict_Q(Q_fit, X_sub, is_binary)
        num_d   <- as.matrix(dist(preds, method = "manhattan"))
        den_d   <- as.matrix(dist(C_sub %*% metric_root, method = "euclidean"))
        den_d[den_d == 0] <- NA
        quants        <- apply(num_d / den_d, 1, quantile, probs = q_Lip, na.rm = TRUE)
        L_q_fold[d] <- max(quants, na.rm = TRUE)
      }
    } else {
      L_q_fold <- L.vec
    }
    if (length(L_q_fold) != nrow(strata_tbl_global) || any(!is.finite(L_q_fold)))
      stop(sprintf("Fold %d produced an invalid Lipschitz vector.", k))
    L_q_folds[k, ] <- L_q_fold
    
    # ════════════════════════════════════════════════════════════════════════
    # PHASE 1: epsilon-independent computations
    # ════════════════════════════════════════════════════════════════════════
    idx.train.in  <- integer(0)
    idx.train.out <- integer(0)
    idx.test.in   <- integer(0)
    idx.test.out  <- integer(0)
    strata_cache  <- vector("list", nrow(strata_tbl_global))
    # Membership of the OBSERVED test points W_i in the smoothed hull H_rho.
    # The EIF augmentation term carries I(W_i in H): residuals observed outside
    # the overlap region carry no first-order information about Q on H (all Q
    # evaluations in the estimand happen inside H). Default TRUE so the
    # positivity path and H.d-NULL fallbacks keep the previous behavior.
    obs_in_test <- rep(TRUE, n)

    compute_membership <- function(Wmat, H_d, stratum, sample_name) {
      flags <- tryCatch(
        in_smoothed_hull(
          Wmat, H_d$A, H_d$b, rho, Vmat_k, tol,
          geom = geom, pts = H_d$pts,
          projection_context = H_d$projection_context
        ),
        error = function(e) {
          diagnostics$projection_failures <<- diagnostics$projection_failures + 1L
          stop(sprintf(
            "PROJECTION_FAILURE fold=%d stratum=%d sample=%s membership: %s",
            k, stratum, sample_name, conditionMessage(e)
          ), call. = FALSE)
        }
      )
      n_fallback <- attr(flags, "projection_fallbacks")
      if (!is.null(n_fallback)) {
        diagnostics$membership_solver_fallbacks <<-
          diagnostics$membership_solver_fallbacks + as.integer(n_fallback)
      }
      as.logical(flags)
    }

    prepare_out_rows <- function(X_out, H_d, stratum, sample_name) {
      X_out <- as.matrix(X_out)
      p <- ncol(X_out)
      if (nrow(X_out) == 0L) {
        return(list(
          pH = matrix(numeric(0), nrow = 0L, ncol = p),
          direction = matrix(numeric(0), nrow = 0L, ncol = p),
          dist_to_Hrho = numeric(0)
        ))
      }

      pH <- direction <- matrix(NA_real_, nrow = nrow(X_out), ncol = p)
      distance <- rep(NA_real_, nrow(X_out))
      diagnostics$base_projection_attempts <<-
        diagnostics$base_projection_attempts + nrow(X_out)
      for (i in seq_len(nrow(X_out))) {
        prepared <- tryCatch(
          prepare_reg_projection(
            x = X_out[i, ], A = H_d$A, b = H_d$b, rho = rho,
            Vmat = Vmat_k, ridge = ridge, tol = 1e-14,
            geom = geom, pts = H_d$pts,
            projection_context = H_d$projection_context
          ),
          error = function(e) {
            diagnostics$projection_failures <<- diagnostics$projection_failures + 1L
            stop(sprintf(
              "PROJECTION_FAILURE fold=%d stratum=%d sample=%s row=%d: %s",
              k, stratum, sample_name, i, conditionMessage(e)
            ), call. = FALSE)
          }
        )
        diagnostics$projection_solver_fallbacks <<-
          diagnostics$projection_solver_fallbacks + as.integer(prepared$used_fallback)
        pH[i, ] <- prepared$pH
        direction[i, ] <- prepared$direction
        distance[i] <- prepared$dist_to_Hrho
      }

      if (any(!is.finite(pH)) || any(!is.finite(direction)) ||
          any(!is.finite(distance))) {
        diagnostics$projection_failures <<- diagnostics$projection_failures + 1L
        stop(sprintf(
          "PROJECTION_FAILURE fold=%d stratum=%d sample=%s: non-finite cache.",
          k, stratum, sample_name
        ), call. = FALSE)
      }
      list(pH = pH, direction = direction, dist_to_Hrho = distance)
    }
    
    for (d in seq_len(nrow(strata_tbl_global))) {
      xd_level    <- row_to_xd_level(strata_tbl_global[d, , drop = FALSE])
      m_str       <- mask_for_xd_level(Xd_strat, xd_level)
      idx.train.d <- intersect(idx.train, which(m_str))
      idx.test.d  <- intersect(idx.test,  which(m_str))
      
      if (length(idx.train.d) == 0) next
      
      if (positivity) {
        idx.train.in <- c(idx.train.in, idx.train.d)
        idx.test.in  <- c(idx.test.in,  idx.test.d)
      } else {
        C.train_d <- as.matrix(cbind_nn(
          A[idx.train.d,  , drop = FALSE],
          if (!is.null(Xc)) Xc[idx.train.d, , drop = FALSE] else NULL
        ))

        if (!is.null(H_oracle)) {
          if (length(H_oracle) < d || is.null(H_oracle[[d]])) {
            diagnostics$hull_failures <- diagnostics$hull_failures + 1L
            stop(sprintf("HULL_FAILURE fold=%d stratum=%d: oracle hull is missing.", k, d),
                 call. = FALSE)
          }
          H.d <- H_oracle[[d]]
        } else if (est_method == "Hull") {
          H.d <- tryCatch(
            get_Ab_from_convhulln(C.train_d),
            error = function(e) {
              diagnostics$hull_failures <<- diagnostics$hull_failures + 1L
              stop(sprintf(
                "HULL_FAILURE fold=%d stratum=%d method=Hull: %s",
                k, d, conditionMessage(e)
              ), call. = FALSE)
            }
          )
        } else if (est_method == "HDR") {
          d_dim <- ncol(C.train_d)
          # Trimmed convex hull. "Trimmed" = estimate the KDE density at each
          # training point, TRIM OFF (discard) the lowest hdr_alpha fraction --
          # the low-density tail that a plain hull would over-extend to reach --
          # and take the convex hull of only the surviving high-density points.
          # This is the HDR superlevel set up to convexification: at zero shift
          # ~(1 - hdr_alpha) of the sample is inside, and it stays a convex
          # region usable by the projection step. Unlike the retired radial
          # reconstruction it does not collapse when d is large.
          H.d <- tryCatch({
            dens_train <- if (d_dim <= 6) {
              kde_fit <- ks::kde(C.train_d)
              predict(kde_fit, x = C.train_d)
            } else {
              kde_fit <- kde_gaussian_fit(C.train_d)
              kde_gaussian_predict(kde_fit, C.train_d, log = FALSE)
            }
            c_hat  <- as.numeric(stats::quantile(dens_train, probs = hdr_alpha))
            keep   <- dens_train >= c_hat
            C.keep <- C.train_d[keep, , drop = FALSE]
            if (nrow(C.keep) < d_dim + 2) C.keep <- C.train_d  # too few survivors
            get_Ab_from_convhulln(C.keep)
          }, error = function(e) {
            diagnostics$hull_failures <<- diagnostics$hull_failures + 1L
            stop(sprintf(
              "HULL_FAILURE fold=%d stratum=%d method=HDR: %s",
              k, d, conditionMessage(e)
            ), call. = FALSE)
          })
        }

        # M1(a): inward smoothing. Under exact geometry, erode H by rho in the
        # metric before forming its rho-parallel body. The resulting opening is
        # contained in H. The legacy offset branch retains its original facet
        # convention solely for reproducibility. The same fold-specific Vmat_k
        # is used for erosion, membership, and projection.
        if (smooth_dir == "inward" && !is.null(H.d) && rho > 0) {
          a_norm_d <- if (geom == "exact")
            sqrt(rowSums((H.d$A %*% solve(Vmat_k)) * H.d$A))  # dual norm: exact erosion H (-) rho*B_V
          else
            sqrt(rowSums((H.d$A %*% Vmat_k) * H.d$A))
          H.d$b    <- H.d$b - rho * a_norm_d
          H.d$pts  <- NULL   # vertices no longer describe the eroded polytope
        }
        # The hull and metric are fixed within this fold and stratum. Cache the
        # QP constraints and inverse Cholesky factors once rather than rebuilding
        # and refactorizing them for every membership/projection query.
        H.d$projection_context <- if (geom == "exact") {
          make_hull_projection_context(
            H.d$A, H.d$b, Vmat_k, pts = H.d$pts, ridge = ridge
          )
        } else {
          NULL
        }
        ## --- RETIRED: radial HDR reconstruction (ray-shooting from the mode) ---
        ## Kept commented for reference. Collapses to a tiny inscribed polytope
        ## in d >= 7, so it under-covers; superseded by the trimmed hull above.
        ## } else if (est_method == "HDR" && hdr_mode == "radial") {
        ##   d_dim <- ncol(C.train_d)
        ##   bp_boundary <- tryCatch({
        ##     if (d_dim <= 6) {
        ##       kde_fit <- ks::kde(C.train_d)
        ##       dens_train <- predict(kde_fit, x = C.train_d)
        ##       c_hat <- as.numeric(stats::quantile(dens_train, probs = hdr_alpha))
        ##       center <- C.train_d[which.max(dens_train), , drop = FALSE]
        ##       dirs <- matrix(stats::rnorm(hdr_M * d_dim), nrow = hdr_M)
        ##       dirs <- dirs / sqrt(rowSums(dirs^2))
        ##       dist_to_ctr <- sqrt(rowSums(sweep(C.train_d, 2, center)^2))
        ##       t_max <- 1.5 * max(dist_to_ctr)
        ##       n_grid <- 30
        ##       boundary <- matrix(NA_real_, nrow = hdr_M, ncol = d_dim)
        ##       found <- logical(hdr_M)
        ##       for (j_dir in seq_len(hdr_M)) {
        ##         u <- dirs[j_dir, ]
        ##         t_grid <- seq(0, t_max, length.out = n_grid)
        ##         pts <- sweep(outer(t_grid, u), 2, center, "+")
        ##         dens_ray <- predict(kde_fit, x = pts)
        ##         vals <- dens_ray - c_hat
        ##         idx_neg <- which(vals <= 0)
        ##         if (length(idx_neg) == 0 || min(idx_neg) == 1L) next
        ##         ki <- min(idx_neg)
        ##         t_lo <- t_grid[ki - 1]; t_hi <- t_grid[ki]
        ##         root <- tryCatch(
        ##           stats::uniroot(function(t) {
        ##             predict(kde_fit, x = matrix(center + t * u, nrow = 1)) - c_hat
        ##           }, interval = c(t_lo, t_hi), tol = 1e-6)$root,
        ##           error = function(e) NA_real_
        ##         )
        ##         if (is.na(root)) next
        ##         boundary[j_dir, ] <- as.numeric(center + root * u)
        ##         found[j_dir] <- TRUE
        ##       }
        ##       boundary[found, , drop = FALSE]
        ##     } else {
        ##       kde_fit <- kde_gaussian_fit(C.train_d)
        ##       c_hat   <- hdr_threshold(kde_fit, C.train_d, thres = hdr_alpha)
        ##       bp_res  <- hdr_boundary_points_radial(kde_fit, C.train_d, c_hat, M = hdr_M)
        ##       bp_res$boundary
        ##     }
        ##   }, error = function(e) NULL)
        ##   if (!is.null(bp_boundary) && nrow(bp_boundary) >= d_dim + 2) {
        ##     H.d <- tryCatch(get_Ab_from_convhulln(bp_boundary),
        ##                     error = function(e) get_Ab_from_convhulln(C.train_d))
        ##   } else {
        ##     H.d <- tryCatch(get_Ab_from_convhulln(C.train_d), error = function(e) NULL)
        ##   }
        ## --- end retired radial branch ---
        
        
        C.train_d_int <- as.matrix(cbind_nn(
          d_fun(A[idx.train.d,,drop=FALSE],
                Xc = if (!is.null(Xc)) Xc[idx.train.d,,drop=FALSE] else NULL,
                Xd = Xd_sub(idx.train.d)),
          if (!is.null(Xc)) Xc[idx.train.d, , drop = FALSE] else NULL
        ))
        train.in_flag <- compute_membership(C.train_d_int, H.d, d, "train-policy")
        idx.train.in.d  <- idx.train.d[ train.in_flag]
        idx.train.out.d <- idx.train.d[!train.in_flag]
        idx.train.in    <- c(idx.train.in,  idx.train.in.d)
        idx.train.out   <- c(idx.train.out, idx.train.out.d)
        
        if (length(idx.test.d) == 0) next
        
        C.test_d_int <- as.matrix(cbind_nn(
          d_fun(A[idx.test.d,,drop=FALSE],
                Xc = if (!is.null(Xc)) Xc[idx.test.d,,drop=FALSE] else NULL,
                Xd = Xd_sub(idx.test.d)),
          if (!is.null(Xc)) Xc[idx.test.d, , drop = FALSE] else NULL
        ))
        test.in_flag <- compute_membership(C.test_d_int, H.d, d, "test-policy")
        idx.test.in.d  <- idx.test.d[ test.in_flag]
        idx.test.out.d <- idx.test.d[!test.in_flag]
        idx.test.in    <- c(idx.test.in,  idx.test.in.d)
        idx.test.out   <- c(idx.test.out, idx.test.out.d)

        # Observed (non-intervened) test points: I(W_i in H_rho) for the EIF
        # augmentation term. Identically TRUE for the whole-sample hull (CV=0);
        # differs from TRUE for ~alpha of points under the trimmed HDR, and for
        # fold-out points under CV.
        C.test_d_obs <- as.matrix(cbind_nn(
          A[idx.test.d,,drop=FALSE],
          if (!is.null(Xc)) Xc[idx.test.d, , drop = FALSE] else NULL
        ))
        obs_in_test[idx.test.d] <- compute_membership(
          C.test_d_obs, H.d, d, "test-observed"
        )
        
        C.train.out_d <- if (length(idx.train.out.d) > 0)
          as.matrix(cbind_nn(
            d_fun(A[idx.train.out.d,,drop=FALSE],
                  Xc = if (!is.null(Xc)) Xc[idx.train.out.d,,drop=FALSE] else NULL,
                  Xd = Xd_sub(idx.train.out.d)),
            if (!is.null(Xc)) Xc[idx.train.out.d, , drop = FALSE] else NULL
          )) else matrix(nrow = 0, ncol = ncol(C))
        
        C.test.out_d <- if (length(idx.test.out.d) > 0)
          as.matrix(cbind_nn(
            d_fun(A[idx.test.out.d,,drop=FALSE],
                  Xc = if (!is.null(Xc)) Xc[idx.test.out.d,,drop=FALSE] else NULL,
                  Xd = Xd_sub(idx.test.out.d)),
            if (!is.null(Xc)) Xc[idx.test.out.d, , drop = FALSE] else NULL
          )) else matrix(nrow = 0, ncol = ncol(C))
        
        prep_train <- prepare_out_rows(C.train.out_d, H.d, d, "train")
        prep_test  <- prepare_out_rows(C.test.out_d,  H.d, d, "test")

        strata_cache[[d]] <- list(
          H.d             = H.d,
          idx.train.out.d = idx.train.out.d,
          idx.test.out.d  = idx.test.out.d,
          C.train.out_d   = C.train.out_d,
          C.test.out_d    = C.test.out_d,
          prep_train      = prep_train,
          prep_test       = prep_test,
          L_d             = L_q_fold[d]
        )
      }
    }
    
    n_outside_total <- n_outside_total + length(idx.test.out)
    
    Q_obs_all <- predict_Q_eff(Q_fit, W[idx.test,  , drop = FALSE])
    Q_d_in <- numeric(0)
    if (length(idx.test.in) > 0) {
      Q_d_in <- predict_Q_eff(Q_fit, W_d[idx.test.in, , drop = FALSE])
    }
    
    r_in_hat       <- rep(0, length(idx.test))
    r_in_available <- FALSE
    if (method != "OR" && length(idx.train.in) > 0 && length(idx.test.in) > 0) {
      lambda_fit <- train_lambda(
        A = A[idx.train,,drop = F],
        Xc = if (!is.null(Xc)) Xc[idx.train, , drop = FALSE] else NULL,
        Xd = Xd_sub(idx.train),
        # The inside ratio is trained on the shifted values that fall in H.
        # On H it equals f^d/f, and its fitted values then integrate to the
        # policy mass inside H, as the EIF weight of the inside term must.
        # Training on every shifted value (tried 2026-09-10, tag _allshift)
        # attributed the outside mass to observed values near the boundary
        # (fitted weights integrated to 1 whatever lay outside), and r_out
        # then counted that mass a second time: neo-policy sigma doubled.
        d_fun = d_fun, idx = match(idx.train.in, idx.train),
        classification_method = classification_library,
        prediction_data = as.data.frame(cbind(A[idx.test, , drop = FALSE], make_X_df(idx.test)))
      )
      r_in_hat <- predict_lambda(lambda_fit, A_new = A[idx.test,,drop = F], 
                                 X_new = make_X_df(idx.test), prob_clip = prob_clip)
      classifier_audit[[length(classifier_audit) + 1L]] <- list(
        type = "inside", fold = k, epsilon_index = NA_integer_,
        fit = lambda_fit$classifier_audit)
      r_in_available <- TRUE
    }
    
    if (verbose) {
      cat(sprintf("\n=== Fold %d | n_test=%d | test_in=%d | test_out=%d | r_in_avail=%s ===\n",
                  k, length(idx.test), length(idx.test.in), length(idx.test.out), r_in_available))
    }
    
    # ════════════════════════════════════════════════════════════════════════
    # PHASE 2: epsilon-dependent computations 
    # ════════════════════════════════════════════════════════════════════════
    apply_projection_cache <- function(prepared, epsilon) {
      if (nrow(prepared$pH) == 0L) return(prepared$pH)
      step <- if (epsilon == 0) {
        rep(0, length(prepared$dist_to_Hrho))
      } else {
        phi_eps(prepared$dist_to_Hrho, epsilon, type = phi_type)
      }
      out <- prepared$pH - prepared$direction * step
      if (any(!is.finite(out))) {
        diagnostics$projection_failures <<- diagnostics$projection_failures + 1L
        stop(sprintf("PROJECTION_FAILURE fold=%d: non-finite epsilon displacement.", k),
             call. = FALSE)
      }
      out
    }

    for (j in seq_len(J)) {
      eps_j <- eps.grid[j]
      
      reg_proj_W_d_train_j <- matrix(nrow = 0, ncol = ncol(W))
      reg_proj_W_d_test_j  <- matrix(nrow = 0, ncol = ncol(W))
      diff.test.out.j      <- numeric(0)
      src_out_j            <- integer(0)   # training-set position of each anchor's source observation
      
      for (d in seq_along(strata_cache)) {
        sc <- strata_cache[[d]]
        if (is.null(sc)) next

        if (nrow(sc$C.train.out_d) > 0) {
          reg_Pi_train <- apply_projection_cache(sc$prep_train, eps_j)
          colnames(reg_Pi_train) <- colnames(C)
          reg_proj_W_d_train_j <- rbind(reg_proj_W_d_train_j, cbind_nn(reg_Pi_train, Xd_sub(sc$idx.train.out.d)))
          src_out_j <- c(src_out_j, match(sc$idx.train.out.d, idx.train))
        }

        if (nrow(sc$C.test.out_d) > 0) {
          reg_Pi_test <- apply_projection_cache(sc$prep_test, eps_j)
          colnames(reg_Pi_test) <- colnames(C)

          W_tilde_list[[j]][sc$idx.test.out.d, ] <- as.matrix(cbind_nn(reg_Pi_test, Xd_sub(sc$idx.test.out.d)))

          diff.mat        <- reg_Pi_test - sc$C.test.out_d
          dist_V_d        <- sqrt(rowSums((diff.mat %*% Vmat_k) * diff.mat))

          dist_V_list[[j]][sc$idx.test.out.d] <- dist_V_d

          reg_proj_W_d_test_j <- rbind(reg_proj_W_d_test_j, cbind_nn(reg_Pi_test, Xd_sub(sc$idx.test.out.d)))
          diff.test.out.j <- c(diff.test.out.j, sc$L_d * dist_V_d)
        }
      }
      
      Q_reg_proj_j      <- numeric(0)
      r_out_available_j <- FALSE
      r_out_j           <- numeric(0)
      
      if (length(idx.test.out) > 0 && nrow(reg_proj_W_d_test_j) > 0) {
        colnames(reg_proj_W_d_test_j) <- colnames_W
        Q_reg_proj_j <- predict_Q_eff(Q_fit, reg_proj_W_d_test_j)
      }
      
      # Outside density-ratio classifier. If fewer than MIN_OUT_CLASS training
      # policy values are outside H, the existing skip rule records the event
      # and omits augmentation. Candidate failures instead trigger guarded
      # selection. Failure of every candidate stops this replication.
      MIN_OUT_CLASS <- 5L
      if (method != "OR" && length(idx.test.out) > 0 &&
          nrow(reg_proj_W_d_train_j) >= MIN_OUT_CLASS) {
        # Each anchor is grouped with its source observation in the classifier's
        # cross-validation, and the exposures are exempt from the glmnet penalty,
        # exactly as for r_in in train_lambda (2026-09-10).
        data_0    <- as.data.frame(cbind(A[idx.train, , drop = FALSE], make_X_df(idx.train), Lambda = 0L, grp = seq_along(idx.train)))
        data_1    <- as.data.frame(cbind(reg_proj_W_d_train_j, Lambda = 1L, grp = src_out_j))
        augmented <- stats::na.omit(rbind(data_0, data_1))
        newdata_rg <- as.data.frame(cbind(A[idx.test,,drop=FALSE], make_X_df(idx.test), grp = seq_along(idx.test)))
        lib_rg <- force_exposure_library(classification_library,
                                         setdiff(names(augmented), c("Lambda", "grp")),
                                         names(data_0)[seq_len(ncol(A))])

        rg_fit <- tryCatch(
          fit_classifier(augmented, target = "Lambda", library = lib_rg, group = "grp",
                         prediction_data = newdata_rg),
          error = function(e) {
            diagnostics$r_out_fit_failures <<- diagnostics$r_out_fit_failures + 1L
            e$message <- sprintf("Fold %d, epsilon %d: %s", k, j, conditionMessage(e))
            stop(e)
          })
        if (!is.null(rg_fit)) {
          u_hat  <- predict_prob(rg_fit, newdata_rg)
          u_hat  <- pmin(pmax(u_hat, prob_clip), 1 - prob_clip)
          r_out_j <- u_hat / (1 - u_hat)
          r_out_available_j <- TRUE
          classifier_audit[[length(classifier_audit) + 1L]] <- list(
            type = "outside", fold = k, epsilon_index = j,
            fit = rg_fit$classifier_audit)
        }
      } else if (method != "OR" && length(idx.test.out) > 0 &&
                 nrow(reg_proj_W_d_train_j) < MIN_OUT_CLASS) {
        diagnostics$r_out_small_class_events <-
          diagnostics$r_out_small_class_events + 1L
      }
      
      if (method == "OR") {
        r_in_hat <- rep(0, length(idx.test))
        r_out_j  <- rep(0, length(idx.test))
      }
      if (!r_out_available_j) {
        r_out_j <- rep(0, length(idx.test))
      }
      
      r_in_global[idx.test]     <- r_in_hat
      r_out_global[idx.test, j] <- r_out_j
      
      # EIF augmentation carries I(W_i in H): psi^in has the indicator on the
      # observed point (Theorem, general form), and the target of r_out, r^g,
      # vanishes outside H since im(g) is a subset of H, so it is zeroed there
      # too. For the full convex hull the indicator is identically 1 (no change);
      # for the trimmed HDR / CV it drops the residual correction at exactly the
      # low-density points where the estimated ratios are least stable.
      obs_in_ind  <- as.numeric(obs_in_test[idx.test])
      psi_l_local <- obs_in_ind * (r_in_hat + r_out_j) * (Y[idx.test] - Q_obs_all)
      psi_u_local <- psi_l_local
      
      local_in_mask <- idx.test %in% idx.test.in
      if (any(local_in_mask)) {
        in_order <- match(idx.test[local_in_mask], idx.test.in)
        psi_l_local[local_in_mask] <- psi_l_local[local_in_mask] + Q_d_in[in_order]
        psi_u_local[local_in_mask] <- psi_u_local[local_in_mask] + Q_d_in[in_order]
      }

      local_out_mask <- idx.test %in% idx.test.out
      if (!positivity && any(local_out_mask)) {
        out_order <- match(idx.test[local_out_mask], idx.test.out)
        psi_l_local[local_out_mask] <- psi_l_local[local_out_mask] + Q_reg_proj_j[out_order] - diff.test.out.j[out_order]
        psi_u_local[local_out_mask] <- psi_u_local[local_out_mask] + Q_reg_proj_j[out_order] + diff.test.out.j[out_order]
      }
      
      psi_l_mat[idx.test, j] <- psi_l_local
      psi_u_mat[idx.test, j] <- psi_u_local
      contr_psi_l_mat[idx.test, j] <- psi_l_local - Y[idx.test]
      contr_psi_u_mat[idx.test, j] <- psi_u_local - Y[idx.test]

      # Inside contribution alone, E[(Q(W^d) - Y) I(W^d in H)]: psi^in of
      # Theorem 1 minus Y on the inside event, with no anchor weight and no
      # outside bound. It does not depend on the displacement, so it is
      # stored once per fold (2026-09-10).
      if (j == 1L) {
        psi_in_local <- obs_in_ind * r_in_hat * (Y[idx.test] - Q_obs_all)
        if (any(local_in_mask)) psi_in_local[local_in_mask] <- psi_in_local[local_in_mask] + Q_d_in[in_order]
        contr_in_vec[idx.test] <- psi_in_local - Y[idx.test] * as.numeric(local_in_mask)
      }
    }

    diag_end <- unlist(diagnostics[names(diag_start)], use.names = TRUE)
    diag_fold[[k]] <- list(
      fold = k,
      n_train = length(idx.train),
      n_test = length(idx.test),
      n_test_inside = length(idx.test.in),
      n_test_outside = length(idx.test.out),
      Vmat = Vmat_k,
      L_q_vector = L_q_fold,
      event_counts = diag_end - diag_start
    )
  }

  if (any(!is.finite(psi_l_mat)) || any(!is.finite(psi_u_mat)) ||
      any(!is.finite(contr_psi_l_mat)) || any(!is.finite(contr_psi_u_mat))) {
    stop("ESTIMATOR_FAILURE: at least one influence-function contribution is non-finite.",
         call. = FALSE)
  }

  L_q_vector <- if (K_actual == 1L) {
    as.numeric(L_q_folds[1, ])
  } else {
    colMeans(L_q_folds)
  }
  
  # ── point estimates ──────────────────────────────────────────────────────────
  PI_l    <- colMeans(psi_l_mat,       na.rm = TRUE)
  PI_u    <- colMeans(psi_u_mat,       na.rm = TRUE)
  PI_contr_l    <- colMeans(contr_psi_l_mat, na.rm = TRUE)
  PI_contr_u    <- colMeans(contr_psi_u_mat, na.rm = TRUE)
  
  # ── fold-averaged variance ──────────────────────────────────────────────────
  sigma_l <- numeric(J)
  sigma_u <- numeric(J)
  sigma_contr_l <- numeric(J)
  sigma_contr_u <- numeric(J)
  
  # OR overwrites these with bootstrap SEs below, so only the EIF-based
  # (DR / fixed-epsilon) paths need the fold-averaged influence-function variance.
  if (method != "OR") {
    for (j in seq_len(J)) {
      var_l_folds <- tapply(psi_l_mat[, j], idx, var, na.rm = TRUE)
      var_u_folds <- tapply(psi_u_mat[, j], idx, var, na.rm = TRUE)
      var_contr_l_folds <- tapply(contr_psi_l_mat[, j], idx, var, na.rm = TRUE)
      var_contr_u_folds <- tapply(contr_psi_u_mat[, j], idx, var, na.rm = TRUE)

      sigma_l[j] <- sqrt(mean(var_l_folds, na.rm = TRUE))
      sigma_u[j] <- sqrt(mean(var_u_folds, na.rm = TRUE))
      sigma_contr_l[j] <- sqrt(mean(var_contr_l_folds, na.rm = TRUE))
      sigma_contr_u[j] <- sqrt(mean(var_contr_u_folds, na.rm = TRUE))
    }
  }

  # inside contribution: point estimate, fold-averaged SE, pointwise CI
  PI_in_contr    <- mean(contr_in_vec, na.rm = TRUE)
  sigma_in_contr <- if (method != "OR") sqrt(mean(tapply(contr_in_vec, idx, var, na.rm = TRUE), na.rm = TRUE)) else NA_real_
  CI_in_contr    <- PI_in_contr + c(-1, 1) * stats::qnorm(1 - alpha / 2) * sigma_in_contr / sqrt(sum(!is.na(contr_in_vec)))
  
  if (hard_proj) {
    # ════════════════════════════════════════════════════════════════════════════
    # Hard-projection mode: CI not available — return NA bounds + point estimate
    # ════════════════════════════════════════════════════════════════════════════
    D_boot <- D_boot_contr <- NULL
    q_hat <- q_hat_contr <- NA_real_
    CI_lower       <- NA_real_; CI_upper       <- NA_real_
    CI_contr_lower <- NA_real_; CI_contr_upper <- NA_real_
    CI_l_vec       <- NA_real_; CI_u_vec       <- NA_real_
    CI_contr_l_vec <- NA_real_; CI_contr_u_vec <- NA_real_
  } else if (method == "OR") {
    # ════════════════════════════════════════════════════════════════════════════
    # OR BOOTSTRAP
    # ════════════════════════════════════════════════════════════════════════════
    if (verbose) cat(sprintf("\n=== OR paired bootstrap (M=%d replicates) ===\n", M))
    
    boot_PI_l       <- matrix(NA_real_, nrow = M, ncol = J)
    boot_PI_u       <- matrix(NA_real_, nrow = M, ncol = J)
    boot_PI_contr_l <- matrix(NA_real_, nrow = M, ncol = J)
    boot_PI_contr_u <- matrix(NA_real_, nrow = M, ncol = J)
    if (is.null(L.vec) && is.null(Vmat_fixed)) {
      stop(paste(
        "The OR bootstrap cannot recalibrate L with fold-specific V matrices.",
        "Supply a fixed Vmat, a fixed L.vec, or use method='DR'."
      ))
    }
    metric_root_boot <- if (is.null(L.vec)) t(chol(Vmat_fixed)) else NULL
    str_coll_full   <- as.character(interaction(as.data.frame(strata_tbl_global), drop = FALSE))
    num_strata_full <- nrow(strata_tbl_global)
    
    for (m_boot in seq_len(M)) {
      b_idx <- sample.int(n, n, replace = TRUE)
      Y_b   <- Y[b_idx]
      W_b   <- W[b_idx, , drop = FALSE]
      
      colnames(W_b) <- colnames_W

      if (skip_Q_fit) {
        Q_fit_b <- NULL
      } else {
        Q_b_df <- cbind(as.data.frame(W_b), Y = Y_b)
        invisible(capture.output(suppressWarnings(suppressMessages(
          Q_fit_b <- mlr3superlearner::mlr3superlearner(
            data = Q_b_df, target = "Y",
            library = outcome_library, outcome_type = Q_type
          )
        ))))
      }

      predict_Q_b <- function(nd) {
        if (!is.null(Q_oracle)) {
          nd_mat <- as.matrix(nd); colnames(nd_mat) <- colnames_W
          return(as.numeric(Q_oracle(nd_mat)))
        }
        nd_df <- as.data.frame(nd)
        colnames(nd_df) <- colnames_W
        as.numeric(predict(Q_fit_b, nd_df))
      }
      
      if (is.null(L.vec)) {
        L_b <- numeric(num_strata_full)
        C_b            <- C[b_idx, , drop = FALSE]
        Xd_strat_b     <- Xd_strat[b_idx, , drop = FALSE]
        Xd_coll_b      <- as.character(interaction(as.data.frame(Xd_strat_b), drop = TRUE))
        for (dd in seq_len(num_strata_full)) {
          i_d <- which(Xd_coll_b == str_coll_full[dd])
          if (length(i_d) < 2) { L_b[dd] <- NA; next }
          C_sub <- as.matrix(C_b[i_d, , drop = FALSE])
          preds <- predict_Q_b(W_b[i_d, , drop = FALSE])
          num_d <- as.matrix(dist(preds, method = "manhattan"))
          den_d <- as.matrix(dist(C_sub %*% metric_root_boot, method = "euclidean"))
          den_d[den_d == 0] <- NA
          quants <- apply(num_d / den_d, 1, quantile, probs = q_Lip, na.rm = TRUE)
          L_b[dd] <- max(quants, na.rm = TRUE)
        }
      } else {
        L_b <- L.vec
      }
      
      for (j in seq_len(J)) {
        W_tilde_b <- W_tilde_list[[j]][b_idx, , drop = FALSE]
        preds     <- predict_Q_b(W_tilde_b)
        
        diff_j    <- L_b[stratum_id_vec[b_idx]] * dist_V_list[[j]][b_idx]
        
        psi_l_j <- preds - diff_j
        psi_u_j <- preds + diff_j
        
        boot_PI_l[m_boot, j]       <- mean(psi_l_j)
        boot_PI_u[m_boot, j]       <- mean(psi_u_j)
        boot_PI_contr_l[m_boot, j] <- mean(psi_l_j - Y_b)
        boot_PI_contr_u[m_boot, j] <- mean(psi_u_j - Y_b)
      }
    }
    
    se_l       <- apply(boot_PI_l,       2, sd, na.rm = TRUE)
    se_u       <- apply(boot_PI_u,       2, sd, na.rm = TRUE)
    se_contr_l <- apply(boot_PI_contr_l, 2, sd, na.rm = TRUE)
    se_contr_u <- apply(boot_PI_contr_u, 2, sd, na.rm = TRUE)
    
    sigma_l       <- se_l       * sqrt(n)
    sigma_u       <- se_u       * sqrt(n)
    sigma_contr_l <- se_contr_l * sqrt(n)
    sigma_contr_u <- se_contr_u * sqrt(n)
    
    if (uniform) {
      safe_se_l       <- ifelse(se_l       < 1e-12 | is.na(se_l), 1, se_l)
      safe_se_u       <- ifelse(se_u       < 1e-12 | is.na(se_u), 1, se_u)
      safe_se_contr_l <- ifelse(se_contr_l < 1e-12 | is.na(se_contr_l), 1, se_contr_l)
      safe_se_contr_u <- ifelse(se_contr_u < 1e-12 | is.na(se_contr_u), 1, se_contr_u)
      
      D_boot       <- numeric(M)
      D_boot_contr <- numeric(M)
      for (mb in seq_len(M)) {
        T_l       <- (boot_PI_l[mb, ]       - PI_l)       / safe_se_l
        T_u       <- (boot_PI_u[mb, ]       - PI_u)       / safe_se_u
        T_contr_l <- (boot_PI_contr_l[mb, ] - PI_contr_l) / safe_se_contr_l
        T_contr_u <- (boot_PI_contr_u[mb, ] - PI_contr_u) / safe_se_contr_u
        D_boot[mb]       <- max(pmax(T_l, -T_u))
        D_boot_contr[mb] <- max(pmax(T_contr_l, -T_contr_u))
      }
      q_hat       <- max(quantile(D_boot,       1 - alpha, na.rm = TRUE), 0)
      q_hat_contr <- max(quantile(D_boot_contr, 1 - alpha, na.rm = TRUE), 0)

      CI_lower       <- max(PI_l       - q_hat       * se_l)
      CI_upper       <- min(PI_u       + q_hat       * se_u)
      CI_contr_lower <- max(PI_contr_l - q_hat_contr * se_contr_l)
      CI_contr_upper <- min(PI_contr_u + q_hat_contr * se_contr_u)
      
      CI_l_vec       <- PI_l       - q_hat       * se_l
      CI_u_vec       <- PI_u       + q_hat       * se_u
      CI_contr_l_vec <- PI_contr_l - q_hat_contr * se_contr_l
      CI_contr_u_vec <- PI_contr_u + q_hat_contr * se_contr_u
    } else {
      D_boot <- D_boot_contr <- NULL
      delta_hat       <- abs(PI_u[1]       - PI_l[1])
      delta_hat_contr <- abs(PI_contr_u[1] - PI_contr_l[1])
      
      if (delta_hat < 1e-10) {
        q_hat <- qnorm(1 - alpha / 2)
      } else {
        q_hat <- calculate_crit_val_im(N = n, delta_hat = delta_hat, sigma_max = max(sigma_l[1], sigma_u[1]), alpha = alpha)
      }
      if (delta_hat_contr < 1e-10) {
        q_hat_contr <- qnorm(1 - alpha / 2)
      } else {
        q_hat_contr <- calculate_crit_val_im(N = n, delta_hat = delta_hat_contr, sigma_max = max(sigma_contr_l[1], sigma_contr_u[1]), alpha = alpha)
      }
      CI_lower       <- PI_l[1]       - q_hat       * se_l[1]
      CI_upper       <- PI_u[1]       + q_hat       * se_u[1]
      CI_contr_lower <- PI_contr_l[1] - q_hat_contr * se_contr_l[1]
      CI_contr_upper <- PI_contr_u[1] + q_hat_contr * se_contr_u[1]
      
      CI_l_vec       <- CI_lower
      CI_u_vec       <- CI_upper
      CI_contr_l_vec <- CI_contr_lower
      CI_contr_u_vec <- CI_contr_upper
    }
  } else if (uniform) {
    # ════════════════════════════════════════════════════════════════════════════
    # DR: Multiplier bootstrap
    # ════════════════════════════════════════════════════════════════════════════
    safe_sigma_l <- ifelse(sigma_l < 1e-12 | is.na(sigma_l), 1, sigma_l)
    safe_sigma_u <- ifelse(sigma_u < 1e-12 | is.na(sigma_u), 1, sigma_u)
    safe_sigma_contr_l <- ifelse(sigma_contr_l < 1e-12 | is.na(sigma_contr_l), 1, sigma_contr_l)
    safe_sigma_contr_u <- ifelse(sigma_contr_u < 1e-12 | is.na(sigma_contr_u), 1, sigma_contr_u)
    
    psi_l_s       <- sweep(sweep(psi_l_mat,       2, PI_l,         "-"), 2, safe_sigma_l,       "/")
    psi_u_s       <- sweep(sweep(psi_u_mat,       2, PI_u,         "-"), 2, safe_sigma_u,       "/")
    contr_psi_l_s <- sweep(sweep(contr_psi_l_mat, 2, PI_contr_l,   "-"), 2, safe_sigma_contr_l, "/")
    contr_psi_u_s <- sweep(sweep(contr_psi_u_mat, 2, PI_contr_u,   "-"), 2, safe_sigma_contr_u, "/")
    
    # Vectorized multiplier bootstrap: the per-replicate colSums(xi * psi) are a
    # single matrix product. Treat NAs as 0 (matching the previous na.rm=TRUE),
    # draw all multipliers at once, and form the J x M studentized arrays.
    psi_l_s[is.na(psi_l_s)]             <- 0
    psi_u_s[is.na(psi_u_s)]             <- 0
    contr_psi_l_s[is.na(contr_psi_l_s)] <- 0
    contr_psi_u_s[is.na(contr_psi_u_s)] <- 0

    if (boot_dist == "Rademacher") {
      Xi <- matrix(sample(c(-1, 1), n * M, replace = TRUE), nrow = n, ncol = M)
    } else {
      Xi <- matrix(rnorm(n * M), nrow = n, ncol = M)
    }
    T_l_all       <- crossprod(psi_l_s,       Xi) / sqrt(n)   # J x M
    T_u_all       <- crossprod(psi_u_s,       Xi) / sqrt(n)
    T_contr_l_all <- crossprod(contr_psi_l_s, Xi) / sqrt(n)
    T_contr_u_all <- crossprod(contr_psi_u_s, Xi) / sqrt(n)

    # max-max statistic for simultaneous (set) coverage over the epsilon grid
    D_boot       <- apply(pmax(T_l_all,       -T_u_all),       2, max)
    D_boot_contr <- apply(pmax(T_contr_l_all, -T_contr_u_all), 2, max)
    q_hat       <- max(quantile(D_boot,       1 - alpha, na.rm = TRUE), 0)
    q_hat_contr <- max(quantile(D_boot_contr, 1 - alpha, na.rm = TRUE), 0)

    CI_lower       <- max(PI_l       - q_hat       * sigma_l       / sqrt(n))
    CI_upper       <- min(PI_u       + q_hat       * sigma_u       / sqrt(n))
    CI_contr_lower <- max(PI_contr_l - q_hat_contr * sigma_contr_l / sqrt(n))
    CI_contr_upper <- min(PI_contr_u + q_hat_contr * sigma_contr_u / sqrt(n))
    
    CI_l_vec       <- PI_l       - q_hat       * sigma_l       / sqrt(n)
    CI_u_vec       <- PI_u       + q_hat       * sigma_u       / sqrt(n)
    CI_contr_l_vec <- PI_contr_l - q_hat_contr * sigma_contr_l / sqrt(n)
    CI_contr_u_vec <- PI_contr_u + q_hat_contr * sigma_contr_u / sqrt(n)
    
  } else {
    D_boot <- D_boot_contr <- NULL
    delta_hat       <- abs(PI_u[1]       - PI_l[1])
    delta_hat_contr <- abs(PI_contr_u[1] - PI_contr_l[1])
    
    if (delta_hat < 1e-10) {
      q_hat <- qnorm(1 - alpha / 2)
    } else {
      q_hat <- calculate_crit_val_im(N = sum(!is.na(psi_l_mat[, 1]) & !is.na(psi_u_mat[, 1])), delta_hat = delta_hat, sigma_max = max(sigma_l[1], sigma_u[1]), alpha = alpha)
    }
    
    if (delta_hat_contr < 1e-10) {
      q_hat_contr <- qnorm(1 - alpha / 2)
    } else {
      q_hat_contr <- calculate_crit_val_im(N = sum(!is.na(contr_psi_l_mat[, 1]) & !is.na(contr_psi_u_mat[, 1])), delta_hat = delta_hat_contr, sigma_max = max(sigma_contr_l[1], sigma_contr_u[1]), alpha = alpha)
    }
    
    CI_lower       <- PI_l[1]       - q_hat       * sigma_l[1]       / sqrt(n)
    CI_upper       <- PI_u[1]       + q_hat       * sigma_u[1]       / sqrt(n)
    CI_contr_lower <- PI_contr_l[1] - q_hat_contr * sigma_contr_l[1] / sqrt(n)
    CI_contr_upper <- PI_contr_u[1] + q_hat_contr * sigma_contr_u[1] / sqrt(n)
    
    CI_l_vec       <- CI_lower
    CI_u_vec       <- CI_upper
    CI_contr_l_vec <- CI_contr_lower
    CI_contr_u_vec <- CI_contr_upper
  }
  
  diagnostics$geometry_certified <- all(c(
    diagnostics$hull_failures,
    diagnostics$projection_failures
  ) == 0L)

  list(
    CI              = c(CI_lower, CI_upper),
    CI_contr        = c(CI_contr_lower, CI_contr_upper),
    q_hat           = q_hat,
    q_hat_contr     = q_hat_contr,
    CI_l_vec        = CI_l_vec,
    CI_u_vec        = CI_u_vec,
    CI_contr_l_vec  = CI_contr_l_vec,
    CI_contr_u_vec  = CI_contr_u_vec,
    PI_l            = PI_l,
    PI_u            = PI_u,
    PI_contr_l      = PI_contr_l,
    PI_contr_u      = PI_contr_u,
    sigma_l         = sigma_l,
    sigma_u         = sigma_u,
    sigma_contr_l   = sigma_contr_l,
    sigma_contr_u   = sigma_contr_u,
    eps.grid        = eps.grid,
    D_boot          = D_boot,
    D_boot_contr    = D_boot_contr,
    diag_fold       = diag_fold,
    diagnostics     = diagnostics,
    classifier_audit = classifier_audit,
    geom            = geom,
    Vmat            = Vmat_fixed,
    Vmat_folds      = Vmat_folds,
    L_q_vector      = L_q_vector,
    L_q_folds       = L_q_folds,
    rho             = rho,
    prop_outside    = n_outside_total / n,
    prob_clip       = prob_clip,
    PI_in_contr     = PI_in_contr,
    sigma_in_contr  = sigma_in_contr,
    CI_in_contr     = CI_in_contr,
    contr_in_vec    = contr_in_vec,
    r_in_global     = r_in_global,
    r_out_global_j1 = r_out_global[, 1],
    dist_V_list     = dist_V_list,
    stratum_id_vec  = stratum_id_vec
  )
}
