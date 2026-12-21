# =============================================================================
# trimmed_mtp.R
# Density-trimmed standard MTP estimator.
#
# The standard MTP one-step estimator evaluates the fitted outcome regression at
# every policy-generated value, including those with little or no support. The
# trimming estimator keeps the same construction but restricts attention to the
# policy-generated values whose estimated observed density (KDE of the
# continuous variables C = (A, X_C) within each stratum of X_D, fitted on the
# training fold) exceeds a threshold. The threshold is the t-quantile of the
# fitted density at the training points, so a fraction t of the observed sample
# is treated as unsupported; t = 0 reproduces the standard MTP estimator.
#
# Target of the trimmed estimator (for the contrast tau = E[Y(A^d) - Y]):
#     tau_S = E[ Y(A^d) - Y | W^d in S ],   S = { density >= threshold },
# i.e. the effect in the subpopulation whose shifted value is adequately
# supported. This "moves the goalposts": tau_S differs from tau^d unless the
# effect is constant, so relative to tau^d the estimator carries identification
# bias but has no identification width and a stable variance. Its uncentered
# influence function is the standard MTP one restricted to S,
#     phi_i = { r_in(W_i)(Y_i - Q(W_i)) I(W_i in S) + (Q(W_i^d) - Y_i) I(W_i^d in S)
#               - tau_S I(W_i^d in S) } / P(W^d in S),
# which the normal-based CI below uses. The unnormalised inside contrast
# E[(Y(A^d) - Y) I(W^d in S)] is returned as well (est_in).
#
# Nuisance fits mirror reg_proj_PI (R/partial_id.R): the same Super Learner
# outcome library and the same classification-based density ratio. The ratio is
# fitted once per trim level on the policy values that fall in the trimming set,
# so its mass is P(W^d in S), while the outcome regression is shared across trim
# levels. Cross-fitting uses K folds; with CV = FALSE everything is fit and
# evaluated on the full sample.
#
# Requires R/partial_id.R (and through it R/density_ratio.R and R/kde.R) to be
# sourced first: enumerate_strata, row_to_xd_level, mask_for_xd_level,
# train_lambda, predict_lambda, kde_gaussian_fit, kde_gaussian_predict.
# =============================================================================

trimmed_mtp <- function(
    Y, A, Xc = NULL, Xd = NULL, d_fun,
    trim_levels = c(0, 0.01, 0.05, 0.10, 0.20),
    CV = TRUE, K = 5, alpha = 0.05,
    method = c("DR", "OR"),
    prob_clip = 1e-3,
    outcome_library = c("glm_int", "earth", "glm", "cv_glmnet", "gam"),
    classification_library = c("cv_glmnet", "bart", "earth"),
    Q_oracle = NULL,
    density_oracle = NULL,
    threshold_oracle = NULL,
    keep_if = FALSE,
    verbose = FALSE
) {
  method      <- match.arg(method)
  trim_levels <- sort(unique(as.numeric(trim_levels)))
  stopifnot(all(trim_levels >= 0), all(trim_levels < 1))
  # Oracle trimming set (simulation benchmark). density_oracle(C, lev) returns
  # the true conditional density of the continuous coordinates at the rows of C
  # in stratum lev, and threshold_oracle(lev, t) returns the population
  # t-quantile of that density under the observed law. Together they make S the
  # true (1 - t) highest density region, so the estimator targets tau_S exactly
  # and the kernel estimate of the set is taken out of the comparison.
  if (xor(is.null(density_oracle), is.null(threshold_oracle)))
    stop("density_oracle and threshold_oracle must be supplied together.")
  oracle_S <- !is.null(density_oracle)

  cbind_nn <- function(...) {
    args <- Filter(Negate(is.null), list(...))
    if (length(args) == 0L) return(NULL)
    if (length(args) == 1L) return(args[[1L]])
    do.call(cbind, args)
  }
  A   <- as.matrix(A)
  A_d <- as.matrix(d_fun(A, Xc, Xd))
  if (!all(dim(A_d) == dim(A))) stop("d_fun must return one policy row per input row.")
  W   <- cbind_nn(A, Xc, Xd)
  W_d <- cbind_nn(A_d, Xc, Xd)
  C   <- as.matrix(cbind_nn(A, Xc))
  C_d <- as.matrix(cbind_nn(A_d, Xc))
  n   <- nrow(W)
  colnames_W <- make.names(colnames(W))

  is_binary <- all(Y %in% c(0, 1))
  Q_type    <- if (is_binary) "binomial" else "continuous"

  Xd_strat   <- if (is.null(Xd)) data.frame(.stratum = rep(1L, n)) else as.data.frame(Xd)
  strata_tbl <- enumerate_strata(Xd_strat)
  n_strata   <- nrow(strata_tbl)

  make_X_df <- function(rows) {
    if (!is.null(Xc) && !is.null(Xd))
      cbind(as.data.frame(Xc[rows, , drop = FALSE]), as.data.frame(Xd)[rows, , drop = FALSE])
    else if (!is.null(Xc))
      as.data.frame(Xc[rows, , drop = FALSE])
    else if (!is.null(Xd))
      as.data.frame(Xd)[rows, , drop = FALSE]
    else NULL
  }
  predict_Q <- function(fit, newdata) {
    if (!is.null(Q_oracle)) {
      nd_mat <- as.matrix(newdata); colnames(nd_mat) <- colnames_W
      return(as.numeric(Q_oracle(nd_mat)))
    }
    nd <- as.data.frame(newdata); colnames(nd) <- colnames_W
    as.numeric(predict(fit, nd))
  }

  if (!CV) { idx <- rep(1L, n); K_actual <- 1L } else {
    idx <- sample(rep(seq_len(K), length.out = n)); K_actual <- K
  }

  n_t        <- length(trim_levels)
  num_mat    <- matrix(NA_real_, n, n_t)   # per-unit numerator IF contributions
  den_mat    <- matrix(NA_real_, n, n_t)   # I(W^d in S)
  obs_in_mat <- matrix(NA,       n, n_t)   # I(W in S)
  r_in_all     <- rep(NA_real_, n)            # t = 0 column, kept for reporting
  r_in_mat_all <- matrix(NA_real_, n, n_t)    # one fitted ratio per trim level
  thresholds <- array(NA_real_, dim = c(K_actual, n_strata, n_t))

  for (k in seq_len(K_actual)) {
    idx.train <- if (!CV) seq_len(n) else which(idx != k)
    idx.test  <- if (!CV) seq_len(n) else which(idx == k)

    # ---- outcome regression ---------------------------------------------
    Q_fit <- NULL
    if (is.null(Q_oracle)) {
      X_Q_train <- as.data.frame(W[idx.train, , drop = FALSE]); colnames(X_Q_train) <- colnames_W
      Q_train_df <- cbind(X_Q_train, Y = Y[idx.train])
      invisible(capture.output(suppressWarnings(suppressMessages(
        Q_fit <- mlr3superlearner::mlr3superlearner(
          data = Q_train_df, target = "Y",
          library = outcome_library, outcome_type = Q_type
        )
      ))))
    }
    Q_obs <- predict_Q(Q_fit, W[idx.test,   , drop = FALSE])
    Q_d   <- predict_Q(Q_fit, W_d[idx.test, , drop = FALSE])

    # ---- density thresholds, stratum by stratum ---------------------------
    in_S_obs     <- matrix(TRUE, length(idx.test),  n_t)
    in_S_d       <- matrix(TRUE, length(idx.test),  n_t)
    in_S_train_d <- matrix(TRUE, length(idx.train), n_t)   # training policy values in S_j
    for (d in seq_len(n_strata)) {
      lev     <- row_to_xd_level(strata_tbl[d, , drop = FALSE])
      tr_mask <- mask_for_xd_level(Xd_strat[idx.train, , drop = FALSE], lev)
      te_mask <- mask_for_xd_level(Xd_strat[idx.test,  , drop = FALSE], lev)
      if (!any(te_mask) || !any(tr_mask)) next
      C_tr <- C[idx.train[tr_mask], , drop = FALSE]
      p    <- ncol(C_tr)
      if (!oracle_S && nrow(C_tr) < p + 2) next   # too few points to trim: keep all
      C_te   <- C[idx.test[te_mask],   , drop = FALSE]
      C_te_d <- C_d[idx.test[te_mask], , drop = FALSE]
      C_tr_d <- C_d[idx.train[tr_mask], , drop = FALSE]
      if (oracle_S) {
        dens_tr   <- NULL
        dens_tr_d <- as.numeric(density_oracle(C_tr_d, lev))
        dens_obs  <- as.numeric(density_oracle(C_te,   lev))
        dens_d    <- as.numeric(density_oracle(C_te_d, lev))
      } else if (p <= 6) {
        fit       <- ks::kde(C_tr)
        dens_tr   <- as.numeric(predict(fit, x = C_tr))
        dens_tr_d <- as.numeric(predict(fit, x = C_tr_d))
        dens_obs  <- as.numeric(predict(fit, x = C_te))
        dens_d    <- as.numeric(predict(fit, x = C_te_d))
      } else {
        fit       <- kde_gaussian_fit(C_tr)
        dens_tr   <- as.numeric(kde_gaussian_predict(fit, C_tr,   log = FALSE))
        dens_tr_d <- as.numeric(kde_gaussian_predict(fit, C_tr_d, log = FALSE))
        dens_obs  <- as.numeric(kde_gaussian_predict(fit, C_te,   log = FALSE))
        dens_d    <- as.numeric(kde_gaussian_predict(fit, C_te_d, log = FALSE))
      }
      for (j in seq_len(n_t)) {
        tj    <- trim_levels[j]
        c_hat <- if (tj <= 0) -Inf
                 else if (oracle_S) as.numeric(threshold_oracle(lev, tj))
                 else as.numeric(stats::quantile(dens_tr, probs = tj))
        thresholds[k, d, j]      <- c_hat
        in_S_obs[te_mask, j]     <- dens_obs  >= c_hat
        in_S_d[te_mask, j]       <- dens_d    >= c_hat
        in_S_train_d[tr_mask, j] <- dens_tr_d >= c_hat
      }
    }

    # ---- density ratio, one classifier per trim level ----------------------
    # The residual weight of the trimmed functional is f^d(w) I(w in S)/f(w),
    # whose mass is P(W^d in S). Training on every policy value and applying the
    # indicator afterwards estimates the untrimmed ratio, so the weights that
    # survive keep the level of the whole policy and are too heavy: in CHAMACOS
    # their mass was 0.84 against the required 0.70 at t = 0.05 (2026-09-10).
    r_in_mat <- matrix(0, length(idx.test), n_t)
    if (method != "OR") {
      for (j in seq_len(n_t)) {
        idx_j <- which(in_S_train_d[, j])
        if (!length(idx_j)) next
        lambda_fit <- train_lambda(
          A  = A[idx.train, , drop = FALSE],
          Xc = if (!is.null(Xc)) Xc[idx.train, , drop = FALSE] else NULL,
          Xd = if (!is.null(Xd)) as.data.frame(Xd)[idx.train, , drop = FALSE] else NULL,
          d_fun = d_fun, idx = idx_j,
          classification_method = classification_library
        )
        r_in_mat[, j] <- predict_lambda(lambda_fit, A_new = A[idx.test, , drop = FALSE],
                                        X_new = make_X_df(idx.test), prob_clip = prob_clip)
      }
    }
    r_in_all[idx.test]       <- r_in_mat[, 1]
    r_in_mat_all[idx.test, ] <- r_in_mat

    for (j in seq_len(n_t)) {
      num_mat[idx.test, j]    <- r_in_mat[, j] * (Y[idx.test] - Q_obs) * in_S_obs[, j] +
                                 (Q_d - Y[idx.test]) * in_S_d[, j]
      den_mat[idx.test, j]    <- as.numeric(in_S_d[, j])
      obs_in_mat[idx.test, j] <- in_S_obs[, j]
    }
    if (verbose)
      cat(sprintf("fold %d: n_test=%d, max r_in=%.1f, kept at largest t: %.1f%%\n",
                  k, length(idx.test), max(r_in_mat), 100 * mean(in_S_d[, n_t])))
  }

  # ---- aggregate ---------------------------------------------------------
  z        <- stats::qnorm(1 - alpha / 2)
  p_S      <- colMeans(den_mat)
  m_num    <- colMeans(num_mat)
  est_cond <- ifelse(p_S > 0, m_num / p_S, NA_real_)
  phi_cond <- sweep(num_mat, 2, est_cond, "-") * 0 + num_mat -
              sweep(den_mat, 2, est_cond, "*")
  phi_cond <- sweep(phi_cond, 2, p_S, "/")
  se_cond  <- apply(phi_cond, 2, stats::sd) / sqrt(n)
  se_in    <- apply(num_mat, 2, stats::sd) / sqrt(n)

  table <- data.frame(
    t        = trim_levels,
    p_S      = p_S,
    n_S      = colSums(den_mat),
    prop_obs_trimmed = 1 - colMeans(obs_in_mat),
    est      = est_cond,
    se       = se_cond,
    ci_l     = est_cond - z * se_cond,
    ci_u     = est_cond + z * se_cond,
    est_in   = m_num,
    se_in    = se_in,
    ci_in_l  = m_num - z * se_in,
    ci_in_u  = m_num + z * se_in
  )
  rownames(table) <- NULL

  list(
    table       = table,
    trim_levels = trim_levels,
    r_in        = r_in_all,
    r_in_mat    = r_in_mat_all,
    # per-unit uncentered contrast influence values, one column per trim level;
    # column for t = 0 is the standard MTP estimator's (2026-09-09, diagnostic)
    num_mat     = if (keep_if) num_mat else NULL,
    den_mat     = if (keep_if) den_mat else NULL,
    thresholds  = thresholds,
    folds       = idx,
    method      = method,
    alpha       = alpha,
    n           = n
  )
}
