# =============================================================================
# Simulation Data Generation (no continuous covariates)
# =============================================================================
# Setting:
#   O = (Y, A, X_D) where
#   A = (A1, A2)^T  : bivariate continuous treatment
#   X_D in {0, 1}   : binary covariate only
#   Y in R           : continuous outcome
#
# A | X_D ~ location model with group-specific correlation
# Positivity violation driven by:
#   - group-specific mean shift (delta)
#   - group-specific correlation (rho_0 vs rho_1)
#   - tail behavior (Gaussian vs t_3)
# =============================================================================

library(MASS)      # mvrnorm
library(mvtnorm)   # rmvt
library(dplyr)

# =============================================================================
# 1. Parameters
# =============================================================================

# Group-specific covariance matrices
rho_0 <- 0.2
rho_1 <- 0.9

# Treatment dimension. P_DIM=2 reproduces the original bivariate design exactly;
# P_DIM=4,8 give the higher-dimensional arm. Equicorrelation stays positive
# definite for any p at rho=0.9.
P_DIM <- as.integer(Sys.getenv("P_DIM", "2"))
stopifnot(P_DIM >= 2, P_DIM %% 2 == 0)

equicor <- function(rho, p) (1 - rho) * diag(p) + rho * matrix(1, p, p)

Sigma_XD <- list(
  "0" = equicor(rho_0, P_DIM),
  "1" = equicor(rho_1, P_DIM)
)

# Coordinate weights. k_p = sqrt(2/p) holds the global Lipschitz constants FIXED
# as p grows, so coverage differences across p reflect geometry, not a changing
# constant. At p=2, k_p=1 and every model below reduces to the original.
K_P     <- sqrt(2 / P_DIM)
ODD_J   <- seq_len(P_DIM) %% 2 == 1
BETA_J  <- ifelse(ODD_J, 0.6, 0.5) * K_P     # linear slopes
GAM0_J  <- ifelse(ODD_J, 0.4, 0.3) * K_P     # curvature, X_D = 0
GAM1_J  <- ifelse(ODD_J, 0.4, 0.5) * K_P     # curvature, X_D = 1

# Conditional mean: mu(X_D; delta) = (2 + delta*X_D, 2 + delta*X_D)^T
mu_A <- function(X_D, delta) {
  m <- 5 + delta * X_D
  matrix(rep(m, P_DIM), ncol = P_DIM)
}

# DGP specifications
# log_var_scale controls the log-space variance for lognormal; relative sd in
# original scale is ≈ sqrt(log_var_scale), so 0.05 → ~22% relative sd, matching
# the relative spread of DGP2 (unit variance around mean 5).
dgp_params <- list(
  DGP1 = list(delta = 1.5,  dist = "truncnorm", df = NULL,
              trunc_lower = c(4, rep(-Inf, 100)),
              label = "Truncated normal, A1>=4, delta=1.5 (hard lower bound)"),
  DGP2 = list(delta = 1.5,  dist = "normal", df = NULL,
              label = "Normal, delta=1.5 (strong separation)"),
  DGP3 = list(delta = 1.5,  dist = "t",      df = 5,
              label = "t_5, delta=1.5 (heavy tail + strong separation)")
)

# Outcome models — two designs only:
#   Q1 = purely linear baseline
#   Q2 = nonlinear "popular example", calibrated from Scenario II (Complex Model)
#        of Huang, Dong, Lin & Antonelli (2026, arXiv:2604.23534): a cross-product
#        exposure synergy (W1*W2) plus a covariate-by-exposure interaction (X1*W1).
# Treatments are centered at 5 (the X_D=0 group mean) so interactions are
# interpretable and bounded over the working support A in [3, 9]^2 (a in [-2, 4]^2).

# Q1: Purely ADDITIVE linear — NO A x X_D interaction (X_D is a level shift only).
#     This is the correctly-specified baseline for the additive library (glm/earth/
#     gam) so estimated-Q should match oracle-Q. Same slopes in both strata =>
#   dQ1/dA1 = 0.6 ; dQ1/dA2 = 0.5  (constant, identical across X_D => exact L*)
#   L*(X_D=0) = L*(X_D=1) = sqrt(0.6^2 + 0.5^2) = sqrt(0.61) ≈ 0.781
Q1 <- function(A, X_D) {
  Ac <- A - 5
  as.vector(Ac %*% BETA_J) + 0.5 * X_D   # L* = sqrt(0.61) for every p
}

# Q2: Nonlinear (Scenario II, rescaled). Keeps Q1's heterogeneous linear part,
#     then adds the two Scenario II nonlinear terms (rescaled to modest curvature
#     so the working-support Lipschitz constant stays near the linear regime):
#       + 0.1 * a1 * a2   (W1*W2 synergy; quadratic-in-X_D term is degenerate for
#                          binary X_D since X_D^2 = X_D, so it folds into the offset)
#       + 0.3 * X_D * a1  (X1*W1 effect modification)
#   dQ2/dA1 = 0.6 + 0.6*X_D + 0.1*a2 ; dQ2/dA2 = 0.5 + 0.2*X_D + 0.1*a1
#   Over a in [-2,4]^2 the gradient peaks at corner a=(4,4):
#   L*(X_D=0) = sqrt(1.0^2 + 0.9^2) = sqrt(1.81) ≈ 1.345
#   L*(X_D=1) = sqrt(1.6^2 + 1.1^2) = sqrt(3.77) ≈ 1.942   (ratio 1.44 ≈ linear)
#   NOTE: a bilinear Q is not globally Lipschitz; L* above is the Lipschitz
#   constant over the working box [3,9]^2 and grows if that box is widened.
Q2 <- function(A, X_D) {
  # Q2 is the deliberate misspecification arm and is defined for p = 2 only.
  stopifnot(ncol(A) == 2)
  a1 <- A[, 1] - 5
  a2 <- A[, 2] - 5
  (0.6 + 0.3 * X_D) * a1 +
    (0.5 + 0.2 * X_D) * a2 +
    0.5 * X_D +
    0.1 * a1 * a2 +     # exposure synergy (W1*W2)
    0.3 * X_D * a1      # covariate-by-exposure interaction (X1*W1)
}

# Q3: Nonlinear, GLOBALLY Lipschitz. Keeps Q1's linear backbone and adds
#     bounded-derivative sinusoidal curvature; additive-separable in (a1, a2),
#     so the global constant is exact:
#   dQ3/dA1 = 0.6 + 0.4*cos(a1)            in [0.2, 1.0]
#   dQ3/dA2 = 0.5 + (0.3 + 0.2*X_D)*cos(a2): X_D=0 in [0.2, 0.8]; X_D=1 in [0, 1.0]
#   Separability => sup_a ||grad|| = sqrt(sup g1'^2 + sup g2'^2), attained
#   coordinate-wise, with NO working-box qualifier:
#   L*(X_D=0) = sqrt(1.0^2 + 0.8^2) = sqrt(1.64) ≈ 1.281
#   L*(X_D=1) = sqrt(1.0^2 + 1.0^2) = sqrt(2)    ≈ 1.414
Q3 <- function(A, X_D) {
  Ac  <- A - 5
  lin <- as.vector(Ac %*% BETA_J)
  S   <- sin(Ac)
  # curvature weights depend on the stratum, so build per-row
  curv <- as.vector(S %*% GAM0_J) + X_D * as.vector(S %*% (GAM1_J - GAM0_J))
  lin + curv + 0.5 * X_D            # L*(0)=sqrt(1.64), L*(1)=sqrt(2) for every p
}

outcome_models <- list(
  Q1 = list(fun = Q1, label = "Purely additive linear, L*=0.781 both strata (no A x X_D interaction)"),
  Q2 = list(fun = Q2, label = "Nonlinear (Scenario II), L*(0)≈1.345, L*(1)≈1.942 (synergy + effect mod.)"),
  Q3 = list(fun = Q3, label = "Nonlinear, globally Lipschitz, L*(0)≈1.281, L*(1)≈1.414 (sinusoidal, separable)")
)

# MTP: multiplicative shift
c_values  <- c(1.1, 1.2, 1.3, 1.4, 1.5)
n         <- 500
n_true    <- 100000
B         <- 1000
sigma_eps <- 0.5

# =============================================================================
# 2. Generate one sample
# =============================================================================

generate_sample <- function(n, delta, dist = "normal", df = NULL,
                            trunc_lower = c(-Inf, -Inf), seed = NULL) {
  if (is.null(dist) || length(dist) == 0) dist <- "normal"
  if (!is.null(seed)) set.seed(seed)

  X_D    <- rbinom(n, size = 1, prob = 0.5)
  mu_mat <- mu_A(X_D, delta)
  A      <- matrix(NA, nrow = n, ncol = P_DIM)
  colnames(A) <- paste0("A", seq_len(P_DIM))

  for (grp in c(0, 1)) {
    idx <- which(X_D == grp)
    if (length(idx) == 0) next
    Sig <- Sigma_XD[[as.character(grp)]]
    n_g <- length(idx)
    mu_g <- mu_mat[idx[1], ]

    if (dist == "normal") {
      Z <- mvrnorm(n = n_g, mu = rep(0, P_DIM), Sigma = Sig)
      A[idx, ] <- mu_mat[idx, ] + Z
    } else if (dist == "t") {
      Z <- rmvt(n = n_g, sigma = Sig * (df - 2) / df, df = df)
      A[idx, ] <- mu_mat[idx, ] + Z
    } else if (dist == "truncnorm") {
      # Rejection sampling: draw from full bivariate normal, keep only
      # samples satisfying A1 >= trunc_lower[1] and A2 >= trunc_lower[2]
      collected <- matrix(nrow = 0, ncol = P_DIM)
      while (nrow(collected) < n_g) {
        batch <- mvrnorm(n = n_g * 2, mu = mu_g, Sigma = Sig)
        keep  <- Reduce(`&`, lapply(seq_len(P_DIM),
                    function(j) batch[, j] >= trunc_lower[j]))
        collected <- rbind(collected, batch[keep, , drop = FALSE])
      }
      A[idx, ] <- collected[seq_len(n_g), ]
    } else {
      stop("dist must be 'normal', 't', or 'truncnorm'")
    }
  }

  cbind(data.frame(X_D = X_D), as.data.frame(A))
}

# =============================================================================
# 3. Attach outcome and post-intervention treatment
# =============================================================================

attach_outcome <- function(df, Q_fun) {
  A    <- as.matrix(df[, paste0("A", seq_len(P_DIM))])
  df$Y <- Q_fun(A, df$X_D) + rnorm(nrow(df), 0, sigma_eps)
  df
}

attach_intervention <- function(df, c_val, which_expose = 1) {
  # which_expose: index/indices of exposures to shift (default: first only)
  df$A1d <- df$A1
  df$A2d <- df$A2
  if (1 %in% which_expose) df$A1d <- c_val * df$A1
  if (2 %in% which_expose) df$A2d <- c_val * df$A2
  df
}

# =============================================================================
# 4. Convex hull membership in (A1, A2) per X_D group
# =============================================================================

# Cross-product sign test for points inside a convex polygon
point_in_hull <- function(hull_verts, test_pts) {
  m      <- nrow(hull_verts)
  inside <- rep(TRUE, nrow(test_pts))
  for (i in seq_len(m)) {
    j     <- i %% m + 1
    dx    <- hull_verts[j, 1] - hull_verts[i, 1]
    dy    <- hull_verts[j, 2] - hull_verts[i, 2]
    cross <- dx * (test_pts[, 2] - hull_verts[i, 2]) -
      dy * (test_pts[, 1] - hull_verts[i, 1])
    inside <- inside & (cross >= 0)
  }
  inside
}

check_in_hull_2d <- function(df) {
  in_hull <- rep(FALSE, nrow(df))
  for (grp in c(0, 1)) {
    idx <- which(df$X_D == grp)
    if (length(idx) < 3) next
    obs_pts    <- as.matrix(df[idx, paste0("A", seq_len(P_DIM))])
    test_pts   <- as.matrix(df[idx, c("A1d", "A2d")])
    ch_idx     <- chull(obs_pts)
    # chull() returns clockwise order; reverse to counter-clockwise
    # so the cross-product sign test works correctly
    hull_verts <- obs_pts[rev(ch_idx), , drop = FALSE]
    in_hull[idx] <- point_in_hull(hull_verts, test_pts)
  }
  in_hull
}

# =============================================================================
# 5. True tau^d via Monte Carlo
# =============================================================================

compute_true_tau <- function(delta, dist, df_t = NULL, c_val, Q_fun,
                             n_mc = n_true, seed = 1,
                             which_expose = 1,
                             trunc_lower = c(-Inf, -Inf)) {
  set.seed(seed)
  df_mc <- generate_sample(n_mc, delta = delta, dist = dist, df = df_t,
                           trunc_lower = trunc_lower)
  A_obs <- as.matrix(df_mc[, paste0("A", seq_len(P_DIM))])
  A_int <- A_obs
  if (1 %in% which_expose) A_int[, 1] <- c_val * A_int[, 1]
  if (2 %in% which_expose) A_int[, 2] <- c_val * A_int[, 2]
  mean(Q_fun(A_int, df_mc$X_D)) - mean(Q_fun(A_obs, df_mc$X_D))
}

# =============================================================================
# 5b. True population HDR hull (for oracle_H method)
#     Uses the known analytical density instead of MC + KDE.
# =============================================================================

eval_true_density <- function(x, mu, Sig, dist, df_t = NULL,
                              trunc_lower = c(-Inf, -Inf)) {
  x <- as.matrix(x)
  if (dist == "normal") {
    mvtnorm::dmvnorm(x, mean = mu, sigma = Sig)
  } else if (dist == "t") {
    sigma_t <- Sig * (df_t - 2) / df_t
    mvtnorm::dmvt(x, delta = mu, sigma = sigma_t, df = df_t, log = FALSE)
  } else if (dist == "truncnorm") {
    dens <- mvtnorm::dmvnorm(x, mean = mu, sigma = Sig)
    in_region <- (x[, 1] >= trunc_lower[1]) & (x[, 2] >= trunc_lower[2])
    dens[!in_region] <- 0
    dens
  } else {
    stop(sprintf("eval_true_density: unknown dist '%s'", dist))
  }
}

compute_true_H <- function(delta, dist, df_t = NULL,
                           n_mc = 100000, seed = 99999,
                           trunc_lower = c(-Inf, -Inf),
                           est_method = "Hull",
                           hdr_alpha = 0.01, hdr_M = 500) {
  strata <- c(0, 1)
  H_list <- vector("list", length(strata))
  hdr_prob <- 1 - hdr_alpha
  d_dim    <- 2

  for (i in seq_along(strata)) {
    grp <- strata[i]
    Sig <- Sigma_XD[[as.character(grp)]]
    mu  <- mu_A(grp, delta)[1, ]

    sd_val <- sqrt(max(diag(Sig)))
    k_range <- if (dist == "t") 8 else 5
    x_lo <- mu[1] - k_range * sd_val
    x_hi <- mu[1] + k_range * sd_val
    y_lo <- mu[2] - k_range * sd_val
    y_hi <- mu[2] + k_range * sd_val

    if (dist == "truncnorm") {
      x_lo <- max(x_lo, trunc_lower[1])
      y_lo <- max(y_lo, trunc_lower[2])
    }

    # --- HDR threshold from fine grid ---
    n_grid <- 300
    gx <- seq(x_lo, x_hi, length.out = n_grid)
    gy <- seq(y_lo, y_hi, length.out = n_grid)
    grid <- expand.grid(A1 = gx, A2 = gy)
    grid$density <- eval_true_density(as.matrix(grid), mu, Sig, dist, df_t, trunc_lower)

    dx   <- (x_hi - x_lo) / (n_grid - 1)
    dy   <- (y_hi - y_lo) / (n_grid - 1)
    cell <- dx * dy

    ord       <- order(grid$density, decreasing = TRUE)
    dens_sort <- grid$density[ord]
    cum_prob  <- cumsum(dens_sort * cell)
    total_mass <- tail(cum_prob, 1)
    cum_frac   <- cum_prob / total_mass
    idx_thresh <- which(cum_frac >= hdr_prob)[1]
    c_hat <- if (is.na(idx_thresh)) min(dens_sort[dens_sort > 0]) else dens_sort[idx_thresh]

    # --- Ray shooting from mode ---
    center <- mu
    if (dist == "truncnorm") {
      center[1] <- max(center[1], trunc_lower[1])
      center[2] <- max(center[2], trunc_lower[2])
    }

    set.seed(seed + i)
    dirs <- matrix(rnorm(hdr_M * d_dim), nrow = hdr_M)
    dirs <- dirs / sqrt(rowSums(dirs^2))
    t_max <- k_range * sd_val * 1.5

    n_ray <- 80
    boundary <- matrix(NA_real_, nrow = hdr_M, ncol = d_dim)
    found    <- logical(hdr_M)

    for (j_dir in seq_len(hdr_M)) {
      u <- dirs[j_dir, ]
      t_grid <- seq(0, t_max, length.out = n_ray)
      pts <- sweep(outer(t_grid, u), 2, center, "+")
      dens_ray <- eval_true_density(pts, mu, Sig, dist, df_t, trunc_lower)
      vals <- dens_ray - c_hat

      idx_neg <- which(vals <= 0)
      if (length(idx_neg) == 0 || min(idx_neg) == 1L) next
      ki   <- min(idx_neg)
      t_lo <- t_grid[ki - 1]; t_hi <- t_grid[ki]

      root <- tryCatch(
        uniroot(function(t) {
          pt <- matrix(center + t * u, nrow = 1)
          eval_true_density(pt, mu, Sig, dist, df_t, trunc_lower) - c_hat
        }, interval = c(t_lo, t_hi), tol = 1e-8)$root,
        error = function(e) NA_real_
      )
      if (is.na(root)) next
      boundary[j_dir, ] <- center + root * u
      found[j_dir] <- TRUE
    }

    # --- For truncnorm: add boundary points along truncation edges ---
    if (dist == "truncnorm") {
      edge_pts <- matrix(nrow = 0, ncol = d_dim)
      if (is.finite(trunc_lower[1])) {
        a2_seq <- seq(y_lo, y_hi, length.out = 500)
        pts_edge <- cbind(trunc_lower[1], a2_seq)
        dens_edge <- eval_true_density(pts_edge, mu, Sig, dist, df_t, trunc_lower)
        inside <- dens_edge >= c_hat
        if (any(inside)) {
          a2_inside <- a2_seq[inside]
          edge_pts <- rbind(edge_pts,
                            cbind(trunc_lower[1], seq(min(a2_inside), max(a2_inside), length.out = 50)))
        }
      }
      if (is.finite(trunc_lower[2])) {
        a1_seq <- seq(x_lo, x_hi, length.out = 500)
        pts_edge <- cbind(a1_seq, trunc_lower[2])
        dens_edge <- eval_true_density(pts_edge, mu, Sig, dist, df_t, trunc_lower)
        inside <- dens_edge >= c_hat
        if (any(inside)) {
          a1_inside <- a1_seq[inside]
          edge_pts <- rbind(edge_pts,
                            cbind(seq(min(a1_inside), max(a1_inside), length.out = 50), trunc_lower[2]))
        }
      }
      if (nrow(edge_pts) > 0) {
        boundary <- rbind(boundary[found, , drop = FALSE], edge_pts)
        found <- rep(TRUE, nrow(boundary))
      }
    }

    bp <- boundary[found, , drop = FALSE]
    if (nrow(bp) >= d_dim + 2) {
      H_list[[i]] <- get_Ab_from_convhulln(bp)
    } else {
      warning(sprintf("Stratum %d: true HDR boundary too few points (%d), falling back to MC hull.",
                      i, nrow(bp)))
      set.seed(seed)
      df_mc <- generate_sample(n_mc, delta = delta, dist = dist, df = df_t,
                               trunc_lower = trunc_lower)
      C_g <- as.matrix(df_mc[df_mc$X_D == grp, paste0("A", seq_len(P_DIM))])
      H_list[[i]] <- get_Ab_from_convhulln(C_g)
    }

    cat(sprintf("  Stratum %d: HDR boundary %d pts, %d facets, c_hat=%.6f, total_mass=%.4f\n",
                grp, nrow(bp), nrow(H_list[[i]]$A), c_hat, total_mass))
  }
  H_list
}

# =============================================================================
# 6. Overlap ratio
# =============================================================================

compute_p_H <- function(df) {
  in_h <- check_in_hull_2d(df)
  list(
    overall  = mean(in_h),
    by_group = tapply(in_h, df$X_D, mean),
    in_hull  = in_h
  )
}

# =============================================================================
# 7. One simulation replication
# =============================================================================

one_rep <- function(rep_id, dgp_name, Q_name, c_val,
                    which_expose = 1) {
  # which_expose = c(1,2): shift both A1 and A2 (default for DGP2 analysis)
  dgp   <- dgp_params[[dgp_name]]
  Q_fun <- outcome_models[[Q_name]]$fun
  
  trunc_lo <- if (!is.null(dgp$trunc_lower)) dgp$trunc_lower else c(-Inf, -Inf)

  df <- generate_sample(n, delta = dgp$delta, dist = dgp$dist,
                        df = dgp$df, trunc_lower = trunc_lo, seed = rep_id)
  df <- attach_outcome(df, Q_fun)
  df <- attach_intervention(df, c_val, which_expose = which_expose)

  p_info   <- compute_p_H(df)
  tau_true <- compute_true_tau(delta = dgp$delta, dist  = dgp$dist,
                               df_t  = dgp$df,    c_val = c_val,
                               Q_fun = Q_fun,     seed  = rep_id + 10000,
                               trunc_lower = trunc_lo)
  
  data.frame(
    rep = rep_id, dgp = dgp_name, Q_model = Q_name, c_val = c_val,
    tau_true = tau_true, p_H = p_info$overall,
    p_H_XD0  = p_info$by_group["0"],
    p_H_XD1  = p_info$by_group["1"],
    n_outside = sum(!p_info$in_hull)
  )
}


# =============================================================================
# 8. Simulation loop
# =============================================================================

run_simulation <- function(B_reps = 10) {
  results <- list()
  idx <- 1
  for (b in seq_len(B_reps)) {
    for (dgp_name in names(dgp_params)) {
      for (Q_name in names(outcome_models)) {
        for (c_val in c_values) {
          cat(sprintf("\rRep %d | %s | %s | c=%.1f   ", b, dgp_name, Q_name, c_val))
          results[[idx]] <- one_rep(b, dgp_name, Q_name, c_val)
          idx <- idx + 1
        }
      }
    }
  }
  cat("\n")
  bind_rows(results)
}

cat("=== simulate_data.R loaded ===\n")
cat(sprintf("n=%d | B=%d | c: %s\n", n, B, paste(c_values, collapse = ", ")))
cat("DGPs:", paste(names(dgp_params), collapse = ", "), "\n")
cat("Q models:", paste(names(outcome_models), collapse = ", "), "\n")