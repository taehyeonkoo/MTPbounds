kde_gaussian_fit <- function(X, h = NULL, H = NULL, rule = c("scott", "silverman")) {
  X <- as.matrix(X)
  n <- nrow(X); d <- ncol(X)
  if (n < 2) stop("Need at least 2 rows in X.")
  
  rule <- match.arg(rule)
  
  # If full bandwidth matrix H provided, use it
  if (!is.null(H)) {
    H <- as.matrix(H)
    if (!all(dim(H) == c(d, d))) stop("H must be a d-by-d matrix.")
    # Ensure SPD via chol
    R <- tryCatch(chol(H), error = function(e) stop("H must be symmetric positive definite."))
    logdetH <- 2 * sum(log(diag(R)))
    return(list(X = X, n = n, d = d, type = "full", H = H, cholH = R, logdetH = logdetH))
  }
  
  # Otherwise diagonal bandwidth
  if (is.null(h)) {
    s <- apply(X, 2, stats::sd)
    s[s == 0] <- 1e-8
    
    if (rule == "scott") {
      # Scott's rule: n^{-1/(d+4)}
      a <- n^(-1 / (d + 4))
    } else {
      # Silverman's multivariate rule-of-thumb: (n*(d+2)/4)^{-1/(d+4)}
      a <- (n * (d + 2) / 4)^(-1 / (d + 4))
    }
    h <- a * s
  } else {
    h <- as.numeric(h)
    if (length(h) != d) stop("h must be a length-d vector.")
    if (any(h <= 0)) stop("All entries of h must be > 0.")
  }
  
  return(list(X = X, n = n, d = d, type = "diag", h = h))
}

kde_gaussian_predict <- function(fit, X_new, log = FALSE, chunk_size = 2000) {
  X_train <- fit$X
  n <- fit$n; d <- fit$d
  
  X_new <- as.matrix(X_new)
  if (ncol(X_new) != d) stop("X_new must have the same number of columns as training X.")
  m <- nrow(X_new)
  if (m == 0) return(numeric(0))
  
  out <- numeric(m)
  
  # Constants
  log2pi <- log(2 * pi)
  
  if (fit$type == "diag") {
    h <- fit$h
    inv_h <- 1 / h
    log_detH <- 2 * sum(log(h))          # det(diag(h^2)) = prod(h^2)
    const_log <- -0.5 * (d * log2pi + log_detH)  # log phi_H(0)
    
    # chunked eval
    idx_starts <- seq(1, m, by = chunk_size)
    for (s in idx_starts) {
      e <- min(s + chunk_size - 1, m)
      Xc <- X_new[s:e, , drop = FALSE]   # (mc x d)
      mc <- nrow(Xc)
      
      # We compute log-sum-exp over i for each x in chunk:
      # log fhat(x) = log(1/n) + logsumexp_i [ const_log - 1/2 sum_j ((x_j - Xij)/h_j)^2 ]
      logvals <- matrix(NA_real_, nrow = mc, ncol = n)
      
      # To limit memory, loop over training points (n) if needed
      # This is O(m*n*d) and can be heavy; chunk_size controls memory.
      for (i in seq_len(n)) {
        z <- sweep(Xc, 2, X_train[i, ], "-")
        z <- sweep(z, 2, h, "/")
        quad <- rowSums(z^2)
        logvals[, i] <- const_log - 0.5 * quad
      }
      
      # log-sum-exp per row
      maxv <- apply(logvals, 1, max)
      lse <- maxv + log(rowSums(exp(logvals - maxv)))
      logf <- lse - log(n)
      
      if (log) out[s:e] <- logf else out[s:e] <- exp(logf)
    }
    
    return(out)
  }
  
  if (fit$type == "full") {
    R <- fit$cholH
    logdetH <- fit$logdetH
    const_log <- -0.5 * (d * log2pi + logdetH)
    
    idx_starts <- seq(1, m, by = chunk_size)
    for (s in idx_starts) {
      e <- min(s + chunk_size - 1, m)
      Xc <- X_new[s:e, , drop = FALSE]
      mc <- nrow(Xc)
      
      logvals <- matrix(NA_real_, nrow = mc, ncol = n)
      for (i in seq_len(n)) {
        diff <- sweep(Xc, 2, X_train[i, ], "-")     # mc x d
        # solve(R, t(diff)) gives R^{-1} diff^T
        y <- backsolve(R, t(diff), transpose = TRUE) # d x mc
        quad <- colSums(y^2)                         # length mc
        logvals[, i] <- const_log - 0.5 * quad
      }
      
      maxv <- apply(logvals, 1, max)
      lse <- maxv + log(rowSums(exp(logvals - maxv)))
      logf <- lse - log(n)
      
      if (log) out[s:e] <- logf else out[s:e] <- exp(logf)
    }
    return(out)
  }
  
  stop("Unknown fit$type.")
}

hdr_threshold <- function(fit, X_train, thres = 0.05) {
  dens_train <- kde_gaussian_predict(fit, X_train, log = FALSE)
  as.numeric(stats::quantile(dens_train, probs = thres))
}

in_hdr_kde <- function(fit, x, c_hat) {
  fx <- as.numeric(kde_gaussian_predict(fit, matrix(x, nrow = 1), log = FALSE))
  fx >= c_hat
}

kde_mode_point <- function(fit, X_train, chunk_size = 2000) {
  dens <- kde_gaussian_predict(fit, X_train, log = FALSE, chunk_size = chunk_size)
  X_train[which.max(dens), , drop = FALSE]
}

hdr_boundary_points_radial <- function(
    fit, X_train, c_hat,
    M = 200,                # number of boundary points
    center = NULL,
    directions = NULL,
    t_max = NULL,           # max radius to search; if NULL, auto
    n_grid = 30,            # coarse grid for bracketing
    tol = 1e-6
) {
  X_train <- as.matrix(X_train)
  d <- ncol(X_train)
  if (is.null(center)) {
    center <- kde_mode_point(fit, X_train)
  } else {
    center <- as.matrix(center)
    if (!all(dim(center) == c(1, d))) stop("center must be 1 x d.")
  }
  
  # Generate directions if not provided
  if (is.null(directions)) {
    directions <- matrix(stats::rnorm(M * d), nrow = M, ncol = d)
    directions <- directions / sqrt(rowSums(directions^2))
  } else {
    directions <- as.matrix(directions)
    if (ncol(directions) != d) stop("directions must have ncol = d.")
    directions <- directions / sqrt(rowSums(directions^2))
    M <- nrow(directions)
  }
  
  # Auto t_max: use max distance from center to training points times a factor
  if (is.null(t_max)) {
    dist_to_center <- sqrt(rowSums((X_train - matrix(center, nrow(X_train), d, byrow=TRUE))^2))
    t_max <- 1.5 * max(dist_to_center)
  }
  
  logc <- log(c_hat)
  boundary <- matrix(NA_real_, nrow = M, ncol = d)
  found <- logical(M)
  
  # Helper: log density at center + t*u
  logf_t <- function(t, u) {
    x <- center + t * matrix(u, nrow = 1)
    as.numeric(kde_gaussian_predict(fit, x, log = TRUE))
  }
  
  for (j in seq_len(M)) {
    u <- directions[j, ]
    
    # We want log f(center + t u) = log c_hat
    # Start at t=0: log f is likely > logc (if center is inside HDR)
    f0 <- logf_t(0, u)
    if (!(f0 > logc)) {
      # Center not inside (unlikely if using mode), skip
      next
    }
    
    # Coarse bracketing grid to find sign change of (logf - logc)
    t_grid <- seq(0, t_max, length.out = n_grid)
    vals <- vapply(t_grid, function(t) logf_t(t, u) - logc, numeric(1))
    
    # We want first crossing from positive to negative
    idx <- which(vals <= 0)
    if (length(idx) == 0) next
    k <- min(idx)
    if (k == 1) next
    
    t_lo <- t_grid[k - 1]; t_hi <- t_grid[k]
    
    # Root finding on [t_lo, t_hi]
    root <- tryCatch(
      stats::uniroot(function(t) logf_t(t, u) - logc, interval = c(t_lo, t_hi), tol = tol)$root,
      error = function(e) NA_real_
    )
    if (is.na(root)) next
    
    boundary[j, ] <- as.numeric(center + root * u)
    found[j] <- TRUE
  }
  
  list(
    boundary = boundary[found, , drop = FALSE],
    center = center,
    directions = directions[found, , drop = FALSE],
    found = found,
    t_max = t_max
  )
}
