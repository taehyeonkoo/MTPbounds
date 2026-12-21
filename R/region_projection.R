get_Ab_from_convhulln <- function(W) { # H = { w : A w <= b }
  W <- as.matrix(W)
  if (!is.numeric(W) || nrow(W) <= ncol(W))
    stop("A full-dimensional hull requires more rows than columns.")
  if (any(!is.finite(W))) stop("Hull points must all be finite.")

  # qhull does not accept dimension one. In one dimension the convex hull is
  # simply the supported interval [min(W), max(W)].
  if (ncol(W) == 1L) {
    lower_idx <- which.min(W[, 1])
    upper_idx <- which.max(W[, 1])
    lower <- W[lower_idx, 1]
    upper <- W[upper_idx, 1]
    if (!(lower < upper)) stop("A one-dimensional hull requires nonconstant points.")
    A_raw <- matrix(c(-1, 1), ncol = 1)
    b_raw <- c(-lower, upper)
    vertex_idx <- c(lower_idx, upper_idx)
    hull <- list(
      hull = matrix(vertex_idx, ncol = 1),
      normals = cbind(A_raw, -b_raw)
    )
    return(list(
      A = A_raw,
      b = b_raw,
      hull = hull,
      vertex_idx = vertex_idx,
      pts = W[vertex_idx, , drop = FALSE]
    ))
  }

  hull <- geometry::convhulln(W, output.options = TRUE)
  N <- hull$normals
  if (is.null(N)) stop("convhulln did not return hull$normals.")
  if (is.null(dim(N))) N <- matrix(N, nrow = 1) else N <- as.matrix(N)
  
  d <- ncol(N) - 1
  A_raw <- N[, 1:d, drop = FALSE]
  b_raw <- -N[, d + 1]
  
  # Orient the facets so the centroid satisfies A w <= b.
  center <- colMeans(W)
  violations <- A_raw %*% center - b_raw
  
  if (mean(violations > 0) > 0.5) {
    A_raw <- -A_raw
    b_raw <- -b_raw
  }
  
  vertex_idx <- sort(unique(as.integer(hull$hull)))
  if (length(vertex_idx) == 0L || any(vertex_idx < 1L | vertex_idx > nrow(W)))
    stop("convhulln returned invalid vertex indices.")

  list(
    A = A_raw,
    b = b_raw,
    hull = hull,
    vertex_idx = vertex_idx,
    pts = W[vertex_idx, , drop = FALSE]
  )
}

prepare_qp_argument <- function(Dmat) {
  # solve.QP normally factors Dmat on every call. When the quadratic term is
  # reused, pass the inverse Cholesky factor once through factorized=TRUE.
  R_inv <- tryCatch(
    backsolve(chol(Dmat), diag(nrow(Dmat))),
    error = function(e) NULL
  )
  if (is.null(R_inv)) {
    list(D_arg = Dmat, factorized = FALSE)
  } else {
    list(D_arg = R_inv, factorized = TRUE)
  }
}

make_hull_projection_context <- function(A, b, Vmat, pts = NULL,
                                         ridge = 1e-10) {
  A <- as.matrix(A)
  Vmat <- as.matrix(Vmat)
  stopifnot(
    length(b) == nrow(A),
    nrow(Vmat) == ncol(A),
    ncol(Vmat) == ncol(A)
  )

  d <- ncol(A)
  D_facet <- 2 * Vmat + diag(ridge, d)
  facet_qp <- prepare_qp_argument(D_facet)
  facet_qp$V2 <- 2 * Vmat
  facet_qp$Amat <- -t(A)
  facet_qp$bvec <- -b

  vertex_qp <- NULL
  if (!is.null(pts)) {
    pts <- as.matrix(pts)
    if (ncol(pts) != d || nrow(pts) == 0L)
      stop("pts has incompatible dimensions.")
    PV <- pts %*% Vmat
    D_vertex <- 2 * PV %*% t(pts)
    D_vertex <- (D_vertex + t(D_vertex)) / 2 +
      diag(max(ridge, 1e-10), nrow(pts))
    vertex_qp <- prepare_qp_argument(D_vertex)
    vertex_qp$pts <- pts
    vertex_qp$PV <- PV
    vertex_qp$Amat <- cbind(rep(1, nrow(pts)), diag(nrow(pts)))
    vertex_qp$bvec <- c(1, rep(0, nrow(pts)))
  }

  list(
    vertex = vertex_qp,
    facet = facet_qp,
    dual_facet_norm = sqrt(rowSums((A %*% solve(Vmat)) * A))
  )
}

project_to_hull_pts <- function(x, pts, Vmat, ridge = 1e-10,
                                qp_context = NULL) {
  # V-projection onto conv(pts): m-variable simplex QP, exact, and far faster
  # than the facet-form QP when the facet count is large (vertex fast path).
  x <- as.numeric(x)
  if (!is.null(qp_context)) pts <- qp_context$pts
  pts <- as.matrix(pts)
  m <- nrow(pts)
  if (m == 0L || ncol(pts) != length(x))
    stop("pts has incompatible dimensions.")

  if (is.null(qp_context)) {
    PV <- pts %*% Vmat
    Dm <- 2 * PV %*% t(pts)
    Dm <- (Dm + t(Dm)) / 2 + diag(ridge, m)
    qp_context <- prepare_qp_argument(Dm)
    qp_context$PV <- PV
    qp_context$Amat <- cbind(rep(1, m), diag(m))
    qp_context$bvec <- c(1, rep(0, m))
  }
  dv <- as.numeric(2 * qp_context$PV %*% x)
  sol <- quadprog::solve.QP(
    qp_context$D_arg, dv, qp_context$Amat, qp_context$bvec,
    meq = 1, factorized = qp_context$factorized
  )
  p <- as.numeric(t(pts) %*% sol$solution)
  if (length(p) != length(x) || any(!is.finite(p)))
    stop("Vertex-form projection returned a non-finite result.")
  p
}

validate_hull_projection <- function(p, A, b, tol = 1e-7) {
  length(p) == ncol(A) && all(is.finite(p)) &&
    max(as.numeric(A %*% p - b)) <= tol
}

# Project onto the base hull. The vertex-form QP is the fast path. If it fails
# numerically, retry the mathematically equivalent facet-form QP and report that
# fallback to the caller; an outside point is never accepted as its own anchor.
project_to_base_hull <- function(x, A, b, Vmat, pts = NULL,
                                 ridge = 1e-10, validation_tol = 1e-7,
                                 projection_context = NULL) {
  vertex_error <- NULL
  if (!is.null(pts)) {
    p_vertex <- tryCatch(
      project_to_hull_pts(
        x, pts, Vmat, ridge = max(ridge, 1e-10),
        qp_context = if (is.null(projection_context)) NULL else projection_context$vertex
      ),
      error = function(e) {
        vertex_error <<- conditionMessage(e)
        NULL
      }
    )
    if (!is.null(p_vertex) &&
        validate_hull_projection(p_vertex, A, b, validation_tol)) {
      return(list(p = p_vertex, solver = "vertex", used_fallback = FALSE))
    }
    if (is.null(vertex_error)) vertex_error <- "projection failed validation"
  }

  facet_error <- NULL
  p_facet <- tryCatch(
    project_to_polytope(
      x, A, b, Vmat, ridge = ridge,
      qp_context = if (is.null(projection_context)) NULL else projection_context$facet
    )$p,
    error = function(e) {
      facet_error <<- conditionMessage(e)
      NULL
    }
  )
  if (!is.null(p_facet) &&
      validate_hull_projection(p_facet, A, b, validation_tol)) {
    return(list(
      p = p_facet,
      solver = "facet",
      used_fallback = !is.null(pts)
    ))
  }
  if (is.null(facet_error)) facet_error <- "projection failed validation"

  stop(sprintf(
    "Base-hull projection failed (vertex: %s; facet: %s).",
    if (is.null(pts)) "not attempted" else vertex_error,
    facet_error
  ))
}

# Membership in outer-smoothed hull H_rho
in_smoothed_hull <- function(Wmat, A, b, rho, Vmat, tol = 1e-10,
                             geom = Sys.getenv("GEOM", "exact"), pts = NULL,
                             projection_context = NULL) {
  geom <- match.arg(geom, c("exact", "offset"))
  stopifnot(
    is.matrix(Wmat), 
    is.matrix(A), 
    is.matrix(Vmat), 
    length(b) == nrow(A), 
    nrow(Vmat) == ncol(A),
    ncol(Vmat) == ncol(A),
    rho >= 0
  )
  
  if (geom == "exact") {
    # Exact parallel body H_rho = {x : dist_V(x, H) <= rho}. A x <= b is
    # sufficient for membership; the DUAL-norm offset polytope (support
    # function of the V-ball is sqrt(a' V^{-1} a)) is an outer bound, so only
    # points between the two need a projection.
    M0 <- A %*% t(Wmat)
    inside_H <- colSums(M0 <= b + tol) == nrow(A)
    if (rho <= 0) return(inside_H)
    d_norm <- if (is.null(projection_context)) {
      sqrt(rowSums((A %*% solve(Vmat)) * A))
    } else {
      projection_context$dual_facet_norm
    }
    bracket <- colSums(M0 <= (b + rho * d_norm) + tol) == nrow(A)
    ok <- inside_H
    projection_fallbacks <- 0L
    for (i in which(bracket & !inside_H)) {
      pr <- project_to_base_hull(
        Wmat[i, ], A, b, Vmat, pts = pts,
        projection_context = projection_context
      )
      projection_fallbacks <- projection_fallbacks + as.integer(pr$used_fallback)
      pr_p <- pr$p
      dif <- as.numeric(Wmat[i, ]) - pr_p
      ok[i] <- sqrt(sum((Vmat %*% dif) * dif)) <= rho + tol
    }
    attr(ok, "projection_fallbacks") <- projection_fallbacks
    return(ok)
  }

  a_norm <- sqrt(rowSums((A %*% Vmat) * A))
  b_rho  <- b + rho * a_norm
  
  M <- A %*% t(Wmat)  # m x n
  ok <- colSums(M <= (b_rho + tol)) == nrow(A)
  
  return(ok) # 1 if in H_rho, 0 otherwise
}

outer_offset_Ab <- function(A, b, rho, Vmat) { # H_rho = { w : A w <= b + rho * ||a_i|| }
  stopifnot(rho >= 0)   # rho = 0 => H_rho = H (hard projection onto H itself)
  b_rho <- b + rho *  sqrt(rowSums((A %*% Vmat) * A))
  list(A = A, b = b_rho)
}


project_to_polytope <- function(x, A, b, Vmat, ridge = 1e-10,
                                qp_context = NULL) {
  x <- as.numeric(x)
  d <- length(x)
  
  stopifnot(
    is.matrix(A), 
    is.matrix(Vmat), 
    nrow(A) == length(b), 
    ncol(A) == d, 
    nrow(Vmat) == d, 
    ncol(Vmat) == d
  )
  
  # QP in x-space: minimize ||z - x||_V^2 subject to A z <= b
  # ||z - x||_V^2 = z^T V z - 2 x^T V z + x^T V x
  # quadprog: min 1/2 z^T D z - d^T z
  if (is.null(qp_context)) {
    Dmat <- 2 * Vmat + diag(ridge, d)
    qp_context <- prepare_qp_argument(Dmat)
    qp_context$V2 <- 2 * Vmat
    # Constraints: A z <= b  <=>  -A z >= -b
    qp_context$Amat <- -t(A)
    qp_context$bvec <- -b
  }
  dvec <- as.numeric(qp_context$V2 %*% x)

  sol <- quadprog::solve.QP(
    Dmat = qp_context$D_arg, dvec = dvec,
    Amat = qp_context$Amat, bvec = qp_context$bvec, meq = 0,
    factorized = qp_context$factorized
  )
  z <- sol$solution
  
  list(p = z, value = sol$value)
}

# Smooth radial shrinkage: maps r >= 0 to (0, epsilon), increasing in r
phi_eps <- function(r, epsilon, type = c("exp", "rational")) {
  type <- match.arg(type)
  r <- pmax(r, 0)
  if (type == "exp") {
    # epsilon * (1 - exp(-r/epsilon)) in (0, epsilon)
    epsilon * (1 - exp(-r / epsilon))
  } else {
    # epsilon * r/(r+epsilon) in (0, epsilon)
    epsilon * (r / (r + epsilon))
  }
}

# Compute the epsilon-independent part of the projection once. The resulting
# object can be reused over the full epsilon grid.
prepare_reg_projection <- function(
    x, A, b, rho, Vmat,
    ridge = 1e-10,
    tol = 1e-14,
    geom = Sys.getenv("GEOM", "exact"),
    pts = NULL,
    projection_context = NULL
) {
  stopifnot(rho >= 0)
  geom <- match.arg(geom, c("exact", "offset"))
  x <- as.numeric(x)

  if (geom == "exact") {
    # H_rho is the exact metric parallel body. Project onto H, move rho along
    # the V-unit projection ray, and cache that boundary point and direction.
    base <- project_to_base_hull(
      x, A, b, Vmat, pts = pts, ridge = ridge,
      validation_tol = max(1e-7, 100 * ridge),
      projection_context = projection_context
    )
    p0 <- base$p
    diff0 <- x - p0
    d0 <- sqrt(sum((Vmat %*% diff0) * diff0))
    if (!is.finite(d0)) stop("Projection distance is not finite.")

    if (d0 <= rho + tol) {
      return(list(
        pH = x,
        direction = rep(0, length(x)),
        dist_to_Hrho = 0,
        solver = base$solver,
        used_fallback = base$used_fallback
      ))
    }

    direction <- diff0 / d0
    pH <- p0 + rho * direction
    dK <- d0 - rho
  } else {
    # Legacy facet-offset geometry, retained only to reproduce earlier runs.
    Ab_rho <- outer_offset_Ab(A, b, rho, Vmat)
    pH <- project_to_polytope(
      x, Ab_rho$A, Ab_rho$b, Vmat, ridge = ridge
    )$p
    diff <- x - pH
    dK <- sqrt(sum((Vmat %*% diff) * diff))
    if (!is.finite(dK)) stop("Projection distance is not finite.")
    direction <- if (dK <= tol) rep(0, length(x)) else diff / dK
    base <- list(solver = "facet", used_fallback = FALSE)
  }

  if (length(pH) != length(x) || any(!is.finite(pH)) ||
      length(direction) != length(x) || any(!is.finite(direction)) ||
      !is.finite(dK) || dK < -tol) {
    stop("Prepared projection is invalid.")
  }

  list(
    pH = as.numeric(pH),
    direction = as.numeric(direction),
    dist_to_Hrho = max(dK, 0),
    solver = base$solver,
    used_fallback = base$used_fallback
  )
}

apply_prepared_reg_projection <- function(
    prepared, epsilon,
    phi_type = c("exp", "rational"),
    tol = 1e-14
) {
  stopifnot(epsilon >= 0)
  phi_type <- match.arg(phi_type)
  dK <- prepared$dist_to_Hrho
  pH <- prepared$pH

  if (dK <= tol || epsilon == 0) {
    return(list(
      pH_phi = pH,
      pH = pH,
      dist_to_Hrho = dK,
      step = 0,
      solver = prepared$solver,
      used_fallback = prepared$used_fallback
    ))
  }

  step <- phi_eps(dK, epsilon, type = phi_type)
  pH_phi <- pH - step * prepared$direction
  if (length(pH_phi) != length(pH) || any(!is.finite(pH_phi)))
    stop("Interior-displaced projection returned a non-finite result.")

  list(
    pH_phi = pH_phi,
    pH = pH,
    dist_to_Hrho = dK,
    step = step,
    solver = prepared$solver,
    used_fallback = prepared$used_fallback
  )
}

# Backward-compatible one-shot interface.
reg_proj <- function(
    x, A, b, rho, epsilon, Vmat,
    ridge = 1e-10,
    phi_type = c("exp", "rational"),
    tol = 1e-14,
    geom = Sys.getenv("GEOM", "exact"),
    pts = NULL,
    projection_context = NULL
) {
  prepared <- prepare_reg_projection(
    x = x, A = A, b = b, rho = rho, Vmat = Vmat,
    ridge = ridge, tol = tol, geom = geom, pts = pts,
    projection_context = projection_context
  )
  apply_prepared_reg_projection(
    prepared, epsilon = epsilon, phi_type = phi_type, tol = tol
  )
}
