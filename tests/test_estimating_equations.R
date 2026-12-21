#!/usr/bin/env Rscript
path <- normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE))
bundle <- dirname(dirname(path))
e <- new.env(parent = .GlobalEnv)
source(file.path(bundle, "R/partial_id.R"), local = e)
equal <- function(x, y, label, tol = 1e-7) {
  err <- max(abs(as.numeric(x) - as.numeric(y)))
  if (!is.finite(err) || err > tol) stop(label, " max error: ", err)
  cat("PASS", label, "max error", format(err, digits = 3), "\n")
}

# Independently solvable geometry and nuisance functions, not fitted learners.
set.seed(43)
n <- 150L
A <- cbind(A1 = runif(n, -2, 2), A2 = runif(n, -1.7, 1.7))
D <- sample(rep(0:1, length.out = n))
V <- diag(c(4, 1))
L <- c(2, 3)
rho <- .05
eps <- exp(seq(log(.0001), log(.0475), length.out = 5L))
Q <- function(W) W[, 1] + .2 * W[, 2] + .4 * W[, 3]
W <- cbind(A, D)
Y <- Q(W) + rnorm(n)
policy <- function(a, Xc = NULL, Xd = NULL) { a[, 1] <- a[, 1] - 1.2; a }
Wd <- cbind(policy(A), D)
vertices <- as.matrix(expand.grid(c(-1, 1), c(-1, 1)))
hull <- e$get_Ab_from_convhulln(vertices)
normV <- function(z) sqrt(rowSums(sweep(z^2, 2, diag(V), "*")))
project_box <- function(z) pmin(pmax(z, -1), 1)
inside <- function(z) normV(z - project_box(z)) <= rho
inside_obs <- inside(A)
inside_policy <- inside(Wd[, 1:2])
stopifnot(any(!inside_obs), any(inside_policy), any(!inside_policy))
base <- project_box(Wd[, 1:2])
distance <- normV(Wd[, 1:2] - base)
unit <- (Wd[, 1:2] - base) / pmax(distance, .Machine$double.eps)
e$train_lambda <- function(...) list(classifier_audit = list(test = TRUE))
e$predict_lambda <- function(model, A_new, ...) rep(1.3, nrow(A_new))
e$fit_classifier <- function(...) list(classifier_audit = list(test = TRUE))
e$predict_prob <- function(fit, newdata) rep(.7 / 1.7, nrow(newdata))

for (cv in c(FALSE, TRUE)) {
  set.seed(190)
  folds <- if (cv) sample(rep(1:5, length.out = n)) else rep(1L, n)
  for (k in unique(folds)) {
    train <- if (cv) folds != k else rep(TRUE, n)
    test <- folds == k
    stopifnot(sum(!inside_policy[train]) >= 5L, any(inside_policy[test]), any(!inside_policy[test]))
  }
  Xi <- matrix(sample(c(-1, 1), n * 200L, replace = TRUE), nrow = n)
  set.seed(190)
  fit <- e$reg_proj_PI(Y = Y, A = A, Xd = data.frame(D = D), d_fun = policy,
    CV = cv, K = 5, rho = rho, Vmat = V, L.vec = L, Q_oracle = Q,
    H_oracle = list(hull, hull), method = "DR", J = 5, M = 200,
    eps_init = .0001, eps_end = .0475, geom = "exact", verbose = FALSE)
  lower <- upper <- matrix(NA_real_, n, 5L)
  for (j in 1:5) {
    anchor <- Wd
    out <- !inside_policy
    inward <- eps[j] * (1 - exp(-(distance[out] - rho) / eps[j]))
    anchor[out, 1:2] <- base[out, ] + (rho - inward) * unit[out, ]
    penalty <- L[D + 1L] * normV(anchor[, 1:2] - Wd[, 1:2])
    correction <- inside_obs * (1.3 + .7) * (Y - Q(W))
    lower[, j] <- Q(anchor) - penalty + correction
    upper[, j] <- Q(anchor) + penalty + correction
  }
  tag <- paste0("CV", as.integer(cv), ": ")
  equal(fit$PI_l, colMeans(lower), paste0(tag, "lower endpoint equations"))
  equal(fit$PI_u, colMeans(upper), paste0(tag, "upper endpoint equations"))
  lower <- lower - Y
  upper <- upper - Y
  sigma <- function(z) sqrt(mean(tapply(z, folds, var)))
  sl <- apply(lower, 2, sigma)
  su <- apply(upper, 2, sigma)
  equal(fit$sigma_contr_l, sl, paste0(tag, "lower endpoint variance"))
  equal(fit$sigma_contr_u, su, paste0(tag, "upper endpoint variance"))
  tl <- crossprod(scale(lower, center = TRUE, scale = sl), Xi) / sqrt(n)
  tu <- crossprod(scale(upper, center = TRUE, scale = su), Xi) / sqrt(n)
  maxstat <- apply(pmax(tl, -tu), 2, max)
  equal(fit$D_boot_contr, maxstat, paste0(tag, "common-multiplier maximum statistic"))
  critical <- max(0, quantile(maxstat, .95))
  ci <- c(max(colMeans(lower) - critical * sl / sqrt(n)),
          min(colMeans(upper) + critical * su / sqrt(n)))
  equal(fit$CI_contr, ci, paste0(tag, "final simultaneous CI"))
}
cat("Independent analytic assembly checks passed. This is not a coverage simulation.\n")
