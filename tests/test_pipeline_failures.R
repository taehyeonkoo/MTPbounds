#!/usr/bin/env Rscript
path <- normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE))
e <- new.env(parent = .GlobalEnv)
source(file.path(dirname(dirname(path)), "R/partial_id.R"), local = e)
set.seed(205)
A <- cbind(A1 = runif(120, 1, 2), A2 = runif(120, 1, 2))
Y <- A[, 1] + A[, 2] + rnorm(120)
e$fit_classifier <- function(...) e$mtp_classifier_error("Injected total learner failure", list(injected = TRUE))
call_fit <- function(policy) e$reg_proj_PI(Y = Y, A = A, Xd = data.frame(D = rep(0L, 120)),
  d_fun = policy, CV = FALSE, K = 5, J = 5, M = 20, rho = .05, eps_init = .0001,
  eps_end = .0475, method = "DR", est_method = "Hull", geom = "exact", L.vec = 2,
  Vmat = diag(2), Q_oracle = function(W) W[, 1] + W[, 2], verbose = FALSE)
shift <- function(a, Xc = NULL, Xd = NULL) { a[, 1] <- a[, 1] * .5; a }
e$train_lambda <- function(...) structure(list(), class = "lambda_constant_one")
err <- tryCatch(call_fit(shift), error = identity)
stopifnot(inherits(err, "mtp_classifier_error"), grepl("Fold 1, epsilon 1", conditionMessage(err)))
cat("PASS outside total failure stops estimator instead of zeroing correction\n")
small_shift <- function(a, Xc = NULL, Xd = NULL) { a[1:2, 1] <- -10; a }
fit <- call_fit(small_shift)
stopifnot(fit$diagnostics$r_out_small_class_events == 5L,
          fit$diagnostics$r_out_fit_failures == 0L,
          all(fit$r_out_global_j1 == 0), all(is.finite(fit$CI_contr)))
cat("PASS fewer-than-five skip rule retained and recorded\n")
