#--------------------------------
# Unified classifier/regression via mlr3superlearner
#--------------------------------
.mtp_density_sources <- vapply(sys.frames(), function(e) if (is.null(e$ofile)) "" else e$ofile, "")
.mtp_density_dir <- dirname(normalizePath(tail(.mtp_density_sources[nzchar(.mtp_density_sources)], 1L)))
source(file.path(.mtp_density_dir, "classifier_guard.R"), local = TRUE)

#' Fit a binary classifier via mlr3superlearner.
#' Returns fitted model; predict() gives P(Y=1|X).
#' `group` names a column of `data` whose rows are kept in the same
#' cross-validation fold (mlr3 "group" role, not a feature). The stacked
#' classification data hold each observation twice, once observed and once
#' policy-generated, and splitting the pair across folds distorts the learner
#' comparison; lmtp (Diaz et al., 2023) groups by subject id in the same way
#' (2026-09-10).
fit_classifier <- function(data, target = "Lambda", library = "bart", group = NULL,
                           prediction_data = NULL) {
  invisible(capture.output(
    fit <- mtp_fit_classifier(data, target, library, group, prediction_data)
  ))
  fit
}

#' Library with every exposure exempt from the glmnet penalty, so the classifier
#' can never collapse to the intercept-only model while covariates stay
#' selectable (2026-09-09, coauthor decision). penalty.factor is positional over
#' the task's features, which mlr3 orders alphabetically, so it is built on the
#' sorted predictor names; the group column is not a feature and must be
#' excluded from `pred_names` by the caller.
force_exposure_library <- function(classification_method, pred_names, exposure_names) {
  if (!("cv_glmnet" %in% classification_method)) return(classification_method)
  pf <- ifelse(sort(pred_names) %in% exposure_names, 0, 1)
  lapply(classification_method, function(m)
    if (identical(m, "cv_glmnet")) list("cv_glmnet", penalty.factor = pf) else m)
}

#' Predict P(Y=1|X) from a classifier fitted by fit_classifier.
predict_prob <- function(fit, newdata) {
  p <- tryCatch(as.numeric(predict(fit, newdata)), error = identity)
  if (inherits(p, "error") || !mtp_valid_prob(p, nrow(newdata))) {
    mtp_classifier_error(if (inherits(p, "error")) conditionMessage(p) else
      "Invalid class probabilities at prediction time.", fit$classifier_audit)
  }
  p
}

#--------------------------------
# Train r^{(in)}
#--------------------------------
train_lambda <- function(
    A, Xc = NULL, Xd = NULL, d_fun, idx,
    classification_method = "bart",
    force_exposures = TRUE, prediction_data = NULL
) {
  A <- if (is.data.frame(A)) A else as.data.frame(A)
  n <- NROW(A)
  if (n == 0) stop("A has zero rows.")

  exposure_names <- names(A)
  if (is.null(exposure_names) || any(exposure_names == "")) {
    names(A) <- exposure_names <- paste0("A", seq_len(NCOL(A)))
  }

  as_covariates <- function(x, label) {
    if (is.null(x)) return(NULL)
    x <- if (is.data.frame(x)) x else as.data.frame(x)
    if (NROW(x) != n) stop(sprintf("NROW(%s) must equal NROW(A).", label))
    x
  }
  Xc <- as_covariates(Xc, "Xc")
  Xd <- as_covariates(Xd, "Xd")
  X <- if (is.null(Xc) && is.null(Xd)) {
    data.frame(row.names = seq_len(n))
  } else if (is.null(Xc)) {
    Xd
  } else if (is.null(Xd)) {
    Xc
  } else {
    cbind(Xc, Xd)
  }

  # Preserve the policy interface used by the estimand. Passing a combined X
  # positionally can swap continuous and discrete covariates for policies that
  # depend on them, even though exposure-only policies conceal that mistake.
  A_d <- d_fun(a = as.matrix(A), Xc = Xc, Xd = Xd)
  A_d <- if (is.data.frame(A_d)) A_d else as.data.frame(A_d)
  if (NROW(A_d) != n || NCOL(A_d) != NCOL(A))
    stop("d_fun must return one policy exposure row per input row.")
  names(A_d) <- exposure_names

  # An identity policy makes the two classes identical row by row, so the
  # classification problem is degenerate and the ratio is 1 by definition. The
  # fit adds nothing and can fail outright: glmnet's lambda path collapses on
  # the duplicated design, which crashed the visit-5 arm at a 0% reduction
  # (2026-09-14). Only short-circuit when every policy value is a positive
  # example, since a trimmed positive class targets 1(w in S) instead.
  if (length(idx) == n &&
      isTRUE(all.equal(unname(as.matrix(A_d)), unname(as.matrix(A))))) {
    fit <- structure(list(), class = "lambda_constant_one")
    attr(fit, "exposure_names")  <- exposure_names
    attr(fit, "covariate_names") <- names(X)
    return(fit)
  }

  # `grp` is the source observation: its observed row and its policy-generated
  # row form one block in the classifier's cross-validation (see fit_classifier).
  data_0 <- cbind(X, A, Lambda = 0L, grp = seq_len(n))
  data_1 <- cbind(X[idx, , drop = FALSE], A_d[idx, , drop = FALSE], Lambda = 1L, grp = idx)
  augmented <- stats::na.omit(rbind(data_0, data_1))

  library <- classification_method
  if (isTRUE(force_exposures)) {
    library <- force_exposure_library(classification_method,
                                      setdiff(names(augmented), c("Lambda", "grp")),
                                      exposure_names)
  }
  fit <- fit_classifier(augmented, target = "Lambda", library = library, group = "grp",
                        prediction_data = prediction_data)
  attr(fit, "exposure_names")  <- exposure_names
  attr(fit, "covariate_names") <- names(X)
  attr(fit, "group_col")       <- "grp"
  fit
}

#----------------------------------------------------------------------
# PREDICTION FUNCTION with r^{(in)}
#----------------------------------------------------------------------
predict_lambda <- function(model, A_new, X_new = NULL, prob_clip = 0.01) {
  if (inherits(model, "lambda_constant_one")) return(rep(1, NROW(A_new)))
  exposure_names  <- attr(model, "exposure_names")
  covariate_names <- attr(model, "covariate_names")

  A_new <- if (is.data.frame(A_new)) A_new else as.data.frame(A_new)
  n <- NROW(A_new)
  names(A_new) <- exposure_names

  if (is.null(X_new)) {
    X_new <- data.frame(row.names = seq_len(n))
  } else {
    X_new <- if (is.data.frame(X_new)) X_new else as.data.frame(X_new)
  }
  if (length(covariate_names) > 0) {
    missing_covs <- setdiff(covariate_names, names(X_new))
    for (v in missing_covs) X_new[[v]] <- NA
    X_new <- X_new[, covariate_names, drop = FALSE]
  } else {
    X_new <- X_new[, 0, drop = FALSE]
  }

  newdata <- cbind(X_new, A_new)
  # mlr3superlearner subsets newdata by the training columns, which include the
  # group column; it carries the "group" role, not "feature", so its values are unused.
  if (!is.null(attr(model, "group_col"))) newdata[[attr(model, "group_col")]] <- seq_len(n)
  u_hat <- predict_prob(model, newdata)
  u_hat <- pmin(pmax(u_hat, prob_clip), 1 - prob_clip)
  u_hat / (1 - u_hat)
}
