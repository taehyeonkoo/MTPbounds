#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(mlr3superlearner))
path <- normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE))
source(file.path(dirname(dirname(path)), "R/density_ratio.R"))
lgr::get_logger("mlr3")$set_threshold("error")
checks <- character()
check <- function(name, expr) {
  stopifnot(isTRUE(expr))
  checks <<- c(checks, name)
  cat("PASS", name, "\n")
}
set.seed(18)
p <- runif(40, .01, .99)
y <- rep(0:1, 20)
group <- rep(1:20, 2)
legacy_loss <- get("compute_loss", asNamespace("mlr3superlearner"))
check("same grouped loss away from boundaries",
      abs(mtp_grouped_logloss(p, y, group) - legacy_loss(p, y, "binomial", group)) < 1e-14)
check("correct boundary predictions have negligible loss", mtp_grouped_logloss(c(0, 1), 0:1, 1:2) < 2e-15)
check("incorrect boundary predictions have finite large loss",
      abs(mtp_grouped_logloss(c(1, 0), 0:1, 1:2) + log(MTP_CV_LOGLOSS_EPS)) < 1e-12)
p_edge <- c(0, 1, 1e-300, 1 - 1e-14, .3, .7)
y_edge <- c(1L, 0L, 1L, 0L, 1L, 0L)
g_edge <- c(1L, 1L, 1L, 2L, 3L, 3L)
reference <- mean(vapply(split(seq_along(p_edge), g_edge), function(ii)
  mlr3measures::logloss(factor(y_edge[ii], levels = 0:1),
    cbind("0" = 1 - p_edge[ii], "1" = p_edge[ii])), numeric(1)))
check("matches mlr3 logloss with unequal source-group sizes",
      abs(mtp_grouped_logloss(p_edge, y_edge, g_edge) - reference) < 1e-12)
check("invalid probabilities rejected", !mtp_valid_prob(c(.5, NaN), 2L) && !mtp_valid_prob(c(-.1, .5), 2L))
g <- c(1:100, 1:6)
yy <- c(rep(0L, 100), rep(1L, 6))
f <- mtp_balanced_group_folds(yy, g)
check("source pairs stay together", all(vapply(split(f, g), function(x) length(unique(x)) == 1L, logical(1))))
check("rare folds have both classes", all(vapply(unique(f), function(j)
  all(tabulate(yy[f == j] + 1L, 2L) >= 1L) && all(tabulate(yy[f != j] + 1L, 2L) >= 2L), logical(1))))

FakeClassifier <- R6::R6Class("GuardTestClassifier", inherit = mlr3::LearnerClassif,
  public = list(mode = NULL, probability = NULL,
    initialize = function(id, probability = .5, mode = "ok") {
      super$initialize(id = id, feature_types = c("numeric", "integer"),
                       predict_types = "prob", properties = "twoclass")
      self$predict_type <- "prob"
      self$mode <- mode
      self$probability <- probability
    }),
  private = list(.train = function(task) {
    if (self$mode == "cv_error" && task$nrow < 120L) stop("Injected validation failure")
    if (self$mode == "fit_error" && task$nrow == 120L) stop("Injected final fit failure")
    if (self$mode == "nonconvergence" || (self$mode == "fit_nonconvergence" && task$nrow == 120L))
      warning("glm.fit: algorithm did not converge")
    if (self$mode == "benign_warning") warning("one class has fewer than 8 observations")
    list(n = task$nrow)
  }, .predict = function(task) {
    p <- rep(self$probability, task$nrow)
    if (self$mode == "nan") p[1] <- NaN
    if (self$mode == "evaluation_nan" && any(task$data(cols = "x")[[1]] > 2)) p[1] <- NaN
    list(prob = cbind("0" = 1 - p, "1" = p))
  }))
dat <- data.frame(x = seq(-1, 1, length.out = 120), Lambda = rep(0:1, 60), grp = 1:120)
new <- data.frame(x = 3, grp = 1L)
fit_fake <- function(a, b, newdata = NULL) mtp_fit_candidates(dat, "Lambda", list(a, b), "grp", newdata)
a <- fit_fake(FakeClassifier$new("best", .5), FakeClassifier$new("other", .4), new)
check("minimum CV risk selected", a$classifier_audit$selected == "best")
fit <- fit_fake(FakeClassifier$new("boundary", 0), FakeClassifier$new("usable", .4), new)
check("wrong boundary predictions receive a penalty rather than automatic rejection",
      fit$classifier_audit$selected == "usable" &&
      is.finite(fit$classifier_audit$risk["boundary"]) &&
      fit$classifier_audit$validation_diagnostics$boundary$wrong_boundary_predictions == 60L)
fit <- fit_fake(FakeClassifier$new("boundary", 0), FakeClassifier$new("broken", .4, "nonconvergence"), new)
check("finite boundary-score candidate survives when the other candidate does not converge",
      fit$classifier_audit$selected == "boundary" &&
      length(fit$classifier_audit$candidate_failures) > 0L)
for (mode in c("cv_error", "nan", "fit_error", "nonconvergence", "fit_nonconvergence")) {
  fit <- fit_fake(FakeClassifier$new("broken", .5, mode), FakeClassifier$new("usable", .4), new)
  check(paste("fallback after", mode), fit$classifier_audit$selected == "usable" &&
          length(fit$classifier_audit$candidate_failures) > 0L)
}
fit <- fit_fake(FakeClassifier$new("best", .5, "benign_warning"), FakeClassifier$new("other", .4), new)
check("benign warnings do not reject valid candidates", fit$classifier_audit$selected == "best")
err <- tryCatch(mtp_check_earth_convergence(list(glm.list = list(list(converged = FALSE)))), error = identity)
check("earth convergence flag checked independently of warnings", inherits(err, "error"))
err <- tryCatch(mtp_check_glmnet_convergence(list(glmnet.fit = list(jerr = -99L))), error = identity)
check("glmnet convergence status checked independently of warnings", inherits(err, "error"))
check("partial glmnet convergence warnings are rejected", mtp_nonconvergence_warning(
  "Convergence for 99th lambda value not reached after maxit=100000 iterations; solutions for larger lambdas returned"))
err <- tryCatch(fit_fake(FakeClassifier$new("bestbutinvalid", .5, "evaluation_nan"),
                         FakeClassifier$new("other", .4), new), error = identity)
check("evaluation failure does not reselect using held-out rows", inherits(err, "mtp_classifier_error"))
err <- tryCatch(fit_fake(FakeClassifier$new("broken1", .5, "nan"),
                         FakeClassifier$new("broken2", .4, "nan")), error = identity)
check("all candidate failures raise an audited error", inherits(err, "mtp_classifier_error") &&
      length(err$classifier_audit$candidate_failures) == 2L)
err <- tryCatch(predict_prob(a, new), error = identity)
check("prediction interface returns valid probabilities", mtp_valid_prob(err, 1L))
single <- mtp_fit_candidates(dat, "Lambda", list(FakeClassifier$new("single")), "grp", new)
check("single-candidate behavior preserved", single$classifier_audit$cv_mode == "single_candidate_no_selection")
err <- tryCatch(mtp_fit_candidates(dat, "Lambda", list(FakeClassifier$new("singlebad", .5, "evaluation_nan")),
                                   "grp", new), error = identity)
check("single-candidate evaluation failure is explicit", inherits(err, "mtp_classifier_error"))
cat(length(checks), "tests passed\n")
