# Discrete Super Learner with explicit candidate failures and prediction checks.
MTP_CLASSIFIER_VERSION <- "guarded_discrete_logloss_trial_20261102"
MTP_CV_LOGLOSS_EPS <- 1e-15

mtp_nonconvergence_warning <- function(messages) {
  any(grepl("did not converge|not converged|convergence.*not reached|empty model.*convergence",
    messages, ignore.case = TRUE))
}

mtp_check_earth_convergence <- function(model) {
  if (!length(model$glm.list) ||
      !all(vapply(model$glm.list, function(z) isTRUE(z$converged), logical(1))))
    stop("EARTH_NONCONVERGENCE: a binomial GLM did not converge.")
  model
}

MtpCheckedEarth <- R6::R6Class(
  "MtpCheckedEarth", inherit = mlr3extralearners::LearnerClassifEarth,
  private = list(.train = function(task) {
    mtp_check_earth_convergence(super$.train(task))
  })
)

mtp_check_glmnet_convergence <- function(model) {
  code <- model$glmnet.fit$jerr
  if (length(code) != 1L || !is.finite(code) || code != 0)
    stop("GLMNET_NONCONVERGENCE: the fitted lambda path has a nonzero or missing status.")
  model
}

MtpCheckedCVGlmnet <- R6::R6Class(
  "MtpCheckedCVGlmnet", inherit = mlr3learners::LearnerClassifCVGlmnet,
  private = list(.train = function(task) {
    mtp_check_glmnet_convergence(super$.train(task))
  })
)

mtp_valid_prob <- function(p, n) {
  is.numeric(p) && length(p) == n && all(is.finite(p) & p >= 0 & p <= 1)
}

mtp_grouped_logloss <- function(p, y, group) {
  stopifnot(mtp_valid_prob(p, length(y)), all(y %in% 0:1),
            length(group) == length(y), !anyNA(group))
  # Match mlr3measures::logloss; retain equal weighting of source groups.
  truth_prob <- ifelse(y == 1L, p, 1 - p)
  loss <- -log(pmin(pmax(truth_prob, MTP_CV_LOGLOSS_EPS), 1 - MTP_CV_LOGLOSS_EPS))
  mean(vapply(split(loss, group), mean, numeric(1)))
}

mtp_balanced_group_folds <- function(y, group, max_folds = 5L) {
  ids <- unique(as.character(group))
  has_positive <- vapply(ids, function(id) any(y[group == id] == 1L), logical(1))
  k <- as.integer(min(max_folds, sum(has_positive), sum(!has_positive)))
  if (k < 3L) stop("Too few groups for three class-balanced folds.")
  group_fold <- integer(length(ids))
  for (flag in c(FALSE, TRUE)) {
    ii <- which(has_positive == flag)
    group_fold[ii] <- sample(rep(seq_len(k), length.out = length(ii)))
  }
  fold <- group_fold[match(as.character(group), ids)]
  for (j in seq_len(k)) {
    stopifnot(length(intersect(group[fold == j], group[fold != j])) == 0L,
              all(tabulate(y[fold != j] + 1L, 2L) >= 2L),
              all(tabulate(y[fold == j] + 1L, 2L) >= 1L))
  }
  fold
}

MtpRareCVGlmnet <- R6::R6Class(
  "MtpRareCVGlmnet", inherit = MtpCheckedCVGlmnet,
  private = list(.train = function(task) {
    y <- as.integer(as.character(task$truth()))
    group_col <- task$col_roles$group
    group <- if (length(group_col)) task$data(cols = group_col)[[1]] else seq_along(y)
    foldid <- mtp_balanced_group_folds(y, group, min(10L, sum(y == 1L)))
    self$param_set$values$foldid <- foldid
    self$param_set$values$nfolds <- max(foldid)
    self$param_set$values$maxit <- 1000000L
    super$.train(task)
  })
)

mtp_classifier_error <- function(message, audit) {
  stop(structure(list(message = paste0("CLASSIFIER_FAILURE: ", message),
                      call = NULL, classifier_audit = audit),
                 class = c("mtp_classifier_error", "error", "condition")))
}

mtp_fit_classifier <- function(data, target, library, group = NULL,
                               prediction_data = NULL) {
  ns <- asNamespace("mlr3superlearner")
  ensemble <- get("make_base_learners", ns)(library, "binomial")
  mtp_fit_candidates(data, target, ensemble, group, prediction_data)
}

mtp_fit_candidates <- function(data, target, ensemble, group = NULL,
                               prediction_data = NULL) {
  ns <- asNamespace("mlr3superlearner")
  y <- as.integer(as.character(data[[target]]))
  stopifnot(length(y) == nrow(data), !anyNA(y), all(y %in% 0:1))
  data[[target]] <- y
  groups <- if (is.null(group)) seq_along(y) else data[[group]]
  stopifnot(length(groups) == length(y), !anyNA(groups))
  counts <- tabulate(y + 1L, 2L)
  audit <- list(version = MTP_CLASSIFIER_VERSION, n_rows = nrow(data),
    n_groups = length(unique(groups)), class_counts = counts,
    cv_mode = "legacy", folds = NULL, candidate_failures = list(),
    candidate_warnings = list(), selected = NULL, prediction_rows = 0L,
    cv_logloss_eps = MTP_CV_LOGLOSS_EPS, validation_diagnostics = list())
  if (min(counts) == 0L) mtp_classifier_error("Both classes are required.", audit)
  if (!length(ensemble)) mtp_classifier_error("No candidate learners.", audit)
  task <- get("make_mlr3_task", ns)(data, target, "binomial")
  if (!is.null(group)) task$set_col_roles(group, "group")
  features <- setdiff(names(data), target)
  if (!is.null(prediction_data)) {
    prediction_data <- as.data.frame(prediction_data)
    if (!is.null(group) && !group %in% names(prediction_data))
      prediction_data[[group]] <- seq_len(nrow(prediction_data))
    stopifnot(all(features %in% names(prediction_data)))
    prediction_data <- prediction_data[, features, drop = FALSE]
    audit$prediction_rows <- nrow(prediction_data)
  }
  rare <- !is.null(group) && min(counts) < 30L
  ensemble <- lapply(ensemble, function(a) {
    if (inherits(a, "LearnerClassifEarth")) {
      b <- MtpCheckedEarth$new()
    } else if (inherits(a, "LearnerClassifCVGlmnet")) {
      b <- MtpCheckedCVGlmnet$new()
    } else return(a)
    b$id <- a$id
    b$predict_type <- a$predict_type
    b$param_set$values <- a$param_set$values
    b
  })
  if (rare) {
    ensemble <- lapply(ensemble, function(a) {
      if (!inherits(a, "LearnerClassifCVGlmnet")) return(a)
      b <- MtpRareCVGlmnet$new()
      b$id <- a$id
      b$predict_type <- a$predict_type
      b$param_set$values <- a$param_set$values
      b
    })
  }
  ids <- vapply(ensemble, function(a) a$id, character(1))
  stopifnot(!anyDuplicated(ids))
  risk <- setNames(rep(NA_real_, length(ensemble)), ids)
  fail <- function(i, stage, message) {
    audit$candidate_failures[[length(audit$candidate_failures) + 1L]] <<-
      list(learner = ids[i], stage = stage, message = message)
  }
  attempt <- function(i, stage, expr) {
    warnings <- character()
    value <- tryCatch(withCallingHandlers(expr, warning = function(w) {
      warnings <<- unique(c(warnings, conditionMessage(w)))
      invokeRestart("muffleWarning")
    }), error = identity)
    if (length(warnings)) {
      audit$candidate_warnings[[length(audit$candidate_warnings) + 1L]] <<-
        list(learner = ids[i], stage = stage, messages = head(warnings, 25L))
    }
    # Finite probabilities do not establish convergence. This also rejects
    # explicitly nonconverged glmnet paths, including partially returned paths.
    if (!inherits(value, "error") && stage %in% c("validation", "full_fit") &&
        mtp_nonconvergence_warning(warnings))
      value <- simpleError("NONCONVERGENCE: optimization did not converge during candidate training.")
    if (inherits(value, "error")) fail(i, stage, conditionMessage(value))
    value
  }
  if (length(ensemble) > 1L) {
    resampling <- tryCatch({
      if (rare) {
        audit$cv_mode <- "balanced_grouped_rare"
        fold <- mtp_balanced_group_folds(y, groups)
        audit$folds <- max(fold)
        rs <- mlr3::rsmp("custom")
        rs$instantiate(task,
          train_sets = lapply(seq_len(max(fold)), function(j) which(fold != j)),
          test_sets = lapply(seq_len(max(fold)), function(j) which(fold == j)))
        rs
      } else {
        k <- get("set_folds", ns)(length(unique(groups)), "binomial", y, FALSE)
        k <- max(2L, as.integer(floor(k)))
        audit$folds <- k
        get("make_mlr3_resampling", ns)(task, k)
      }
    }, error = identity)
    if (inherits(resampling, "error"))
      mtp_classifier_error(conditionMessage(resampling), audit)
    for (i in seq_along(ensemble)) {
      rr <- attempt(i, "validation", mlr3::resample(task, ensemble[[i]], resampling))
      if (inherits(rr, "error")) next
      pred <- attempt(i, "validation_output", data.table::as.data.table(rr$prediction()))
      if (inherits(pred, "error")) next
      pred <- pred[order(pred$row_ids), ]
      if (!identical(as.integer(pred$row_ids), seq_len(nrow(data))) ||
          !mtp_valid_prob(pred$prob.1, nrow(data))) {
        fail(i, "validation_output", "Missing, nonfinite, or out-of-range validation probabilities.")
        next
      }
      truth_prob <- ifelse(y == 1L, pred$prob.1, 1 - pred$prob.1)
      raw_loss <- mean(vapply(split(-log(truth_prob), groups), mean, numeric(1)))
      audit$validation_diagnostics[[ids[i]]] <- list(
        raw_risk = raw_loss, min_truth_probability = min(truth_prob),
        wrong_boundary_predictions = sum(truth_prob == 0),
        lower_clipped_predictions = sum(truth_prob < MTP_CV_LOGLOSS_EPS),
        upper_clipped_predictions = sum(truth_prob > 1 - MTP_CV_LOGLOSS_EPS))
      score <- attempt(i, "validation_score", mtp_grouped_logloss(pred$prob.1, y, groups))
      if (inherits(score, "error")) next
      if (!is.finite(score)) {
        fail(i, "validation_score", "Nonfinite clipped validation log-loss.")
        next
      }
      risk[i] <- score
    }
    audit$risk <- risk
    good <- which(is.finite(risk))
    if (!length(good)) mtp_classifier_error("No candidate completed valid cross-validation.", audit)
    ordered <- good[order(risk[good])]
  } else {
    audit$cv_mode <- "single_candidate_no_selection"
    audit$risk <- risk
    ordered <- 1L
  }
  for (i in ordered) {
    fitted <- attempt(i, "full_fit", ensemble[[i]]$train(task))
    if (inherits(fitted, "error")) next
    p <- attempt(i, "full_fit_prediction", fitted$predict(task)$prob[, "1"])
    if (inherits(p, "error")) next
    if (!mtp_valid_prob(p, nrow(data))) {
      fail(i, "full_fit_prediction", "Invalid fitted class probabilities.")
      next
    }
    if (!is.null(prediction_data) && nrow(prediction_data)) {
      p <- attempt(i, "evaluation_prediction", fitted$predict_newdata(prediction_data)$prob[, "1"])
      # Evaluation rows may not select the learner in a cross-fitted estimator.
      if (inherits(p, "error"))
        mtp_classifier_error("Selected learner failed on evaluation rows.", audit)
      if (!mtp_valid_prob(p, nrow(prediction_data))) {
        fail(i, "evaluation_prediction", "Invalid probabilities on the estimator's evaluation rows.")
        mtp_classifier_error("Selected learner produced invalid evaluation probabilities.", audit)
      }
    }
    weights <- setNames(numeric(length(ensemble)), ids)
    weights[i] <- 1
    audit$selected <- ids[i]
    return(structure(list(learners = list(fitted), metalearner = NULL,
      weights = weights[order(names(weights))], risk = risk[order(names(risk))],
      outcome_type = "binomial", folds = audit$folds, x = features,
      discrete = TRUE, preds = NULL, classifier_audit = audit),
      class = "mlr3superlearner"))
  }
  mtp_classifier_error("No validated candidate supplied a usable final fit and predictions.", audit)
}
