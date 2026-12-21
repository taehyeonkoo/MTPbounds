# The input is the study's already preprocessed, participant-aligned data.
# These helpers do not redo wave alignment or carry-forward preprocessing.
publication_arms <- c("main_Hull", "visit5_Hull", "main_HDR", "crossfit_Hull")
publication_L <- c(0, .15, .3, .6)

prepare_publication_data <- function(aligned, arm) {
  stopifnot(arm %in% publication_arms)
  exposures <- paste0(c("op", "pyr", "carb", "neo", "mn", "gly", "paraq"), "_kg_2_year_time_3")
  outcomes <- if (arm == "visit5_Hull") "mhtn_time_5" else paste0("mhtn_time_", 5:3)
  fields <- c("newid", exposures, outcomes, "momdl_age2", "educat_bl", "hbp_bl", "diab_bl", "born_in_usa")
  stopifnot(all(fields %in% names(aligned)))
  dat <- as.data.frame(aligned)[fields]
  y <- dat[[outcomes[1]]]
  for (nm in outcomes[-1]) y[is.na(y)] <- dat[[nm]][is.na(y)]
  dat[outcomes] <- NULL
  dat$Y_outcome <- y
  # Preserve the original complete-case filter, including baseline fields
  # that were retained for filtering but not used as adjustment covariates.
  dat <- dat[!is.na(dat$Y_outcome), , drop = FALSE]
  rownames(dat) <- NULL
  dat <- na.omit(dat)
  ans <- list(Y = dat$Y_outcome, A = as.matrix(dat[exposures]),
    Xc = as.matrix(dat["momdl_age2"]), Xd = as.matrix(dat["educat_bl"]))
  expected_n <- if (arm == "visit5_Hull") 230L else 259L
  if (length(ans$Y) != expected_n) stop("Unexpected analysis sample; check the aligned input version.")
  stopifnot(all(ans$Y %in% 0:1), nrow(unique(as.data.frame(ans$Xd))) == 3L)
  ans
}

fit_publication <- function(data, arm, policy, reduction, L, naive = FALSE) {
  stopifnot(arm %in% publication_arms, policy %in% c("joint", "neo"),
    reduction %in% 0:20, L %in% publication_L)
  const.red <- 1 - reduction / 100
  d_fun <- function(a, Xc = NULL, Xd = NULL) {
    columns <- if (policy == "joint") 1:7 else 4L
    a[, columns] <- const.red * a[, columns]
    a
  }
  set.seed(5)
  do.call(reg_proj_PI, c(data, list(d_fun = d_fun,
    CV = as.integer(arm == "crossfit_Hull"), K = 5L,
    alpha = .05, rho = .05, smooth_dir = "outward", geom = "exact",
    L.vec = rep(if (naive) 0 else L, 3L), q_Lip = .99,
    J = if (naive) 1L else 5L, M = 200L, uniform = 1,
    verbose = FALSE, positivity = naive, boot_dist = "Rademacher",
    est_method = if (arm == "main_HDR") "HDR" else "Hull", method = "DR",
    outcome_library = c("earth", "glm", "gam", "glm_int"),
    classification_library = c("cv_glmnet", "bart"))))
}

check_publication_fit <- function(r, arm) {
  fields <- c("CI", "CI_contr", "PI_l", "PI_u", "PI_contr_l", "PI_contr_u",
    "CI_l_vec", "CI_u_vec", "CI_contr_l_vec", "CI_contr_u_vec",
    "sigma_l", "sigma_u", "r_in_global", "r_out_global_j1")
  stopifnot(all(fields %in% names(r)), all(is.finite(unlist(r[fields]))),
    r$CI[1] <= r$CI[2] + 1e-12, r$CI_contr[1] <= r$CI_contr[2] + 1e-12,
    r$diagnostics$r_out_fit_failures == 0L, isTRUE(r$diagnostics$geometry_certified),
    r$diagnostics$hull_failures == 0L, r$diagnostics$projection_failures == 0L,
    length(r$r_in_global) == if (arm == "visit5_Hull") 230L else 259L,
    length(r$diag_fold) == if (arm == "crossfit_Hull") 5L else 1L)
  stopifnot(length(r$classifier_audit) > 0L ||
    (r$prop_outside == 0 && all(r$r_in_global == 1)))
  for (entry in r$classifier_audit) {
    a <- entry$fit
    # The identity-policy inside ratio is exactly one, so no learner is fitted.
    if (is.null(a) && identical(entry$type, "inside") && all(r$r_in_global == 1)) next
    stopifnot(identical(a$version, "guarded_discrete_logloss_trial_20261102"),
      !is.null(a$selected), is.finite(a$risk[a$selected]),
      !any(vapply(a$candidate_failures, function(z) identical(z$learner, a$selected), logical(1))))
  }
  invisible(TRUE)
}
