#!/usr/bin/env Rscript
# Fully artificial aligned input for exercising the CHAMACOS publication code.
# No participant data, estimates from individual records, or file inputs.
generate_synthetic <- function() {
  set.seed(73041L, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  n <- 303L
  # Use the counts in Sections 7 and D.1. The split of the 44 exclusions,
  # covariate distributions, factor loadings and outcome law are illustrative.
  keep <- seq_len(259L)
  excluded <- setdiff(seq_len(n), keep)
  education <- sample(1:3, n, replace = TRUE, prob = c(.44, .36, .20))
  age <- pmin(44L, pmax(17L, round(rnorm(n, 26 + education, 5))))
  dat <- data.frame(
    newid = sprintf("SYNTHETIC-%04d", seq_len(n)),
    cham = "SYNTHETIC", # required only by the legacy correlation plot
    momdl_age2 = age, educat_bl = education,
    hbp_bl = rbinom(n, 1, .06), diab_bl = rbinom(n, 1, .04),
    born_in_usa = rbinom(n, 1, .2)
  )
  # Tune the two shared factors and low-exposure mixture to the aggregate
  # overlap in Table S4 and the correlations in Figure S10, not to outcomes.
  exposure_names <- paste0(c("op", "pyr", "carb", "neo", "mn", "gly", "paraq"),
                           "_kg_2_year_time_3")
  f <- c(.79, .87, .89, .45, .96, .09, .28)
  g <- c(.18, -.08, 0, .75, 0, .64, .80)
  log_sd <- c(.85, .85, .85, .40, .85, 1.10, 1.10)
  scales <- c(100, 25, 40, 10, 80, 120, 20)
  draw <- function(n) {
    z <- outer(rnorm(n), f) + outer(rnorm(n), g) +
      sweep(matrix(rnorm(n * 7L), n), 2, sqrt(1 - f^2 - g^2), "*")
    a <- exp(sweep(z, 2, log_sd, "*"))
    # A common group indicator makes jointly low exposures more frequent.
    u <- runif(n)
    a[u < .40, 1:5] <- .05 * a[u < .40, 1:5]
    a[u < .20, 6:7] <- .05 * a[u < .20, 6:7]
    sweep(a, 2, scales, "*")
  }
  A <- draw(n)
  # Four earlier-period exposure vectors replace missing third-period vectors.
  earlier <- sample(keep, 4L)
  A[earlier[1:3], ] <- draw(3L)
  A[earlier[4], ] <- draw(1L)
  caps <- apply(A, 2, quantile, probs = .95, names = FALSE)
  for (j in seq_along(caps)) dat[[exposure_names[j]]] <- pmin(A[, j], caps[j])

  # Simulate cumulative hypertension. Select exactly 39 positives at period 3
  # in the analysis sample, then simulate subsequent incident events.
  score <- .055 * (age - 27) + .7 * dat$hbp_bl + .45 * dat$diab_bl +
    .25 * log(dat$neo_kg_2_year_time_3 / 10) - .1 * (education - 2)
  y3 <- integer(n)
  y3[sample(keep, 39L, prob = exp(score[keep]))] <- 1L
  y3[excluded] <- rbinom(length(excluded), 1, plogis(-2 + score[excluded]))
  y4 <- pmax(y3, rbinom(n, 1, plogis(-2.3 + score)))
  y5 <- pmax(y4, rbinom(n, 1, plogis(-2 + score)))
  missing5 <- sample(keep, 29L)
  y5[missing5] <- NA_integer_
  y4[missing5[1:20]] <- NA_integer_
  y3[excluded[1:26]] <- y4[excluded[1:26]] <- y5[excluded[1:26]] <- NA_integer_
  dat$hbp_bl[excluded[27:44]] <- NA_integer_
  dat$mhtn_time_3 <- y3
  dat$mhtn_time_4 <- y4
  dat$mhtn_time_5 <- y5
  dat <- dat[sample.int(n), ]
  rownames(dat) <- NULL
  attr(dat, "synthetic") <- TRUE
  dat
}

if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  if (length(args) != 1L || !grepl("synthetic.*[.]rds$", basename(args[1]), ignore.case = TRUE))
    stop("Usage: Rscript --vanilla application/generate_synthetic.R PATH/synthetic.rds")
  dir.create(dirname(args[1]), recursive = TRUE, showWarnings = FALSE)
  if (file.exists(args[1])) stop("Output already exists; choose a new path.")
  tmp <- tempfile(tmpdir = dirname(args[1]))
  tryCatch({
    saveRDS(generate_synthetic(), tmp, version = 2)
    if (!file.link(tmp, args[1])) stop("Could not create new output file.")
  }, finally = unlink(tmp))
  cat("SYNTHETIC ONLY: 303 artificial records; no participant data used.\n")
}
