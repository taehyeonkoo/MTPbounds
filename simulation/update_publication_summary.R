#!/usr/bin/env Rscript
# Replace only the 64 DGP3 Proposal rows; keep the verified comparator archives.
args <- commandArgs(TRUE)
if (length(args) != 2L) stop("Usage: Rscript simulation/update_publication_summary.R DGP3_RESULTS_DIR OUTPUT_DIR")
if (dir.exists(args[2])) stop("Choose a new output directory.")
tab <- read.delim("publication/simulation_summary.tsv")
wanted <- which(tab$dgp == "DGP3" & tab$method == "estimated")
files <- list.files(args[1], pattern = "^sim_DGP3_.*_est_.*\\.RData$", recursive = TRUE, full.names = TRUE)
stopifnot(length(wanted) == 64L, length(files) == 64L)
seen <- integer()
for (file in files) {
  e <- new.env(parent = emptyenv())
  load(file, envir = e)
  r <- e$results; m <- e$run_metadata; s <- m$settings
  stopifnot(m$classifier_implementation == "guarded_discrete_logloss_trial_20261102",
    m$classifier_cv_logloss_eps == 1e-15, m$geometry == "exact", m$smooth_dir == "outward",
    m$split_frac == 0, m$true_tau_n_mc == 1000000, m$true_tau_seed == 271828,
    s$p_dim == 2, s$K == 5, s$J == 5, s$M == 200, s$alpha == .05, s$rho == .05,
    s$q_lip == .99, s$hdr_alpha == .01, s$l_scale == 1, s$estimator == "DR",
    identical(as.integer(m$rep_ids), 1:500), nrow(r) == 500L,
    !any(r$error), all(r$geometry_certified), all(r$r_out_fit_failures == 0L),
    all(is.finite(r$CI_lower)), all(is.finite(r$CI_upper)),
    all(r$covered %in% 0:1))
  j <- which(tab$dgp == s$dgp & tab$q_mod == s$q_mod & tab$n == s$n &
    tab$c_val == s$c_val & tab$CV == s$CV & tab$region == s$region & tab$method == s$method)
  stopifnot(length(j) == 1L, j %in% wanted, !j %in% seen)
  tab$coverage[j] <- mean(r$covered)
  tab$mean_CI_w[j] <- mean(r$CI_upper - r$CI_lower)
  tab$source_run[j] <- basename(normalizePath(args[1]))
  seen <- c(seen, j)
}
stopifnot(setequal(seen, wanted))
dir.create(args[2], recursive = TRUE)
write.table(tab, file.path(args[2], "simulation_summary.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
stopifnot(file.copy("publication/trimming_summary.tsv", args[2], overwrite = FALSE))
cat("Verified 64 cells x 500 repetitions; remaining publication rows unchanged.\n")
