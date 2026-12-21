#!/usr/bin/env Rscript
# Aggregate complete task grids only; summaries remain restricted study outputs.
args <- commandArgs(TRUE)
if (length(args) < 3L) stop("Usage: Rscript application/summarize_publication.R RESULTS_DIR OUTPUT_DIR ARM [ARM ...]")
source("application/publication_helpers.R")
Sys.umask("0077")
arms <- args[-c(1, 2)]
stopifnot(all(arms %in% publication_arms), !anyDuplicated(arms))
if (dir.exists(args[2])) stop("Choose a new output directory.")
rows <- audits <- list()
fingerprints <- list()
for (arm in arms) for (id in 0:41) {
  z <- readRDS(file.path(args[1], arm, sprintf("task_%03d.rds", id)))
  stopifnot(identical(z$status, "PASS"), is.null(z$error), z$arm == arm, z$id == id,
    z$reduction == id %% 21L, z$policy == if (id < 21) "joint" else "neo",
    setequal(names(z$proposal), as.character(publication_L)))
  if (is.null(fingerprints[[arm]])) fingerprints[[arm]] <- list(z$input_md5, z$source_md5)
  stopifnot(identical(fingerprints[[arm]], list(z$input_md5, z$source_md5)))
  check_publication_fit(z$naive, arm)
  for (L in publication_L) {
    r <- z$proposal[[as.character(L)]]
    check_publication_fit(r, arm)
    rows[[length(rows) + 1L]] <- data.frame(arm, policy = z$policy, reduction = z$reduction, L,
      n = length(r$r_in_global), lower = r$CI_contr[1], upper = r$CI_contr[2],
      std_lower = z$naive$CI_contr[1], std_upper = z$naive$CI_contr[2],
      outside = r$prop_outside, PI_lower = max(r$PI_contr_l), PI_upper = min(r$PI_contr_u))
  }
  fits <- c(z$proposal, list(naive = z$naive))
  for (nm in names(fits)) audits[[length(audits) + 1L]] <- data.frame(arm,
    policy = z$policy, reduction = z$reduction, fit = nm,
    classifier_failures = fits[[nm]]$diagnostics$r_out_fit_failures,
    small_class_events = fits[[nm]]$diagnostics$r_out_small_class_events)
}
dir.create(args[2], recursive = TRUE)
write.csv(do.call(rbind, rows), file.path(args[2], "application_results_updated.csv"), row.names = FALSE)
write.csv(do.call(rbind, audits), file.path(args[2], "comparison.csv"), row.names = FALSE)
cat("ALL_PASSED:", 42L * length(arms), "tasks; restricted summaries saved.\n")
