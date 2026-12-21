#!/usr/bin/env Rscript
# One policy/reduction task: four Proposal fits and one Naive MTP fit.
args <- commandArgs(TRUE)
if (length(args) != 4L) stop("Usage: Rscript application/run_publication.R ALIGNED.rds OUTPUT_DIR ARM TASK_ID")
source("application/publication_helpers.R")
source("R/partial_id.R")
lgr::get_logger("mlr3")$set_threshold("error")
Sys.umask("0077")
arm <- args[3]
id <- suppressWarnings(as.integer(args[4]))
stopifnot(arm %in% publication_arms, !is.na(id), id %in% 0:41)
policy <- if (id < 21L) "joint" else "neo"
reduction <- id %% 21L
dest <- file.path(args[2], arm)
dir.create(dest, recursive = TRUE, showWarnings = FALSE)
path <- file.path(dest, sprintf("task_%03d.rds", id))
lock <- paste0(path, ".lock")
if (file.exists(path) || file.exists(paste0(path, ".partial"))) stop("Result exists; choose a new output directory.")
if (!dir.create(lock, showWarnings = FALSE)) stop("Task already running or interrupted; inspect its lock.")
data <- prepare_publication_data(readRDS(args[1]), arm)
out <- list(arm = arm, id = id, policy = policy, reduction = reduction, status = "RUNNING",
  input_md5 = unname(tools::md5sum(args[1])), proposal = list(), naive = NULL,
  source_md5 = tools::md5sum(c(list.files("R", pattern = "\\.R$", full.names = TRUE),
    "application/publication_helpers.R", "application/run_publication.R")),
  session = capture.output(sessionInfo()), warnings = character(), error = NULL)
tryCatch(withCallingHandlers({
  for (L in publication_L) {
    r <- fit_publication(data, arm, policy, reduction, L)
    check_publication_fit(r, arm)
    out$proposal[[as.character(L)]] <- r
    saveRDS(out, paste0(path, ".partial"), version = 2)
    cat("COMPLETE", arm, policy, reduction, "L =", L, "\n")
  }
  out$naive <- fit_publication(data, arm, policy, reduction, 0, naive = TRUE)
  check_publication_fit(out$naive, arm)
  out$status <- "PASS"
}, warning = function(w) {
  out$warnings <<- unique(c(out$warnings, conditionMessage(w)))
  invokeRestart("muffleWarning")
}), error = function(e) {out$status <<- "FAIL"; out$error <<- conditionMessage(e)})
saveRDS(out, path, version = 2)
if (file.exists(paste0(path, ".partial"))) unlink(paste0(path, ".partial"))
unlink(lock, recursive = TRUE)
cat("TASK", arm, id, out$status, out$error, "\n")
if (out$status != "PASS") quit(status = 1L)
