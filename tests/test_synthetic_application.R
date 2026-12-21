# No arguments: test the artificial input. Two arguments: also check one
# task from the unmodified publication runner against that exact input.
source("application/generate_synthetic.R")
source("application/publication_helpers.R")
args <- commandArgs(TRUE)
stopifnot(length(args) %in% c(0L, 2L))
d <- generate_synthetic()
stopifnot(identical(d, generate_synthetic()), isTRUE(attr(d, "synthetic")),
          nrow(d) == 303L, all(startsWith(d$newid, "SYNTHETIC-")),
          !anyDuplicated(d$newid), identical(d$cham, rep("SYNTHETIC", 303L)))
exposures <- grep("_kg_2_year_time_3$", names(d), value = TRUE)
stopifnot(length(exposures) == 7L, all(vapply(d[exposures], function(x)
  all(is.finite(x) & x > 0) && sum(x == max(x)) == 16L, logical(1))))

eligible <- complete.cases(d[c("momdl_age2", "educat_bl", "hbp_bl", "diab_bl",
                               "born_in_usa", "mhtn_time_3")])
y <- as.matrix(d[eligible, paste0("mhtn_time_", 3:5)])
last <- rowSums(!is.na(y))
stopifnot(sum(eligible) == 259L, sum(y[, 1]) == 39L,
          identical(tabulate(last, 3L), c(20L, 9L, 230L)),
          all(y[, 1] <= y[, 2], y[, 2] <= y[, 3], na.rm = TRUE))
for (arm in publication_arms) {
  a <- prepare_publication_data(d, arm)
  rows <- if (arm == "visit5_Hull") which(last == 3L) else seq_len(nrow(y))
  stopifnot(identical(as.numeric(a$Y), as.numeric(y[cbind(rows, last[rows])])),
            identical(unname(a$A), unname(as.matrix(d[which(eligible)[rows], exposures]))),
            all(table(a$Xd) > ncol(a$A) + ncol(a$Xc)))
}
cat("PASS synthetic data: 303 capped, 259 aligned, 230 period 5; all four arms\n")

if (length(args)) {
  stopifnot(identical(readRDS(args[1]), d))
  z <- readRDS(args[2])
  stopifnot(identical(z$status, "PASS"), is.null(z$error),
            identical(z$input_md5, unname(tools::md5sum(args[1]))),
            z$arm %in% publication_arms, z$id %in% 0:41, z$reduction == z$id %% 21L,
            z$policy == if (z$id < 21L) "joint" else "neo",
            identical(names(z$proposal), as.character(publication_L)))
  for (r in c(z$proposal, list(z$naive))) check_publication_fit(r, z$arm)
  # The same anchors and seed give the same centres and nondecreasing
  # identification widths as L increases, at each displacement level.
  centre <- vapply(z$proposal, function(r) (r$PI_l + r$PI_u) / 2, numeric(5))
  width <- vapply(z$proposal, function(r) r$PI_u - r$PI_l, numeric(5))
  stopifnot(max(abs(centre - centre[, 1])) < 1e-8, all(width >= -1e-8),
            all(width[, -1] >= width[, -ncol(width)] - 1e-8))
  if (z$arm == "main_Hull" && z$reduction == 0L) {
    for (r in c(z$proposal, list(z$naive))) {
      stopifnot(r$prop_outside == 0, max(abs(r$CI_contr)) < 1e-8)
    }
  }
  cat("PASS synthetic task:", z$arm, z$id, "four Proposal fits and one Naive MTP fit\n")
}
