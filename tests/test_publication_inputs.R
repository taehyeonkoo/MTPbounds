# Synthetic fixtures only; no CHAMACOS data are read or embedded.
source("application/publication_helpers.R")
set.seed(314)
n <- 259L
fake <- data.frame(newid = seq_len(n))
for (nm in c("op", "pyr", "carb", "neo", "mn", "gly", "paraq"))
  fake[[paste0(nm, "_kg_2_year_time_3")]] <- runif(n)
fake$mhtn_time_5 <- rep(0:1, length.out = n)
fake$mhtn_time_5[1:29] <- NA
fake$mhtn_time_4 <- rep(1L, n)
fake$mhtn_time_4[1:20] <- NA
fake$mhtn_time_3 <- rep(0L, n)
fake$momdl_age2 <- seq_len(n) / 10
fake$educat_bl <- rep(1:3, length.out = n)
fake$hbp_bl <- fake$diab_bl <- fake$born_in_usa <- 0L
a <- prepare_publication_data(fake, "main_Hull")
b <- prepare_publication_data(fake, "visit5_Hull")
stopifnot(length(a$Y) == 259L, length(b$Y) == 230L,
  all(a$Y[1:20] == 0), all(a$Y[21:29] == 1),
  identical(unname(a$A[, 4]), fake$neo_kg_2_year_time_3),
  identical(unname(b$A[, 4]), fake$neo_kg_2_year_time_3[-(1:29)]),
  identical(a, prepare_publication_data(fake, "main_HDR")),
  identical(a, prepare_publication_data(fake, "crossfit_Hull")))
fake$diab_bl[100] <- NA
stopifnot(inherits(try(prepare_publication_data(fake, "main_Hull"), silent = TRUE), "try-error"))
cat("PASS synthetic period fallback, sample selection, column order, and complete-case guard\n")

# Inspect arguments without fitting: verify both policy maps and every arm.
reg_proj_PI <- function(...) list(...)
for (arm in publication_arms) for (policy in c("joint", "neo"))
  for (reduction in 0:20) for (naive in c(FALSE, TRUE)) {
    cfg <- fit_publication(a, arm, policy, reduction, .15, naive)
    expected <- a$A
    columns <- if (policy == "joint") 1:7 else 4L
    expected[, columns] <- (1 - reduction / 100) * expected[, columns]
    stopifnot(identical(cfg$d_fun(a$A), expected),
      cfg$CV == as.integer(arm == "crossfit_Hull"), cfg$K == 5L,
      cfg$J == if (naive) 1L else 5L, cfg$M == 200L,
      cfg$alpha == .05, cfg$rho == .05, cfg$q_Lip == .99,
      cfg$smooth_dir == "outward", cfg$geom == "exact", cfg$method == "DR",
      cfg$positivity == naive, all(cfg$L.vec == if (naive) 0 else .15),
      cfg$est_method == if (arm == "main_HDR") "HDR" else "Hull")
  }
cat("PASS both policy maps, all 21 reductions, four arms, and both estimator settings\n")
