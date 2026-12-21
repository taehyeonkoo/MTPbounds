# Ground truth: H = [-1,1]^2 (axis-aligned box), V = diag(1,4).
# dist_V(x,H)^2 = 1*max(|x1|-1,0)^2 + 4*max(|x2|-1,0)^2  (closed form).
suppressWarnings(suppressMessages(library(geometry)))
source("R/region_projection.R")   # run from the repository root: Rscript tests/test_geometry.R
set.seed(1)
corners <- as.matrix(expand.grid(c(-1,1), c(-1,1)))
H <- get_Ab_from_convhulln(rbind(corners, matrix(runif(40,-1,1), ncol=2)))  # box + interior points
stopifnot(nrow(H$pts) == 4L, setequal(H$vertex_idx, unique(as.integer(H$hull$hull))))
V <- diag(c(1,4)); rho <- 0.3
projection_context <- make_hull_projection_context(H$A, H$b, V, H$pts)
truth <- function(X) sqrt(pmax(abs(X[,1])-1,0)^2 + 4*pmax(abs(X[,2])-1,0)^2)
X <- as.matrix(expand.grid(seq(-2,2,by=0.05), seq(-2,2,by=0.05)))
inside_true <- truth(X) <= rho + 1e-10
in_off <- in_smoothed_hull(X, H$A, H$b, rho, V, geom="offset")
in_ex  <- in_smoothed_hull(X, H$A, H$b, rho, V, geom="exact", pts=H$pts)
in_ex_cached <- in_smoothed_hull(
  X, H$A, H$b, rho, V, geom="exact", pts=H$pts,
  projection_context=projection_context
)
stopifnot(identical(as.logical(in_ex), as.logical(in_ex_cached)))
cat(sprintf("membership on a %d-point grid:\n", nrow(X)))
cat(sprintf("  exact  vs truth: %d disagreements\n", sum(in_ex != inside_true)))
cat(sprintf("  offset vs truth: %d disagreements (%.1f%% of grid)  <- legacy region\n",
            sum(in_off != inside_true), 100*mean(in_off != inside_true)))
# facet-wise: top facet (normal e2). truth expands by rho/2 raw; offset by rho*sqrt(4)=2*rho
cat(sprintf("  top-facet expansion, raw units: truth %.3f | offset %.3f (factor %.1f too wide)\n",
            rho/2, rho*2, 4))
# projection/anchor check at a corner ray
x <- c(1.6, 1.6)
ex <- reg_proj(x, H$A, H$b, rho, epsilon=0.1, V, geom="exact", pts=H$pts)
of <- reg_proj(x, H$A, H$b, rho, epsilon=0.1, V, geom="offset")
prepared <- prepare_reg_projection(x, H$A, H$b, rho, V, geom="exact", pts=H$pts)
prepared_qp_cached <- prepare_reg_projection(
  x, H$A, H$b, rho, V, geom="exact", pts=H$pts,
  projection_context=projection_context
)
ex_cached <- apply_prepared_reg_projection(prepared, epsilon=0.1)
stopifnot(
  max(abs(prepared$pH - prepared_qp_cached$pH)) < 1e-12,
  max(abs(ex$pH_phi - ex_cached$pH_phi)) < 1e-12,
  max(abs(ex$pH - ex_cached$pH)) < 1e-12,
  identical(prepared$solver, "vertex"),
  !prepared$used_fallback
)
d0 <- truth(matrix(x,1)); dV <- function(a,b) sqrt(sum(diag(V)*(a-b)^2))
cat(sprintf("\ncorner point x=(1.6,1.6): dist_V(x,H)=%.4f\n", d0))
cat(sprintf("  exact : dist_to_Hrho=%.4f (truth %.4f) | anchor-to-H dist %.4f (should be < rho=%.2f => inside the collar)\n",
            ex$dist_to_Hrho, d0-rho, sqrt(pmax(abs(ex$pH_phi[1])-1,0)^2*1 + pmax(abs(ex$pH_phi[2])-1,0)^2*4), rho))
cat(sprintf("  offset: dist_to_Hrho=%.4f | hard proj (%.3f, %.3f) vs exact (%.3f, %.3f) -> corner discrepancy %.4f (V-dist)\n",
            of$dist_to_Hrho, of$pH[1], of$pH[2], ex$pH[1], ex$pH[2], dV(of$pH, ex$pH)))
# inward: exact erosion (dual norm) then exact expansion = opening, strictly inside H at corners
d_norm <- sqrt(rowSums((H$A %*% solve(V)) * H$A))
stopifnot(isTRUE(all.equal(projection_context$dual_facet_norm, d_norm)),
          all(in_ex == inside_true), all(in_ex_cached == inside_true))
b_er <- H$b - rho*d_norm
facet_context <- make_hull_projection_context(H$A, b_er, V, pts=NULL)
corner_probe <- matrix(c(0.999, 0.999), 1)   # near the H corner
in_open <- in_smoothed_hull(corner_probe, H$A, b_er, rho, V, geom="exact")
in_open_cached <- in_smoothed_hull(
  corner_probe, H$A, b_er, rho, V, geom="exact",
  projection_context=facet_context
)
in_H    <- in_smoothed_hull(corner_probe, H$A, H$b, 0,  V, geom="exact")
cat(sprintf("\ninward: corner probe (0.999,0.999) in H: %s | in exact opening: %s  (corner shaved off, as the opening requires)\n",
            in_H, in_open))
mid_probe <- matrix(c(0, 0.999), 1)  # mid-facet: opening should retain it (only corners shave)
cat(sprintf("        mid-facet probe (0,0.999) in exact opening: %s (mid-facet retained)\n",
            in_smoothed_hull(mid_probe, H$A, b_er, rho, V, geom="exact")))

stopifnot(
  sum(in_ex != inside_true) == 0L,
  identical(as.logical(in_open), as.logical(in_open_cached)),
  isTRUE(in_H), !isTRUE(in_open),
  isTRUE(in_smoothed_hull(mid_probe, H$A, b_er, rho, V, geom="exact"))
)

# A bad vertex representation may fall back to the equivalent facet QP, but an
# infeasible hull must fail. Neither path is allowed to return the outside point.
fallback <- project_to_base_hull(
  c(2, 0), H$A, H$b, V, pts = matrix(c(2, 0), nrow = 1)
)
stopifnot(fallback$used_fallback, identical(fallback$solver, "facet"))
infeasible_error <- try(
  project_to_base_hull(
    0, matrix(c(1, -1), ncol = 1), c(-1, -1), matrix(1),
    pts = matrix(0, nrow = 1)
  ),
  silent = TRUE
)
stopifnot(inherits(infeasible_error, "try-error"))

# One-dimensional hulls bypass qhull and reduce to an interval.
H1 <- get_Ab_from_convhulln(matrix(c(-2, -1, 0, 3), ncol = 1))
X1 <- matrix(seq(-3, 4, by = 0.05), ncol = 1)
truth1 <- pmax(-2 - X1[, 1], X1[, 1] - 3, 0)
inside1 <- in_smoothed_hull(
  X1, H1$A, H1$b, rho = 0.2, Vmat = matrix(1),
  geom = "exact", pts = H1$pts
)
stopifnot(sum(inside1 != (truth1 <= 0.2 + 1e-10)) == 0L)
cat("All exact-geometry assertions passed.\n")
