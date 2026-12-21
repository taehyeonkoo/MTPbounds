# =============================================================================
# HDR Contour Plot based on known true distribution
# =============================================================================
# source("simulate_data.R") before running.
# =============================================================================
source("R/simulate_data.R")   # run from the repository root
library(ggplot2)
library(patchwork)
library(mvtnorm)

# =============================================================================
# 1. True density on a uniform grid
# =============================================================================

true_density_grid <- function(xd_grp, dgp_name,
                              n_grid  = 200,
                              x_range = NULL,
                              y_range = NULL) {
  
  dgp <- dgp_params[[dgp_name]]
  Sig <- Sigma_XD[[as.character(xd_grp)]]
  mu  <- mu_A(xd_grp, dgp$delta)[1, ]
  
  sd_val <- sqrt(max(diag(Sig)))
  if (is.null(x_range)) x_range <- mu[1] + c(-4.5, 4.5) * sd_val
  if (is.null(y_range)) y_range <- mu[2] + c(-4.5, 4.5) * sd_val
  
  grid_x <- seq(x_range[1], x_range[2], length.out = n_grid)
  grid_y <- seq(y_range[1], y_range[2], length.out = n_grid)
  grid   <- expand.grid(A1 = grid_x, A2 = grid_y)
  
  if (dgp$dist == "normal") {
    grid$density <- dmvnorm(as.matrix(grid), mean = mu, sigma = Sig)
  } else if (dgp$dist == "t") {
    df_val  <- dgp$df
    sigma_t <- Sig * (df_val - 2) / df_val
    grid$density <- dmvt(as.matrix(grid), delta = mu,
                         sigma = sigma_t, df = df_val, log = FALSE)
  }
  grid
}

# =============================================================================
# 2. HDR density thresholds via cumulative probability mass on a uniform grid
# =============================================================================

hdr_thresholds <- function(grid, probs) {
  n_pts <- round(sqrt(nrow(grid)))
  dx    <- diff(range(grid$A1)) / (n_pts - 1)
  dy    <- diff(range(grid$A2)) / (n_pts - 1)
  cell  <- dx * dy
  
  ord       <- order(grid$density, decreasing = TRUE)
  dens_sort <- grid$density[ord]
  cum_prob  <- cumsum(dens_sort * cell)
  
  sapply(probs, function(p) {
    idx <- which(cum_prob >= p)[1]
    if (is.na(idx)) return(min(dens_sort))
    dens_sort[idx]
  })
}

# =============================================================================
# 3. Main plot function
# =============================================================================

plot_hdr <- function(dgp_name     = "DGP2",
                     c_val        = 0.7,
                     which_expose = 1,
                     Q_name       = "Q1",
                     n_plot       = 500,
                     seed         = 1,
                     hdr_probs    = c(0.95, 0.99),
                     n_grid       = 200,
                     point_size   = 1.8,
                     alpha_obs    = 0.45,
                     alpha_int    = 0.85) {
  
  dgp   <- dgp_params[[dgp_name]]
  Q_fun <- outcome_models[[Q_name]]$fun
  
  df <- generate_sample(n = n_plot, delta = dgp$delta,
                        dist = dgp$dist, df = dgp$df, seed = seed)
  df <- attach_outcome(df, Q_fun)
  df <- attach_intervention(df, c_val, which_expose = which_expose)
  
  col_obs <- "#555555"
  col_int <- "#b2182b"
  
  # -------------------------------------------------------------------
  # Band structure (works for any number of HDR levels):
  #   probs_sorted ascending  => thresh descending (higher prob = lower cutoff)
  #   fill_breaks = c(0, thresh[n], ..., thresh[1], Inf)
  #   bands from inside out:
  #     [thresh[1], Inf]          = innermost HDR (smallest prob) = darkest
  #     [thresh[2], thresh[1]]    = next band
  #     ...
  #     [0, thresh[n]]            = outside all HDRs              = white
  # -------------------------------------------------------------------
  probs_sorted <- sort(hdr_probs)                    # ascending prob
  n_levels     <- length(probs_sorted)
  
  # Colors: darkest for innermost (smallest HDR), lightest for outermost
  # n_levels bands total — no outside band needed
  band_cols <- colorRampPalette(c("#2e8b57", "#a8d5b5"))(n_levels)
  # band_cols[1] = darkest = innermost (smallest prob e.g. 95%)
  # band_cols[n] = lightest = outermost (largest prob e.g. 99%)
  
  # Labels: innermost first
  band_labels <- sprintf("%g%% HDR", round(100 * probs_sorted,3))
  
  # ==========================================================================
  make_panel <- function(xd_grp) {
    
    sub <- df[df$X_D == xd_grp, ]
    
    # Base grid range on true distribution so contours are never clipped,
    # then expand to include any intervened points outside that range
    dgp_grp <- dgp_params[[dgp_name]]
    Sig_grp <- Sigma_XD[[as.character(xd_grp)]]
    rho_grp <- unname(cov2cor(Sig_grp)[1, 2])
    mu_grp  <- mu_A(xd_grp, dgp_grp$delta)[1, ]
    sd_grp  <- sqrt(diag(Sig_grp))
    k       <- 4.5
    x_range <- range(c(mu_grp[1] + c(-k, k) * sd_grp[1], sub$A1d)) + c(-0.3, 0.3)
    y_range <- range(c(mu_grp[2] + c(-k, k) * sd_grp[2], sub$A2d)) + c(-0.3, 0.3)
    
    dens_grid <- true_density_grid(xd_grp   = xd_grp,
                                   dgp_name = dgp_name,
                                   n_grid   = n_grid,
                                   x_range  = x_range,
                                   y_range  = y_range)
    
    # thresh[i] = density cutoff for probs_sorted[i]
    # thresh is descending (higher prob => lower cutoff)
    thresh <- hdr_thresholds(dens_grid, probs = probs_sorted)
    
    # fill_breaks: only cover inside regions — no leading 0 so outside is unfilled
    # thresh is descending density: thresh[1] > thresh[2] > ...
    # sorted ascending for breaks: c(thresh[n], ..., thresh[1], Inf)
    fill_breaks <- c(rev(thresh), Inf)
    
    # Point data
    obs_df  <- data.frame(x = sub$A1,  y = sub$A2,  type = "Observed")
    int_df  <- data.frame(x = sub$A1d, y = sub$A2d, type = "Intervened")
    plot_df <- rbind(obs_df, int_df)
    plot_df$type <- factor(plot_df$type, levels = c("Observed", "Intervened"))
    
    # Assign each grid point to an HDR band manually so colors are reliable
    # band 0 = outside all HDRs (NA = not drawn)
    # band k = inside probs_sorted[k] HDR
    dens_grid$band <- NA_character_
    for (k in seq_along(thresh)) {
      dens_grid$band[dens_grid$density >= thresh[k]] <-
        sprintf("%g%% HDR", round(100 * probs_sorted[k],3))
    }
    # Only keep points inside at least one HDR level
    raster_df <- dens_grid[!is.na(dens_grid$band), ]
    raster_df$band <- factor(raster_df$band,
                             levels = sprintf("%g%% HDR",
                                              round(100 * probs_sorted,3)))
    # band_cols[1] = darkest = innermost (smallest HDR prob)
    # band_cols[n] = lightest = outermost (largest HDR prob)
    names(band_cols) <- sprintf("%g%% HDR", round(100 * probs_sorted,3))
    
    ggplot() +
      geom_raster(
        data  = raster_df,
        aes(x = A1, y = A2, fill = band),
        alpha = 0.55
      ) +
      scale_fill_manual(
        name   = NULL,
        values = band_cols
      ) +
      geom_contour(
        data      = dens_grid,
        aes(x = A1, y = A2, z = density),
        breaks    = thresh,
        color     = "#1a5c35",
        linewidth = 0.65
      ) +
      geom_point(
        data = plot_df,
        aes(x = x, y = y, shape = type, color = type, alpha = type),
        size = point_size
      ) +
      scale_color_manual(
        name   = NULL,
        values = c("Observed" = col_obs, "Intervened" = col_int)
      ) +
      scale_shape_manual(
        name   = NULL,
        values = c("Observed" = 16, "Intervened" = 17)
      ) +
      scale_alpha_manual(
        values = c("Observed" = alpha_obs, "Intervened" = alpha_int),
        guide  = "none"
      ) +
      labs(
        x     = expression(A[1]),
        y     = expression(A[2]),
        title = bquote(X == .(xd_grp) ~ "(" * rho == .(rho_grp) * ")")
      ) +
      theme_classic(base_size = 12) +
      theme(
        # plot.title      = element_text(size = 12, face = "bold", hjust = 0.5),
        legend.position = "bottom",
        plot.title = element_text(size =18, face = "bold", hjust = 0.5),
        # plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.title = element_text(size = 18),
        axis.text = element_text(size = 18),
        legend.title = element_text(size = 18),
        legend.text = element_text(size = 18),
        panel.border    = element_rect(color = "grey70", fill = NA,
                                       linewidth = 0.4)
      ) +
      # Merge color+shape into one legend entry to avoid duplicate override.aes
      guides(
        color = guide_legend(order = 1,
                             override.aes = list(size = 3, alpha = 1,
                                                 shape = c(16, 17))),
        shape = "none",
        fill  = guide_legend(order = 2)
      )
  }
  
  p0 <- make_panel(0)
  p1 <- make_panel(1)
  
  (p0 | p1) +
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom") 
    
}

# =============================================================================
# 4. Example usage
# =============================================================================

# source("simulate_data.R")
# p <- plot_hdr(dgp_name = "DGP2")
# print(p)

#
# Single HDR level:
p <- plot_hdr(dgp_name = "DGP2", hdr_probs = c(0.9999))
p
FIG_DIR <- Sys.getenv("PLOT_DIR", "figures/simulation")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(FIG_DIR, "hdr_DGP2.pdf"), plot = p, width = 10, height = 5)

#
# Shift second exposure:
# p <- plot_hdr(dgp_name = "DGP2", which_expose = 2, hdr_probs = c(0.95, 0.99))

cat("=== plot_hdr.R loaded ===\n")
cat("Usage: p <- plot_hdr(dgp_name='DGP2')\n")

# =============================================================================
# Report: proportion of intervened points outside HDR by X_D group
# =============================================================================
# source("simulate_data.R") before running.
# =============================================================================

report_outside_hdr <- function(dgp_name     = "DGP2",
                               c_val        = 0.8,
                               which_expose = 1,
                               Q_name       = "Q1",
                               n_plot       = 500,
                               seed         = 1,
                               hdr_probs    = c(0.95, 0.99),
                               n_grid       = 200) {
  
  dgp   <- dgp_params[[dgp_name]]
  Q_fun <- outcome_models[[Q_name]]$fun
  
  df <- generate_sample(n = n_plot, delta = dgp$delta,
                        dist = dgp$dist, df = dgp$df, seed = seed)
  df <- attach_outcome(df, Q_fun)
  df <- attach_intervention(df, c_val, which_expose = which_expose)
  
  probs_sorted <- sort(hdr_probs)
  
  results <- list()
  
  for (xd_grp in c(0, 1)) {
    
    sub <- df[df$X_D == xd_grp, ]
    
    # Build density grid for this group
    dgp_grp <- dgp_params[[dgp_name]]
    Sig_grp <- Sigma_XD[[as.character(xd_grp)]]
    mu_grp  <- mu_A(xd_grp, dgp_grp$delta)[1, ]
    sd_grp  <- sqrt(diag(Sig_grp))
    k       <- 4.5
    x_range <- range(c(mu_grp[1] + c(-k, k) * sd_grp[1], sub$A1d)) + c(-0.3, 0.3)
    y_range <- range(c(mu_grp[2] + c(-k, k) * sd_grp[2], sub$A2d)) + c(-0.3, 0.3)
    
    dens_grid <- true_density_grid(xd_grp   = xd_grp,
                                   dgp_name = dgp_name,
                                   n_grid   = n_grid,
                                   x_range  = x_range,
                                   y_range  = y_range)
    
    thresh <- hdr_thresholds(dens_grid, probs = probs_sorted)
    
    # For each intervened point, evaluate true density
    int_pts <- as.matrix(sub[, c("A1d", "A2d")])
    if (dgp$dist == "normal") {
      Sig <- Sigma_XD[[as.character(xd_grp)]]
      mu  <- mu_grp
      int_dens <- dmvnorm(int_pts, mean = mu, sigma = Sig)
    } else if (dgp$dist == "t") {
      df_val  <- dgp$df
      Sig     <- Sigma_XD[[as.character(xd_grp)]]
      sigma_t <- Sig * (df_val - 2) / df_val
      int_dens <- dmvt(int_pts, delta = mu_grp,
                       sigma = sigma_t, df = df_val, log = FALSE)
    }
    
    n_int <- nrow(sub)
    
    # For each HDR level, count how many intervened points are outside
    for (k_idx in seq_along(probs_sorted)) {
      p     <- probs_sorted[k_idx]
      t_val <- thresh[k_idx]
      
      n_outside  <- sum(int_dens < t_val)
      pct_outside <- 100 * n_outside / n_int
      
      results[[length(results) + 1]] <- data.frame(
        X_D       = xd_grp,
        HDR_level = sprintf("%g%%", round(100 * p)),
        n_total   = n_int,
        n_outside = n_outside,
        pct_outside = round(pct_outside, 1)
      )
    }
  }
  
  out <- do.call(rbind, results)
  rownames(out) <- NULL
  
  # Pretty print
  cat(sprintf("\n=== Intervention overlap report ===\n"))
  cat(sprintf("DGP: %s | c = %.1f | Exposure(s) shifted: %s\n",
              dgp_params[[dgp_name]]$label, c_val,
              paste(which_expose, collapse = ",")))
  cat(sprintf("n per group ~ %d\n\n", round(n_plot / 2)))
  
  for (xd_grp in c(0, 1)) {
    cat(sprintf("X_D = %d:\n", xd_grp))
    sub_out <- out[out$X_D == xd_grp, ]
    for (i in seq_len(nrow(sub_out))) {
      cat(sprintf("  Outside %s HDR: %d / %d  (%.1f%%)\n",
                  sub_out$HDR_level[i],
                  sub_out$n_outside[i],
                  sub_out$n_total[i],
                  sub_out$pct_outside[i]))
    }
    cat("\n")
  }
  
  invisible(out)
}

# =============================================================================
# Example usage
# =============================================================================

# source("simulate_data.R")
# report_outside_hdr(dgp_name = "DGP2")
report_outside_hdr(dgp_name = "DGP2", hdr_probs = c(0.9999))

# report_outside_hdr(dgp_name = "DGP2", which_expose = 2, hdr_probs = c(0.95, 0.99))
# tbl <- report_outside_hdr(dgp_name = "DGP3", c_val = 1.3)
# print(tbl)   # returns a data frame silently

cat("=== report_overlap.R loaded ===\n")
cat("Usage: report_outside_hdr(dgp_name = 'DGP2')\n")
