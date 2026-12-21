rm(list=ls())
# =============================================================================
# chamacos_supplement_figures.R
# Supplement figures for the CHAMACOS application, in three parts:
#   A. Per-visit CI band and proportion-inside figures, from the .RData files
#      written by application/chamacos_analysis.R (no raw data needed).
#   B. Exposure correlation figure and PCA support diagnostics (requires the
#      restricted CHAMACOS data; skipped with a message if absent).
#   C. Inside-proportion diagnostic for the expanded and raw hulls
#      (also requires the restricted data; skipped if absent).
# Run from the repository root. Directories can be overridden by env vars.
# =============================================================================

library(ggplot2)
library(dplyr)
library(patchwork)

CHAM_DIR <- Sys.getenv("CHAM_DIR", "results/CHAMACOS_visits")
PLOT_DIR <- Sys.getenv("PLOT_DIR", "figures/chamacos_supplement")
dir.create(PLOT_DIR, recursive = TRUE, showWarnings = FALSE)

# ── 0. Configuration ─────────────────────────────────────────────────────────
TARGET_TIME  <- NULL
TARGET_SCALE <- 0
VIEW_MODE    <- "combined"
UNIF_MODE    <- "T"
# Margin a CI must clear zero by to count as "significant" (darker shading).
# Guards against floating-point-noise bounds (e.g. upper = -3e-17 or -1e-5)
# being treated as genuine exclusion of zero.
SIG_TOL      <- 1e-4

COV_TYPES <- c("Full", "Nocont", "Nodisc")
cov_labels <- c(
  "Full"    = "Full Covariates",
  "Nocont"  = "No Continuous Cov.",
  "Nodisc"  = "No Discrete Cov."
  # "Onlytrt" = "Treatment Only"
)

# d_labels <- c("1" = "d(a) = c * a (PCA)",
#               "2" = "d(a) = c * a (1)",
#               "3" = "d(a) = c * a (2)",
#               "4" = "d(a) = c * a (3)",
#               "5" = "d(a) = c * a (4)",
#               "6" = "d(a) = c * a (5)")
d_labels <- c("2" = "Intervene 1",
              "3" = "Intervene 2",
              "4" = "Intervene 3",
              "5" = "Intervene 4",
              "6" = "Intervene 5",
              "7" = "Intervene all",
              "8" = "Intervene 1 to 5",
              "9" = "Intervene 6 and 7"
              )
d_keys <- names(d_labels)

theme_pub <- theme_minimal(base_size = 20) +
  theme(legend.position = "bottom",
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.text = element_text(size = 18),
        legend.title = element_text(size = 18),
        legend.text = element_text(size = 18),)

type_colors <- c(
  "Standard MTP"    = "#000000",
  "Proposed" = "#0072B2",
  "OR"       = "#D55E00"
)
type_linetypes <- c(
  "Standard MTP"    = "dashed",
  "Proposed" = "solid",
  "OR"       = "solid"
)

# ── 1. Parse all filenames once ──────────────────────────────────────────────
parse_files <- function(dir) {
  files <- list.files(dir, pattern = "\\.RData$", full.names = TRUE)
  if (length(files) == 0) return(NULL)
  data.frame(file = files, stringsAsFactors = FALSE) %>%
    mutate(
      bn       = tools::file_path_sans_ext(basename(file)),
      cov_type = case_when(
        grepl("^Nocont-", bn)  ~ "Nocont",
        grepl("^Nodisc-", bn)  ~ "Nodisc",
        grepl("^Onlytrt-", bn) ~ "Onlytrt",
        TRUE                   ~ "Full"
      ),
      source = ifelse(grepl("-OR-", bn), "OR", "Proposed"),
      t0     = as.integer(sub(".*Time(\\d+)-.*", "\\1", bn)),
      scale0 = as.integer(sub(".*-scale(\\d+)-.*", "\\1", bn)),
      d0     = as.integer(sub(".*-d(\\d+)-.*", "\\1", bn)),
      cv0    = as.integer(sub(".*-CV(\\d+)-.*", "\\1", bn)),
      unif0  = as.integer(sub(".*-unif(\\d+)-.*", "\\1", bn)),
      est0   = sub(".*-est([A-Za-z]+)-.*", "\\1", bn),
      out0   = sub(".*-out(\\d+)-.*", "\\1", bn),
      job0   = as.integer(sub(".*-job(\\d+)$", "\\1", bn))
    )
}

all_files <- parse_files(CHAM_DIR)
if (is.null(all_files)) {
  cat(sprintf("No .RData files under '%s'; skipping Part A (run chamacos_analysis.R first).\n",
              CHAM_DIR))
  all_files <- data.frame(file = character(), bn = character(),
                          cov_type = character(), source = character(),
                          t0 = integer(), scale0 = integer(), d0 = integer(),
                          cv0 = integer(), unif0 = integer(), est0 = character(),
                          out0 = character(), job0 = integer(),
                          stringsAsFactors = FALSE)
}
cat(sprintf("Found %d total files (%s)\n", nrow(all_files),
            paste(sprintf("%s=%d", names(table(all_files$cov_type)),
                          as.integer(table(all_files$cov_type))), collapse = ", ")))

# ── 2. Interpolate significance boundaries ──────────────────────────────────
add_sig_interp <- function(df, tol = SIG_TOL) {
  df <- df %>% filter(!is.na(lower), !is.na(upper)) %>% arrange(pct_red)
  n <- nrow(df)
  if (n == 0) return(df %>% mutate(sig = logical(0)))
  df$sig <- with(df, lower > tol | upper < -tol)
  if (n < 2) return(df)

  new_pts <- list()
  for (i in seq_len(n - 1)) {
    if (df$sig[i] == df$sig[i + 1]) next
    x1 <- df$pct_red[i]; x2 <- df$pct_red[i + 1]
    l1 <- df$lower[i];   l2 <- df$lower[i + 1]
    u1 <- df$upper[i];   u2 <- df$upper[i + 1]
    t_val <- NA_real_
    if (l1 * l2 < 0) t_val <- l1 / (l1 - l2)
    else if (u1 * u2 < 0) t_val <- u1 / (u1 - u2)
    if (!is.na(t_val) && t_val > 0 && t_val < 1) {
      brow <- df[i, ]
      brow$pct_red <- x1 + t_val * (x2 - x1)
      brow$lower   <- l1 + t_val * (l2 - l1)
      brow$upper   <- u1 + t_val * (u2 - u1)
      brow$sig     <- TRUE
      new_pts[[length(new_pts) + 1]] <- brow
    } else {
      # No strict interior crossing, yet sig still flips: the band touches
      # zero exactly at an existing endpoint (e.g. the zero-width anchor at
      # pct_red = 0). Mark that non-significant endpoint as significant so the
      # darker ribbon connects to it instead of leaving the near-zero wedge
      # unshaded.
      j <- if (!df$sig[i]) i else i + 1
      df$sig[j] <- TRUE
    }
  }
  if (length(new_pts) > 0)
    df <- bind_rows(c(list(df), new_pts)) %>% arrange(pct_red)
  df
}

# ── 3. Plotting helper ──────────────────────────────────────────────────────
make_figure <- function(df_figure, title_str, out_name, out_subdir) {
  if (nrow(df_figure) == 0) return(invisible(NULL))
  save_dir <- file.path(PLOT_DIR, out_subdir)
  dir.create(save_dir, recursive = TRUE, showWarnings = FALSE)

  d_keys <- names(d_labels)
  # Compute shared y-limits across all panels
  global_ymin <- Inf; global_ymax <- -Inf
  for (idx in seq_along(d_keys)) {
    d_val <- as.integer(d_keys[idx])
    df_tmp <- df_figure %>% filter(d0 == d_val)
    if (nrow(df_tmp) == 0) next
    global_ymin <- min(global_ymin, min(c(df_tmp$lower, df_tmp$upper), na.rm = TRUE))
    global_ymax <- max(global_ymax, max(c(df_tmp$lower, df_tmp$upper), na.rm = TRUE))
  }
  global_ymin <- min(global_ymin, 0); global_ymax <- max(global_ymax, 0)
  global_pad <- (global_ymax - global_ymin) * 0.05
  if (is.na(global_pad) || global_pad == 0) global_pad <- 0.1

  plot_list <- list()
  for (idx in seq_along(d_keys)) {
    d_val <- as.integer(d_keys[idx])
    df_panel <- df_figure %>% filter(d0 == d_val)
    if (nrow(df_panel) == 0) {
      plot_list[[idx]] <- ggplot() + theme_void()
      next
    }

    df_panel <- df_panel %>%
      group_by(type) %>%
      group_modify(~ add_sig_interp(.x)) %>%
      ungroup() %>%
      mutate(
        sig_lower = ifelse(sig, pmin(lower, upper), NA_real_),
        sig_upper = ifelse(sig, pmax(lower, upper), NA_real_)
      )

    p <- ggplot(df_panel, aes(x = pct_red, color = type, fill = type, linetype = type)) +
      geom_ribbon(aes(ymin = pmin(lower, upper), ymax = pmax(lower, upper)),
                  alpha = 0.15, color = NA) +
      geom_ribbon(aes(ymin = sig_lower, ymax = sig_upper),
                  alpha = 0.5, color = NA, show.legend = FALSE) +
      geom_line(aes(y = lower), linewidth = 0.6) +
      geom_line(aes(y = upper), linewidth = 0.6) +
      geom_hline(yintercept = 0, linetype = "dotted", color = "black")

    p <- p +
      scale_x_continuous(labels = function(x) paste0(x, "%")) +
      coord_cartesian(ylim = c(global_ymin - global_pad, global_ymax + global_pad)) +
      scale_color_manual(values = type_colors) +
      scale_fill_manual(values = type_colors) +
      scale_linetype_manual(values = type_linetypes) +
      labs(x = "% Reduction", y = "",
           # title = "Contrast CI",
           title = d_labels[d_keys[idx]],
           color = "Method", fill = "Method", linetype = "Method") +
      theme_pub
    plot_list[[idx]] <- p
  }

  combined <- (plot_list[[1]] | plot_list[[2]] | plot_list[[3]] | plot_list[[4]] )/
    (plot_list[[5]] | plot_list[[6]]| plot_list[[7]] | plot_list[[8]])+
  #   (plot_list[[4]] | plot_list[[5]] | plot_list[[6]]) +
  # combined <- (plot_list[[1]] | plot_list[[2]] | plot_list[[3]])  /
  #     (plot_list[[4]] | plot_list[[5]] | plot_list[[6]])/
  #     (plot_list[[7]] | plot_list[[8]] | plot_list[[9]])+
    plot_layout(guides = "collect") +
    plot_annotation(
      # title = title_str,
      theme = theme(legend.position = "bottom",
                    plot.title = element_text(hjust = 0.5, face = "bold", size = 18))
    )
  ggsave(file.path(save_dir, out_name), combined, width = 16, height = 10)
  cat(sprintf("Saved: %s/%s\n", out_subdir, out_name))
}

# ── 4. Main loops ────────────────────────────────────────────────────────────
for (COV_TYPE in COV_TYPES) {
for (TARGET_EST in c("HDR","Hull")) {
for (TARGET_CV in c(0)) {

  file_info <- all_files %>%
    filter(cov_type == COV_TYPE, est0 == TARGET_EST, cv0 == TARGET_CV)

  if (!is.null(TARGET_TIME))  file_info <- file_info %>% filter(t0 == TARGET_TIME)
  if (!is.null(TARGET_SCALE)) file_info <- file_info %>% filter(scale0 == TARGET_SCALE)

  if (nrow(file_info) == 0) next

  cat(sprintf("\n=== %s | %s | CV=%d | %d files ===\n",
              COV_TYPE, TARGET_EST, TARGET_CV, nrow(file_info)))

  # ── 3a. Aggregate jobs into CI bands ─────────────────────────────────────
  settings <- file_info %>%
    distinct(t0, scale0, d0, cv0, unif0, out0, source)

  all_bands <- list()

  for (s in seq_len(nrow(settings))) {
    ss <- settings[s, ]
    job_files <- file_info %>%
      filter(t0 == ss$t0, scale0 == ss$scale0, d0 == ss$d0,
             cv0 == ss$cv0, unif0 == ss$unif0, out0 == ss$out0,
             source == ss$source) %>%
      arrange(job0)

    c_seq_all   <- c()
    ci_main_all <- list()
    ci_pos_all  <- list()

    for (j in seq_len(nrow(job_files))) {
      env <- new.env()
      load(job_files$file[j], envir = env)
      c_seq_all   <- c(c_seq_all, env$c.seq)
      ci_main_all <- c(ci_main_all, lapply(env$res.list, `[[`, "CI_contr"))
      if (!is.null(env$res_pos.list)) {
        ci_pos_all <- c(ci_pos_all, lapply(env$res_pos.list, `[[`, "CI_contr"))
      }
    }

    ord <- order(c_seq_all)
    c_seq_all   <- c_seq_all[ord]
    ci_main_all <- ci_main_all[ord]
    pct_red     <- (1 - c_seq_all) * 100
    ci_main     <- do.call(rbind, ci_main_all)

    inverted <- ci_main[, 1] > ci_main[, 2]
    if (any(inverted)) {
      cat(sprintf("  [t=%d,d=%d,out=%s,%s,unif=%d] %d/%d inverted CIs\n",
                  ss$t0, ss$d0, ss$out0, ss$source, ss$unif0,
                  sum(inverted), length(inverted)))
    }
    main_type <- ifelse(ss$source == "OR", "OR", "Proposed")
    # unif_lbl <- ifelse(ss$unif0 == 1, "T", "F")
    # main_type <- ifelse(ss$source == "OR",
    #                     sprintf("OR (unif=%s)", unif_lbl),
    #                     sprintf("Proposed (unif=%s)", unif_lbl))

    all_bands[[length(all_bands) + 1]] <- data.frame(
      t0 = ss$t0, scale0 = ss$scale0, d0 = ss$d0, cv0 = ss$cv0,
      out0 = ss$out0, source = ss$source, unif0 = ss$unif0,
      pct_red = pct_red,
      lower   = ci_main[, 1],
      upper   = ci_main[, 2],
      type    = main_type,
      stringsAsFactors = FALSE
    )

    if (ss$source == "Proposed" && length(ci_pos_all) > 0) {
      ci_pos_all <- ci_pos_all[ord]
      ci_overlap <- do.call(rbind, ci_pos_all)
      all_bands[[length(all_bands) + 1]] <- data.frame(
        t0 = ss$t0, scale0 = ss$scale0, d0 = ss$d0, cv0 = ss$cv0,
        out0 = ss$out0, source = "Standard MTP", unif0 = 0,
        pct_red = pct_red,
        lower   = ci_overlap[, 1],
        upper   = ci_overlap[, 2],
        type    = "Standard MTP",
        stringsAsFactors = FALSE
      )
    }
  }

  if (length(all_bands) == 0) next
  band_df <- bind_rows(all_bands)

  # ── 3b. CI band figures ──────────────────────────────────────────────────
  plot_groups <- band_df %>% distinct(t0, scale0, cv0, out0)

  for (g in seq_len(nrow(plot_groups))) {
    pg <- plot_groups[g, ]
    main_types <- if (VIEW_MODE == "or_only") {
      "OR"
    } else {
      c("Proposed", "OR")
    }
    keep_types <- if (VIEW_MODE == "or_only") main_types else c("Standard MTP", main_types)
    # keep_types <- if (VIEW_MODE == "or_only") main_types else c("Standard MTP", main_types)

    tag <- sprintf("%s_unif%s",
                   ifelse(VIEW_MODE == "or_only", "ORonly", "combined"),
                   UNIF_MODE)
    subtitle <- ifelse(VIEW_MODE == "or_only",
                       "OR only",
                       "Naive + Proposed + OR")

    df_main <- band_df %>%
      filter(t0 == pg$t0, scale0 == pg$scale0, cv0 == pg$cv0,
             out0 == pg$out0, type %in% keep_types)

    title_str <- #sprintf("%s | Time=%d, out=%s, CV=%d | %s | %s",
                 #        cov_labels[COV_TYPE],
                  #       pg$t0, pg$out0, pg$cv0, TARGET_EST, subtitle)
    out_name  <- sprintf("CHAMACOS_%s_Time%d_out%s_CV%d_%s_%s.pdf",
                         COV_TYPE, pg$t0, pg$out0, pg$cv0, TARGET_EST, tag)
    make_figure(df_main, title_str, out_name, out_subdir = pg$out0)
  }

  # ── 3c. Proportion outside figures ───────────────────────────────────────
  prop_out_files <- file_info %>%
    filter(source == "Proposed", unif0 == 1)

  prop_out_groups <- prop_out_files %>% distinct(t0, scale0, cv0, out0)

  for (pg in seq_len(nrow(prop_out_groups))) {
    ppg <- prop_out_groups[pg, ]

    all_prop_out <- list()
    for (idx in seq_along(d_keys)) {
      d_val <- as.integer(d_keys[idx])
      jobs <- prop_out_files %>%
        filter(t0 == ppg$t0, scale0 == ppg$scale0, cv0 == ppg$cv0,
               out0 == ppg$out0, d0 == d_val) %>%
        arrange(job0)
      if (nrow(jobs) == 0) next

      for (j in seq_len(nrow(jobs))) {
        env <- new.env(); load(jobs$file[j], envir = env)
        for (k in seq_along(env$c.seq)) {
          r <- env$res.list[[k]]
          all_prop_out[[length(all_prop_out) + 1]] <- data.frame(
            t0 = ppg$t0, scale0 = ppg$scale0, cv0 = ppg$cv0,
            d0 = d_val,
            pct_red = (1 - env$c.seq[k]) * 100,
            prop_outside = (1 - r$prop_outside)
          )
        }
      }
    }

    if (length(all_prop_out) == 0) next
    df_po <- bind_rows(all_prop_out)

    # Compute shared y-limits across all prop_outside panels
    global_po_lo <- Inf; global_po_hi <- -Inf
    for (idx in seq_along(d_keys)) {
      d_val <- as.integer(d_keys[idx])
      df_tmp <- df_po %>% filter(d0 == d_val)
      if (nrow(df_tmp) == 0) next
      global_po_lo <- min(global_po_lo, min(df_tmp$prop_outside, na.rm = TRUE))
      global_po_hi <- max(global_po_hi, max(df_tmp$prop_outside, na.rm = TRUE))
    }
    global_po_pad <- (global_po_hi - global_po_lo) * 0.05
    if (global_po_pad == 0) global_po_pad <- 0.01

    plot_list <- list()
    for (idx in seq_along(d_keys)) {
      d_val <- as.integer(d_keys[idx])
      df_panel <- df_po %>% filter(d0 == d_val)
      if (nrow(df_panel) == 0) {
        plot_list[[idx]] <- ggplot() + theme_void()
        next
      }
      p <- ggplot(df_panel, aes(x = pct_red, y = prop_outside)) +
        geom_line(linewidth = 0.8, color = "#0072B2") +
        geom_point(size = 1, color = "#0072B2") +
        scale_x_continuous(labels = function(x) paste0(x, "%")) +
        scale_y_continuous(labels = scales::percent_format(accuracy = 0.1)) +
        coord_cartesian(ylim = c(global_po_lo - global_po_pad, global_po_hi + global_po_pad)) +
        labs(x = "% Reduction", y = "Prop. Inside",
             title = d_labels[d_keys[idx]]
             ) +
        theme_pub
      plot_list[[idx]] <- p
    }

    combined <- (plot_list[[1]] | plot_list[[2]] | plot_list[[3]] | plot_list[[4]] )/
      (plot_list[[5]] | plot_list[[6]]| plot_list[[7]] | plot_list[[8]]) +
    #   (plot_list[[4]] | plot_list[[5]] | plot_list[[6]]) +
    # combined <- (plot_list[[1]] | plot_list[[2]] | plot_list[[3]])  /
    #   (plot_list[[4]] | plot_list[[5]] | plot_list[[6]])/
    #   (plot_list[[7]] | plot_list[[8]] | plot_list[[9]]) +
      plot_layout(guides = "collect") +
      theme_pub+
      plot_annotation(
        # title = sprintf("%s | Prop. Inside | Time=%d, out=%s, CV=%d | %s",
        #                 cov_labels[COV_TYPE],
        #                 ppg$t0, ppg$out0, ppg$cv0, TARGET_EST),
        theme = theme(legend.position = "bottom",
                      plot.title = element_text(hjust = 0.5, face = "bold", size = 18))
      )
    out_name <- sprintf("CHAMACOS_%s_prop_inside_Time%d_out%s_CV%d_%s.pdf",
                        COV_TYPE, ppg$t0, ppg$out0, ppg$cv0, TARGET_EST)
    save_dir <- file.path(PLOT_DIR, ppg$out0)
    dir.create(save_dir, recursive = TRUE, showWarnings = FALSE)
    ggsave(file.path(save_dir, out_name), combined, width = 16, height = 10)
    cat(sprintf("Saved: %s/%s\n", ppg$out0, out_name))
  }

}
}
}

cat("\nDone.\n")
warnings()

# =============================================================================
# Part B. Exposure correlation figure + PCA support diagnostics
# (requires the restricted CHAMACOS data; see README for access)
# =============================================================================
CHAM_DATA <- Sys.getenv("CHAM_DATA", "data/longitudinal_data_aligned.rds")

if (!file.exists(CHAM_DATA)) {
  cat(sprintf("CHAMACOS data not found at '%s'; skipping Parts B and C.\n", CHAM_DATA))
} else {

  TIME_B  <- 3
  covars_outcome <- readRDS(CHAM_DATA)
  pol_b <- covars_outcome |>
    dplyr::select(newid,
                  paste0("op_kg_2_year_time_",    TIME_B),
                  paste0("pyr_kg_2_year_time_",   TIME_B),
                  paste0("carb_kg_2_year_time_",  TIME_B),
                  paste0("neo_kg_2_year_time_",   TIME_B),
                  paste0("mn_kg_2_year_time_",    TIME_B),
                  paste0("gly_kg_2_year_time_",   TIME_B),
                  paste0("paraq_kg_2_year_time_", TIME_B),
                  paste0("mhtn_time_", TIME_B),
                  cham, momdl_age2, educat_bl, hbp_bl, diab_bl, born_in_usa) |>
    na.omit()
  A_b <- as.matrix(pol_b[, 2:8])
  colnames(A_b) <- c("op", "pyr", "carb", "neo", "mn", "gly", "paraq")
  cat(sprintf("\nPart B: n = %d, p = %d exposures (visit %d)\n",
              nrow(A_b), ncol(A_b), TIME_B))

  # ── B1. Correlation figure (supplement) ─────────────────────────────────────
  corr_fig <- ggcorrplot::ggcorrplot(cor(A_b), lab = TRUE) +
    theme(plot.title  = element_text(hjust = 0.5),
          axis.text.y = element_text(size = 18),
          axis.text.x = element_text(size = 18),
          legend.title = element_text(size = 18),
          legend.text  = element_text(size = 18),
          text = element_text(size = 30))
  ggsave(file.path(PLOT_DIR, sprintf("CHAMACOS_correlations_t%d.pdf", TIME_B)),
         corr_fig, width = 5, height = 5)
  cat(sprintf("Saved: CHAMACOS_correlations_t%d.pdf\n", TIME_B))

  # ── B2. PCA support diagnostics (printed) ───────────────────────────────────
  # If cov(A) has a dominant eigenvector ~ (1/sqrt(p), ..., 1/sqrt(p)), a
  # proportional reduction of every exposure runs along that direction and stays
  # within the observed support; interventions moving off it leave the support
  # quickly, producing small conditional densities and large density ratios.
  summarize_pca <- function(M, label) {
    if (nrow(M) < 2 || any(apply(M, 2, sd) == 0)) {
      cat(sprintf("\n[%s] skipped (n=%d or zero-variance column)\n", label, nrow(M)))
      return(invisible(NULL))
    }
    pc  <- prcomp(M, center = TRUE, scale. = TRUE)
    eig <- pc$sdev^2
    var_prop <- eig / sum(eig)
    cat(sprintf("\n---- [%s]  n=%d ----\n", label, nrow(M)))
    cat("Eigenvalues:       "); cat(sprintf("%.3f ", eig));            cat("\n")
    cat("Variance explained:"); cat(sprintf("%.1f%% ", 100 * var_prop)); cat("\n")
    cat("PC1 loadings:\n"); print(round(pc$rotation[, 1], 3))
    cat(sprintf("Top-PC dominance (lambda1 / sum) = %.3f\n", var_prop[1]))
    invisible(pc)
  }
  invisible(summarize_pca(A_b, "A (all exposures)"))

  # =============================================================================
  # Part C. Compare the exact outward expansion with the raw hull.
  # The separate erosion check below uses the dual norm of each facet normal.
  # =============================================================================
  suppressWarnings(suppressMessages(library(geometry)))
  source("R/region_projection.R")

  ex <- paste0(c("op","pyr","carb","neo","mn","gly","paraq"), "_kg_2_year_time_3")
  oc <- c("mhtn_time_5","mhtn_time_4","mhtn_time_3")
  p_c <- covars_outcome |>
    dplyr::select(newid, all_of(ex), all_of(oc), momdl_age2, educat_bl,
                  hbp_bl, diab_bl, born_in_usa)
  p_c$Y <- p_c$mhtn_time_5
  i <- is.na(p_c$Y); p_c$Y[i] <- p_c$mhtn_time_4[i]
  i <- is.na(p_c$Y); p_c$Y[i] <- p_c$mhtn_time_3[i]
  fin <- p_c |> dplyr::select(-all_of(oc)) |> filter(!is.na(Y)) |> na.omit()
  A_c <- as.matrix(fin[, ex]); age <- fin$momdl_age2
  C_c <- cbind(A_c, age); Xd_c <- fin$educat_bl
  Vmat <- diag(1 / apply(C_c, 2, var)); RHO_C <- 0.05
  hulls <- lapply(sort(unique(Xd_c)), function(s) {
    H <- get_Ab_from_convhulln(C_c[Xd_c == s, , drop = FALSE])
    H$context <- make_hull_projection_context(H$A, H$b, Vmat, pts = H$pts)
    H
  })
  names(hulls) <- sort(unique(Xd_c))
  prop_in <- function(Cd, rho) {
    ok <- logical(nrow(Cd))
    for (s in names(hulls)) {
      m <- Xd_c == as.numeric(s); H <- hulls[[s]]
      ok[m] <- in_smoothed_hull(Cd[m, , drop = FALSE], H$A, H$b, rho, Vmat,
                                geom = "exact", pts = H$pts, projection_context = H$context)
    }
    mean(ok)
  }
  cat(sprintf("\nPart C: n=%d; strata sizes %s; hull facets %s\n",
              nrow(fin), paste(table(Xd_c), collapse = "/"),
              paste(sapply(hulls, function(h) nrow(h$A)), collapse = "/")))
  cat("\n  reduction   policy       outward(rho=0.05)   raw hull(rho=0)\n")
  for (pol in c("joint7", "neo")) for (r in c(0, 0.01, 0.05, 0.10, 0.20)) {
    Ad <- A_c
    if (pol == "joint7") Ad[, 1:7] <- (1 - r) * Ad[, 1:7] else Ad[, 4] <- (1 - r) * Ad[, 4]
    Cd <- cbind(Ad, age)
    cat(sprintf("  %4.0f%%       %-8s        %5.1f%%               %5.1f%%\n",
                100 * r, pol, 100 * prop_in(Cd, RHO_C), 100 * prop_in(Cd, 0)))
  }
  cat("\nobserved points inside the ERODED hull (b - rho|a|), per stratum:\n")
  for (s in names(hulls)) {
    H <- hulls[[s]]; m <- Xd_c == as.numeric(s)
    an <- H$context$dual_facet_norm
    inside <- colSums(H$A %*% t(C_c[m, ]) <= (H$b - RHO_C * an) + 1e-10) == nrow(H$A)
    cat(sprintf("  stratum %s: %d of %d\n", s, sum(inside), sum(m)))
  }
}
