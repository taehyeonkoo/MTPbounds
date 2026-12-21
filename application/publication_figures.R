#!/usr/bin/env Rscript
# Plot verified saved results only. All inputs and outputs remain restricted.
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(patchwork)
})
args <- commandArgs(TRUE)
if (length(args) != 3L) stop("Usage: Rscript application/publication_figures.R SUMMARY.csv AUDIT.csv OUTPUT_DIR")
Sys.umask("0077")
app <- read.csv(args[1])
comparison <- read.csv(args[2])
all_targets <- c(main_Hull = "CHAMACOS_Lsens_grp.pdf", visit5_Hull = "CHAMACOS_Lsens_230.pdf",
  main_HDR = "CHAMACOS_Lsens_HDR.pdf", crossfit_Hull = "CHAMACOS_Lsens_CV1.pdf")
stopifnot(all(app$arm %in% names(all_targets)), setequal(app$arm, comparison$arm))
targets <- all_targets[names(all_targets) %in% app$arm]
OUT <- args[3]
STAGE <- file.path(OUT, "figures")
if (dir.exists(OUT)) stop("Choose a new output directory to preserve existing figures.")
dir.create(STAGE, recursive = TRUE, showWarnings = FALSE)
stopifnot(nrow(app) == 168L * length(targets), nrow(comparison) == 210L * length(targets),
  !anyDuplicated(app[c("arm", "policy", "reduction", "L")]),
  all(comparison$classifier_failures == 0),
  all(app$policy %in% c("joint", "neo")), all(app$reduction %in% 0:20),
  all(app$L %in% c(0, .15, .3, .6)),
  all(is.finite(as.matrix(app[c("lower", "upper", "std_lower", "std_upper", "outside")]))),
  all(app$lower <= app$upper + 1e-12), all(app$std_lower <= app$std_upper + 1e-12),
  all(app$outside >= 0 & app$outside <= 1))
TOL <- 1e-10
L_LEVELS <- c(0, .15, .6)
COLORS <- c("Proposal" = "#0072B2", "Naive MTP" = "#D55E00")
LINES <- c("Proposal" = "solid", "Naive MTP" = "longdash")
theme_pub <- theme_minimal(base_size = 20) +
  theme(legend.position = "bottom", plot.title = element_text(hjust = .5, face = "bold"),
    axis.text = element_text(size = 16), legend.title = element_text(size = 18),
    legend.text = element_text(size = 18), panel.grid = element_blank(),
    axis.line = element_line(color = "grey30", linewidth = .35),
    axis.ticks = element_line(color = "grey30", linewidth = .35),
    axis.ticks.length = grid::unit(3, "pt"),
    plot.margin = margin(t = 2, r = 4, b = 2, l = 2))

band_data <- function(d) {
  bind_rows(transmute(d, pct_red = reduction, lower, upper, type = "Proposal"),
    transmute(d, pct_red = reduction, lower = std_lower, upper = std_upper,
              type = "Naive MTP")) %>%
    mutate(type = factor(type, levels = names(COLORS))) %>% arrange(type, pct_red)
}
at_x <- function(b, x) {
  data.frame(pct_red = x,
    lower = approx(b$pct_red, b$lower, x, rule = 2)$y,
    upper = approx(b$pct_red, b$upper, x, rule = 2)$y)
}
excludes <- function(b, x = b$pct_red) {
  z <- at_x(b, x)
  z$lower > TOL | z$upper < -TOL
}

# Split at each zero-exclusion transition. Lines retain the original CI values.
knots <- function(b) {
  b <- b[order(b$pct_red), ]
  x <- b$pct_red
  out <- x
  for (nm in c("lower", "upper")) {
    v <- b[[nm]] - if (nm == "lower") TOL else -TOL
    for (i in seq_len(length(x) - 1L)) {
      if (v[i] * v[i + 1L] < 0)
        out <- c(out, x[i] + v[i] / (v[i] - v[i + 1L]) * (x[i + 1L] - x[i]))
    }
  }
  sort(unique(out))
}
dark_segments <- function(b) {
  k <- knots(b)
  rows <- list()
  for (i in seq_len(length(k) - 1L)) {
    if (excludes(b, mean(k[c(i, i + 1L)]))) {
      z <- at_x(b, k[c(i, i + 1L)])
      z$type <- as.character(b$type[1])
      z$segment <- paste(z$type, i, sep = "_")
      rows[[length(rows) + 1L]] <- z
    }
  }
  if (!length(rows)) return(data.frame(pct_red = numeric(), lower = numeric(),
    upper = numeric(), type = character(), segment = character()))
  bind_rows(rows)
}
disagreement_spans <- function(bands) {
  p <- bands[bands$type == "Proposal", ]
  n <- bands[bands$type == "Naive MTP", ]
  k <- sort(unique(c(knots(p), knots(n))))
  m <- (head(k, -1) + tail(k, -1)) / 2
  active <- excludes(p, m) != excludes(n, m)
  r <- data.frame(xmin = head(k, -1), xmax = tail(k, -1))[active, , drop = FALSE]
  if (!nrow(r)) return(r)
  # Merge touching rectangles to avoid visible seams in the grey background.
  group <- cumsum(c(TRUE, abs(r$xmin[-1] - head(r$xmax, -1)) > 1e-9))
  bind_rows(lapply(split(r, group), function(z)
    data.frame(xmin = min(z$xmin), xmax = max(z$xmax))))
}
make_panel <- function(bands, L, ylim) {
  dark <- bind_rows(lapply(split(bands, bands$type), dark_segments))
  grey <- disagreement_spans(bands)
  ggplot(bands, aes(pct_red, color = type, fill = type, linetype = type)) +
    geom_rect(data = grey, inherit.aes = FALSE,
      aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
      fill = "grey45", alpha = .16) +
    geom_ribbon(data = bands[bands$type == "Proposal", ],
      aes(ymin = lower, ymax = upper), alpha = .10, color = NA) +
    geom_ribbon(data = dark, aes(ymin = lower, ymax = upper, group = segment),
      alpha = .35, color = NA, show.legend = FALSE) +
    geom_line(aes(y = lower), linewidth = 1) +
    geom_line(aes(y = upper), linewidth = 1) +
    geom_hline(yintercept = 0, color = "grey55", linewidth = .4) +
    scale_x_continuous(labels = function(x) paste0(x, "%")) +
    coord_cartesian(ylim = ylim) +
    scale_color_manual(values = COLORS) + scale_fill_manual(values = COLORS) +
    scale_linetype_manual(values = LINES) +
    labs(x = "% Reduction", y = "", title = sprintf("L = %s", L),
         color = "Method", fill = "Method", linetype = "Method") + theme_pub
}

# Check the shading at the original grid and inside every interpolated segment.
check_bands <- function(b) {
  for (method in names(COLORS)) {
    z <- b[b$type == method, ]
    stopifnot(identical(excludes(z), z$lower > TOL | z$upper < -TOL))
    dark <- dark_segments(z)
    if (nrow(dark)) {
      for (seg in split(dark, dark$segment))
        stopifnot(excludes(z, mean(seg$pct_red)))
    }
  }
  r <- disagreement_spans(b)
  if (nrow(r)) {
    m <- (r$xmin + r$xmax) / 2
    stopifnot(all(excludes(b[b$type == "Proposal", ], m) !=
                  excludes(b[b$type == "Naive MTP", ], m)))
  }
}
test <- data.frame(pct_red = 0:3, lower = c(-2, -2, -1, 1),
                   upper = c(-1, 1, 2, 2), type = "Proposal")
stopifnot(identical(excludes(test), c(TRUE, FALSE, FALSE, TRUE)),
          nrow(dark_segments(test)) == 4L)
test$lower <- test$upper <- 0
stopifnot(!any(excludes(test)), nrow(dark_segments(test)) == 0L)

plot_rows <- list()
for (arm_name in names(targets)) {
  d <- app[app$arm == arm_name, ]
  stopifnot(nrow(d) == 168L, length(unique(d$n)) == 1L)
  panels <- list()
  for (pol in c("joint", "neo")) {
    row <- d[d$policy == pol, ]
    q <- row[row$L == .15, ]
    label <- if (pol == "joint") "All exposures" else "neo"
    panels[[length(panels) + 1L]] <- ggplot(q, aes(reduction, 100 * (1 - outside))) +
      geom_line(linewidth = .8, color = COLORS["Proposal"]) +
      geom_point(size = 1, color = COLORS["Proposal"]) +
      coord_cartesian(ylim = c(0, 100)) +
      scale_x_continuous(labels = function(x) paste0(x, "%")) +
      labs(x = "% Reduction", y = label,
        title = if (pol == "joint") "% inside H" else NULL) +
      theme_pub + theme(axis.title.y = element_text(size = 22, face = "bold"))
    all_bands <- band_data(row[row$L %in% L_LEVELS, ])
    limits <- range(c(0, all_bands$lower, all_bands$upper))
    limits <- limits + c(-1, 1) * diff(limits) * .02
    for (Lv in L_LEVELS) {
      b <- band_data(row[row$L == Lv, ])
      check_bands(b)
      plot_rows[[length(plot_rows) + 1L]] <- transform(b, arm = arm_name, policy = pol, L = Lv)
      panel <- make_panel(b, Lv, limits)
      if (pol != "joint") panel <- panel + labs(title = NULL)
      panels[[length(panels) + 1L]] <- panel
    }
  }
  figure <- wrap_plots(panels, nrow = 2, ncol = 4, guides = "collect") &
    theme(legend.position = "bottom", axis.text = element_text(size = 19),
      axis.title.x = element_text(size = 21), legend.text = element_text(size = 27),
      legend.title = element_text(size = 27), legend.key.size = grid::unit(2.2, "lines"),
      plot.title = element_text(size = 23, hjust = .5, face = "bold"))
  ggsave(file.path(STAGE, targets[[arm_name]]), figure, width = 21, height = 7.4,
         device = "pdf", useDingbats = FALSE)
}
plotted <- bind_rows(plot_rows)
stopifnot(nrow(plotted) == 252L * length(targets))
write.csv(plotted, file.path(OUT, "plotted_ci_values.csv"), row.names = FALSE)
write.csv(app[app$L == .15, ], file.path(OUT, "L015_results_for_text_and_tables.csv"), row.names = FALSE)
manifest <- data.frame(arm = names(targets), file = unname(targets),
  n = vapply(names(targets), function(a) unique(app$n[app$arm == a]), numeric(1)),
  L_panels = "0,0.15,0.6", exclusion_tolerance = TOL,
  source_md5 = unname(tools::md5sum(args[1])),
  pdf_md5 = unname(tools::md5sum(file.path(STAGE, targets))))
write.csv(manifest, file.path(OUT, "figure_manifest.csv"), row.names = FALSE)

cat("Rendered", length(targets), "PDF(s); original figures unchanged.\n")
