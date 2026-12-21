#!/usr/bin/env Rscript
# Render the seven updated manuscript panels from synthetic simulation summaries.
suppressPackageStartupMessages({library(dplyr); library(ggplot2); library(patchwork)})
args <- commandArgs(TRUE)
input <- if (length(args)) args[1] else "publication"
out <- if (length(args) > 1L) args[2] else "figures/publication"
expected <- c("sim_cov_width_trim_Hull_CV1_c0.7.pdf",
  "sim_coverage_HDR_CV1.pdf", "sim_width_HDR_CV1.pdf",
  "sim_coverage_Hull_CV0.pdf", "sim_width_Hull_CV0.pdf",
  "sim_coverage_HDR_CV0.pdf", "sim_width_HDR_CV0.pdf")
if (any(file.exists(file.path(out, expected)))) stop("Choose a new output directory; figures already exist.")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
summary <- read.delim(file.path(input, "simulation_summary.tsv"))
trim <- read.delim(file.path(input, "trimming_summary.tsv"))
keys <- c("dgp", "q_mod", "n", "c_val", "CV", "region", "method")
stopifnot(!anyDuplicated(summary[keys]), !anyDuplicated(trim[keys[1:5]]),
  all(summary$successful == 500), all(summary$failures == 0),
  all(trim$successful == 500), all(trim$failures == 0),
  all(is.finite(summary$coverage)), all(is.finite(summary$mean_CI_w)),
  all(is.finite(trim$coverage)), all(is.finite(trim$mean_CI_w)))
methods <- c("Proposal", "Oracle (L+Q)", "Naive MTP", "Trimming")
method_names <- c(estimated = "Proposal", oracle_Q = "Oracle (L+Q)", positivity = "Naive MTP")
colors <- c("Proposal" = "#D55E00", "Oracle (L+Q)" = "#56B4E9",
            "Naive MTP" = "#009E73", "Trimming" = "#CC79A7")
shapes <- c("Proposal" = 17, "Oracle (L+Q)" = 5, "Naive MTP" = 15, "Trimming" = 18)
theme_paper <- theme_bw(base_size = 18) + theme(
  panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey92"),
  legend.position = "bottom", legend.title = element_text(size = 18),
  legend.text = element_text(size = 18), axis.text = element_text(size = 16),
  axis.title = element_text(size = 18), strip.text = element_text(size = 18),
  panel.spacing.x = grid::unit(.6, "lines"), legend.key.width = grid::unit(.8, "lines"))
for (setting in list(c("HDR", "1"), c("Hull", "0"), c("HDR", "0"))) {
  region_value <- setting[1]
  cv_value <- as.integer(setting[2])
  data <- summary %>% filter(region == region_value, CV == cv_value) %>%
    mutate(method_label = method_names[method]) %>%
    bind_rows(trim %>% filter(CV == cv_value) %>% mutate(method_label = "Trimming")) %>%
    mutate(method_label = factor(method_label, levels = methods),
           panel = factor(paste(q_mod, c_val), levels = c("Q1 0.7", "Q1 0.8", "Q2 0.7", "Q2 0.8"),
             labels = c("kappa==0.7~(Q[1])", "kappa==0.8~(Q[1])",
                        "kappa==0.7~(Q[2])", "kappa==0.8~(Q[2])")))
  stopifnot(nrow(data) == 192, all(data$reps == 500), !anyNA(data$method_label))
  for (kind in c("coverage", "width")) {
    field <- if (kind == "coverage") "coverage" else "mean_CI_w"
    p <- ggplot(data, aes(x = n, y = .data[[field]], color = method_label, shape = method_label)) +
      geom_line(linewidth = .8) + geom_point(size = 2.5) +
      facet_grid(dgp ~ panel, labeller = label_parsed) +
      scale_x_log10(breaks = c(500, 1000, 2000, 5000), labels = c("0.5", "1", "2", "5")) +
      scale_y_continuous(expand = expansion(mult = c(.08, .08))) +
      scale_color_manual(values = colors, drop = FALSE) + scale_shape_manual(values = shapes, drop = FALSE) +
      labs(x = "Sample size (thousands)", y = if (kind == "coverage") "Coverage" else "Mean CI width",
           color = "Method", shape = "Method") + theme_paper
    if (kind == "coverage") p <- p + geom_hline(yintercept = .95, linetype = "dashed", color = "red2")
    ggsave(file.path(out, sprintf("sim_%s_%s_CV%d.pdf", kind, region_value, cv_value)),
      p, width = 11.5, height = 6.4, device = "pdf", useDingbats = FALSE)
  }
}
main <- summary %>% filter(region == "Hull", CV == 1, c_val == .7) %>%
  transmute(dgp, q_mod, n, method = unname(method_names[method]), reps, coverage, mean_CI_w)
dat <- bind_rows(main, trim %>% filter(CV == 1, c_val == .7) %>% mutate(method = "Trimming")) %>%
  mutate(method = factor(method, levels = methods), q_label = factor(q_mod, levels = c("Q1", "Q2")))
stopifnot(nrow(dat) == 96L, all(table(dat$method) == 24L))
theme_pub <- theme_bw(base_size = 16) + theme(
  panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey92"),
  legend.position = "bottom", strip.text = element_text(size = 16),
  axis.title = element_text(size = 17), axis.text = element_text(size = 14),
  legend.title = element_text(size = 18), legend.text = element_text(size = 16),
  legend.key.size = grid::unit(1.2, "lines"))
title_theme <- theme(plot.title = element_text(hjust = .5, size = 18, face = "plain", margin = margin(b = 6)))
base <- function(p, yscale) p + geom_line(linewidth = .8) + geom_point(size = 2.4) +
  facet_grid(dgp ~ q_label, scales = yscale) +
  scale_x_log10(breaks = c(500, 1000, 2000, 5000), expand = expansion(mult = c(.10, .10))) +
  scale_color_manual(values = colors) + scale_shape_manual(values = shapes) +
  labs(x = "Sample size (n)", color = "Method", shape = "Method") + theme_pub +
  theme(strip.background = element_rect(fill = "grey92"), panel.spacing.x = grid::unit(.7, "lines"))
fig_cov <- base(ggplot(dat, aes(n, coverage, color = method, shape = method)), "fixed") +
  geom_hline(yintercept = .95, linetype = "dashed", color = "red2") + labs(y = NULL, title = "Coverage") + title_theme
fig_wid <- base(ggplot(dat, aes(n, mean_CI_w, color = method, shape = method)), "free_y") +
  labs(y = NULL, title = "Mean CI Width") + title_theme
fig <- (fig_cov | fig_wid) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
ggsave(file.path(out, expected[1]), fig, width = 13, height = 6.6)
write.table(data.frame(file = expected, md5 = unname(tools::md5sum(file.path(out, expected)))),
  file.path(out, "figure_manifest.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
cat("Rendered seven publication figures in", out, "\n")
