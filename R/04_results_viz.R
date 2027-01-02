#!/usr/bin/env Rscript
# 04_results_viz.R -- experimental MC-result figures
# PATP paper, §6.2
# Date: 2026-05-11; rewritten 2026-06-15:
#   - headline estimator switched from scalar proxy to full F_2^{-1}b
#   - distributions restricted to symmetric laws (Beta(2,5) -> Student-t(6))
#   - Fig 6 is now a CONVERGENCE validation (empirical g_2 -> closed-form theory)

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
})

theme_patp <- theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 9),
        legend.text = element_text(size = 8),
        plot.title = element_text(size = 11, face = "plain"),
        axis.title = element_text(size = 10),
        strip.background = element_rect(fill = "grey95"),
        strip.text = element_text(size = 9))

fig_dir <- "../figures"

# Symmetric illustration set (D6v2).
sym_levels <- c("Laplace", "GG(1.5)", "GG(4)", "Student-t(6)")

# Load data.
mc_df <- read.csv("results/monte_carlo.csv")
theo_df <- read.csv("results/theoretical_g2.csv")
theo_interp_df <- theo_df %>%
  filter(!is.na(g2)) %>%
  group_by(distribution, alpha) %>%
  summarise(g2 = mean(g2), .groups = "drop") %>%
  arrange(distribution, alpha)

# ===================================================================
# Figure 5: ARE vs N across distributions and alpha values
# (full F_2^{-1}b estimator)
# ===================================================================

fig5_df <- mc_df %>%
  mutate(distribution = factor(distribution, levels = sym_levels),
         alpha_lbl = factor(sprintf("α = %.2f", alpha)))

fig5 <- ggplot(fig5_df, aes(x = N, y = are_full,
                            colour = alpha_lbl, group = alpha_lbl)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 1.8) +
  facet_wrap(~ distribution, scales = "free_y") +
  scale_x_log10(breaks = c(50, 100, 200, 500),
                labels = c("50", "100", "200", "500")) +
  scale_colour_viridis_d(option = "plasma", name = expression(alpha),
                        end = 0.85) +
  labs(title = expression("Empirical ARE = " * Var[OLS] / Var[hat(mu)[PATP]] *
                          " (full " * F[2]^{-1} * bold(b) * " estimator, 1000 MC replications)"),
       x = "Sample size N",
       y = "ARE (PATP vs OLS)") +
  theme_patp

ggsave(file.path(fig_dir, "fig5_are_vs_N.pdf"), fig5,
       width = 6.5, height = 4.5, device = cairo_pdf)
cat("Saved fig5_are_vs_N.pdf\n")

# ===================================================================
# Figure 6: convergence of the full F_2^{-1}b estimator's empirical g_2 to the
# closed-form theory g_2(alpha). This is the DIRECT validation of the paper's
# central result (replaces the former proxy-diagnostic scatter).
# ===================================================================

conv_df <- read.csv("results/convergence_g2.csv")

# Theoretical g_2 at the two convergence endpoints, per distribution.
conv_theo <- conv_df %>%
  distinct(distribution, alpha) %>%
  rowwise() %>%
  mutate(g2_theo = {
    sub <- theo_interp_df %>% filter(distribution == .env$distribution)
    if (nrow(sub) == 0) NA_real_
    else approx(sub$alpha, sub$g2, xout = .data$alpha, rule = 2)$y
  }) %>%
  ungroup()

conv_plot <- conv_df %>%
  mutate(distribution = factor(distribution, levels = sym_levels),
         alpha_lbl = factor(sprintf("α = %.2f", alpha)))
conv_theo_plot <- conv_theo %>%
  mutate(distribution = factor(distribution, levels = sym_levels),
         alpha_lbl = factor(sprintf("α = %.2f", alpha)))

fig6 <- ggplot(conv_plot, aes(x = N, y = g2_empirical_full, colour = alpha_lbl)) +
  geom_hline(data = conv_theo_plot,
             aes(yintercept = g2_theo, colour = alpha_lbl),
             linetype = "dashed", linewidth = 0.45) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 1.9) +
  geom_errorbar(aes(ymin = g2_empirical_full - 2 * se, ymax = g2_empirical_full + 2 * se), width = 0.04) +
  facet_wrap(~ distribution, scales = "free_y") +
  scale_x_log10(breaks = c(100, 250, 500, 1000, 2000, 4000)) +
  scale_colour_viridis_d(option = "plasma", end = 0.8, name = expression(alpha)) +
  labs(x = "Sample size N (log scale)",
       y = expression(hat(g)[2](alpha) * " = " * Var[hat(mu)[PATP]] / Var[hat(mu)[OLS]])) +
  theme_patp

ggsave(file.path(fig_dir, "fig6_validation.pdf"), fig6,
       width = 6.5, height = 5, device = cairo_pdf)
cat("Saved fig6_validation.pdf\n")

# ===================================================================
# Figure 7: bias-variance decomposition (full F_2^{-1}b estimator)
# ===================================================================

bv_df <- mc_df %>%
  pivot_longer(cols = c(var_full, bias_full),
               names_to = "metric",
               values_to = "value") %>%
  mutate(
    value = ifelse(metric == "bias_full", abs(value), value),
    metric = recode(metric,
                    var_full  = "Var[mu_PATP]",
                    bias_full = "|Bias|"),
    distribution = factor(distribution, levels = sym_levels)
  )

fig7 <- ggplot(bv_df %>% filter(N == 200), aes(x = alpha, y = value,
                                                colour = metric)) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 1.8) +
  facet_wrap(~ distribution, scales = "free_y") +
  scale_y_log10(labels = scales::label_scientific(digits = 1)) +
  scale_colour_manual(values = c("Var[mu_PATP]" = "#1f78b4",
                                 "|Bias|" = "#e31a1c"),
                      name = "") +
  labs(title = "Bias-variance decomposition for the PATP mean estimator (N = 200)",
       x = expression(alpha),
       y = "Value (log scale)") +
  theme_patp

ggsave(file.path(fig_dir, "fig7_bias_variance.pdf"), fig7,
       width = 6.5, height = 4.5, device = cairo_pdf)
cat("Saved fig7_bias_variance.pdf\n")

# ===================================================================
# Figure 8: scalar proxy vs full F_2^{-1}b vs closed-form theory (N = 500).
# Motivates the switch: the naive scalar M-estimator proxy departs from theory
# (badly at the signed-parity end), the full normal-equation estimator tracks it.
# ===================================================================

# Data: 21_scalar_vs_full.R (mean and both estimators on the same samples, M = 20000).
fig8_df <- read.csv("results/scalar_vs_full.csv") %>%
  filter(N == 500) %>%
  select(distribution, alpha, g2_proxy = g2_scalar, g2_full) %>%
  pivot_longer(cols = c(g2_proxy, g2_full),
               names_to = "estimator", values_to = "g2_emp") %>%
  mutate(estimator = recode(estimator,
                            g2_proxy = "scalar signed power",
                            g2_full  = "full estimator"),
         distribution = factor(distribution, levels = sym_levels))

fig8_theo <- theo_interp_df %>%
  filter(distribution %in% sym_levels) %>%
  mutate(distribution = factor(distribution, levels = sym_levels))

fig8 <- ggplot() +
  geom_line(data = fig8_theo,
            aes(x = alpha, y = g2),
            colour = "grey25", linewidth = 0.4) +
  geom_point(data = fig8_df,
             aes(x = alpha, y = g2_emp, colour = estimator, shape = estimator),
             size = 2.5) +
  facet_wrap(~ distribution, scales = "free_y") +
  scale_colour_manual(values = c("scalar signed power" = "#e31a1c",
                                  "full estimator" = "#1f78b4"),
                      name = "Estimator") +
  scale_shape_manual(values = c("scalar signed power" = 17,
                                 "full estimator" = 16),
                     name = "Estimator") +
  labs(x = expression(alpha),
       y = expression(hat(g)[2](alpha) * " = " * Var[hat(mu)[PATP]] * " / " * Var[hat(mu)[OLS]])) +
  theme_patp +
  theme(legend.position = "bottom")

ggsave(file.path(fig_dir, "fig8_proxy_vs_full.pdf"), fig8,
       width = 6.8, height = 5.2, device = cairo_pdf)
cat("Saved fig8_proxy_vs_full.pdf\n")

# ===================================================================
# Figure 9: real-data bootstrap (§6.6, EuStockMarkets FTSE log-returns)
#   bootstrap distributions of the competing location estimators.
# (The former panel (b) -- the PATP estimate across the alpha grid -- was
#  dropped as uninformative: FTSE's surface is flat, so the per-alpha boxes are
#  visually identical; the alpha-dependence is now shown across tail weights in
#  Fig. 10.) Built from the B=2000 bootstrap draws of 07_real_data_application.R.
# ===================================================================
boot_est_path  <- "results/real_data_bootstrap_estimators.csv"

if (file.exists(boot_est_path)) {
  boot_est  <- read.csv(boot_est_path, stringsAsFactors = FALSE)

  # order estimators with PATP last; keep the dynamic "PATP (α*=..)" label
  patp_lbl   <- grep("^PATP", unique(boot_est$estimator), value = TRUE)
  est_levels <- c("Sample mean", "Median", "Huber", patp_lbl)
  boot_est$estimator <- factor(boot_est$estimator, levels = est_levels)

  fig9 <- ggplot(boot_est, aes(x = estimator, y = value, fill = estimator)) +
    geom_boxplot(outlier.size = 0.4, outlier.alpha = 0.3, linewidth = 0.35,
                 width = 0.6, show.legend = FALSE) +
    scale_fill_manual(values = c("Sample mean" = "grey75", "Median" = "#a6cee3",
                                 "Huber" = "#b2df8a", setNames("#1f78b4", patp_lbl))) +
    labs(title = "Bootstrap location estimates by estimator (FTSE, B=2000)",
         x = NULL, y = "Estimated location (standardised scale)") +
    theme_patp +
    theme(axis.text.x = element_text(angle = 20, hjust = 1))

  ggsave(file.path(fig_dir, "fig9_real_data_bootstrap.pdf"), fig9,
         width = 6.8, height = 4.2, device = cairo_pdf)
  cat("Saved fig9_real_data_bootstrap.pdf\n")
} else {
  cat("Skipping Fig 9: run 07_real_data_application.R first to generate bootstrap CSVs.\n")
}

# ===================================================================
# Figure 10: adaptive role of alpha across symmetric real series (§6.6)
#   Realised g_2_hat(alpha) curves for three symmetric real datasets spanning
#   tail weight; markers at the selected alpha*. As kurtosis rises the curve
#   deepens and its minimum slides toward the fractal endpoint -- the dial's job.
# Built from the panel grid saved by 07b_real_data_panel.R.
# ===================================================================
panel_path <- "results/real_data_panel_grid.csv"
if (file.exists(panel_path)) {
  pg  <- read.csv(panel_path, stringsAsFactors = FALSE)
  ps  <- read.csv("results/real_data_panel.csv", stringsAsFactors = FALSE)
  # order series light -> heavy and label with excess kurtosis
  ord <- ps[order(ps$exkurt), ]
  lab <- setNames(sprintf("%s  (exkurt %.1f)", ord$label, ord$exkurt), ord$key)
  pg$series <- factor(lab[match(pg$key, names(lab))], levels = lab)
  stars <- data.frame(series = factor(lab[match(ord$key, names(lab))], levels = lab),
                      alpha = ord$alpha_star_emp,
                      g2 = ord$g2_star)

  # the same series with zero-return days removed (07c_zero_return_robustness.R)
  pz <- read.csv("results/zero_return_robustness_grid.csv", stringsAsFactors = FALSE)
  pz <- pz[pz$arm == "zeros_excluded" & pz$key %in% ord$key, ]
  pz$series <- factor(lab[match(pz$key, names(lab))], levels = lab)

  fig10 <- ggplot(pg, aes(x = alpha, y = g2_emp, colour = series, group = series)) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey60", linewidth = 0.4) +
    geom_line(linewidth = 0.7) +
    geom_line(data = pz, aes(y = g2_emp), linetype = "dashed", linewidth = 0.6, show.legend = FALSE) +
    geom_point(data = stars, aes(x = alpha, y = g2), size = 2.6, shape = 18,
               show.legend = FALSE) +
    scale_colour_viridis_d(option = "viridis", end = 0.82, name = "Real series") +
    labs(x = expression(alpha),
         y = expression(hat(g)[2](alpha) == Var[PATP] / Var[mean])) +
    theme_patp
  ggsave(file.path(fig_dir, "fig10_real_data_panel.pdf"), fig10,
         width = 7.0, height = 4.8, device = cairo_pdf)
  cat("Saved fig10_real_data_panel.pdf\n")
} else {
  cat("Skipping Fig 10: run 07b_real_data_panel.R first to generate the panel grid.\n")
}

cat("\nAll experimental figures saved to", fig_dir, "\n")
