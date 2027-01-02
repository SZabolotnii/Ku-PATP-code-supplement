#!/usr/bin/env Rscript
# run_all.R - runs every script of the paper in order, each in its own Rscript process.
#   01 theoretical g_2(alpha); 02 theoretical figures; 05 the estimator; 03 Monte Carlo;
#   06 regression; 07, 07b, 07c real data; 08 GMM equivalence; 09 Cramer-Rao bound;
#   10-12 robust estimators, real-data comparison, band near alpha = 1/2; 13 convergence;
#   21 scalar and full estimator on common samples (Fig. 6);
#   15 bias under asymmetry; 14 LaTeX tables; 04 figures of the experiments;
#   16 compares the numbers in the text of the paper with results/.

scripts <- c("01_theoretical_g2.R",
             "02_visualizations.R",
             "05_full_patp_estimator.R",
             "03_monte_carlo.R",
             "06_patp_regression.R",
             "07_real_data_application.R",
             "07b_real_data_panel.R",
             "07c_zero_return_robustness.R",
             "08_gmm_equivalence.R",
             "09_cramer_rao_floor.R",
             "10_robust_comparison.R",
             "11_real_data_robust.R",
             "12_band_check.R",
             "13_convergence.R",
             "21_scalar_vs_full.R",
             "15_asymmetry_bias.R",
             "14_latex_tables.R",
             "04_results_viz.R",
             "16_check_text_numbers.R",
             "17_calibration.R",
             "18_t3.R",
             "19_midpoint.R",
             "20_check_revision.R")

# Resolve script directory so `Rscript R/run_all.R` from repo root works
# the same as `cd R && Rscript run_all.R`.
script_dir <- {
  args <- commandArgs(trailingOnly = FALSE)
  match <- grep("^--file=", args, value = TRUE)
  if (length(match) > 0) {
    dirname(sub("^--file=", "", match[1]))
  } else if (file.exists("01_theoretical_g2.R")) {
    "."
  } else {
    "R"
  }
}
old_wd <- getwd()
setwd(script_dir)
on.exit(setwd(old_wd), add = TRUE)

t_start <- Sys.time()
for (s in scripts) {
  cat("\n=== Running", s, "===\n")
  t0 <- Sys.time()
  if (system2(file.path(R.home("bin"), "Rscript"), s) != 0L) stop(s, " failed")
  cat(sprintf("[%.1fs] %s done\n",
              as.numeric(Sys.time() - t0, units = "secs"), s))
}
cat(sprintf("\nTotal: %.1fs\n",
            as.numeric(Sys.time() - t_start, units = "secs")))
