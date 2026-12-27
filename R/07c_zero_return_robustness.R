#!/usr/bin/env Rscript
# 07c_zero_return_robustness.R
# Robustness of the §6 real-data panel (07b) to unchanged-quote days.
# 07b KEEPS zero log-returns by design; the paper also reports the
# result with them excluded. This script produces the second version.
#
# Two arms per series that has zero returns (TWUSD has none, so it is skipped):
#   zeros_kept      -> must reproduce results/real_data_panel.csv exactly
#                      (control: the analysis below is 07b's, unchanged)
#   zeros_excluded  -> the same analysis on x[x != 0]
# The script stops if the control arm does not match the stored panel.

suppressPackageStartupMessages({ library(dplyr) })

.this_dir <- if (file.exists("05_full_patp_estimator.R")) "." else "R"
source(file.path(.this_dir, "05_full_patp_estimator.R"))  # patp_full
source(file.path(.this_dir, "01_theoretical_g2.R"))       # g2_alpha, nu_q_t
source(file.path(.this_dir, "fetch_fred.R"))              # read_fred

# --- verbatim from 07b_real_data_panel.R -----------------------------------
.skew   <- function(x){m<-mean(x);s<-sqrt(mean((x-m)^2));mean((x-m)^3)/s^3}
.exkurt <- function(x){m<-mean(x);v<-mean((x-m)^2);mean((x-m)^4)/v^2-3}
huber_loc <- function(x,k=1.345,tol=1e-8,max_iter=50){
  mu<-median(x);s<-mad(x);if(!is.finite(s)||s<=1e-12)s<-sd(x)
  for(i in seq_len(max_iter)){r<-(x-mu)/s;w<-pmin(1,k/pmax(abs(r),1e-12))
    mn<-sum(w*x)/sum(w);if(abs(mn-mu)<tol*max(1,abs(mu)))return(mn);mu<-mn};mu}
dlog <- function(p){ p<-p[is.finite(p)&p>0]; r<-diff(log(p)); r[is.finite(r)] }

ag <- setdiff(seq(0.05, 0.95, 0.05), 0.5)
B  <- as.integer(Sys.getenv("R8_B", "2000"))

analyse <- function(s) {
  set.seed(2026)                           # per-series seed: order-independent, reproducible
  x <- s$x; n <- length(x)
  z <- (x - median(x)) / mad(x)            # unit robust scale (validated regime)
  ek <- .exkurt(z)
  est_mean<-numeric(B); est_med<-numeric(B); est_hub<-numeric(B)
  est_patp<-matrix(NA_real_, B, length(ag))
  for (b in seq_len(B)) {
    zb <- z[sample.int(n, n, replace=TRUE)]; m0 <- mean(zb)
    est_mean[b]<-m0; est_med[b]<-median(zb); est_hub[b]<-huber_loc(zb)
    for (k in seq_along(ag)) est_patp[b,k] <- patp_full(zb, ag[k], mu_init=m0)
  }
  v_mean <- var(est_mean)
  g2 <- apply(est_patp, 2, function(v) var(v[is.finite(v)])) / v_mean
  ks <- which.min(g2); a_emp <- ag[ks]
  i0 <- which.min(abs(ag-0.05)); i1 <- which.min(abs(ag-0.95))
  list(
    summary = data.frame(
      key=s$key, n=n,
      skew=round(.skew(x),3), exkurt=round(.exkurt(x),2),
      alpha_star_emp=a_emp, g2_star=round(g2[ks],4),
      var_reduction_pct=round(100*(1-g2[ks]),1),
      g2_fractal_a005=round(g2[i0],4), g2_classical_a095=round(g2[i1],4),
      curvature_classical=round(g2[i1]/g2[ks],3),
      g2_huber=round(var(est_hub)/v_mean,4),
      g2_median=round(var(est_med)/v_mean,4),
      median_tie_artifact = (var(est_med)/v_mean) > 1.5
    ),
    grid = data.frame(key=s$key, alpha=ag, g2_emp=round(g2,5))
  )
}
# ---------------------------------------------------------------------------

data(EuStockMarkets, package = "datasets")
series <- list(
  list(key="FTSE",   x=dlog(as.numeric(EuStockMarkets[, "FTSE"]))),
  list(key="CADUSD", x=dlog(read_fred("DEXCAUS")$value))
)

cat(sprintf("Zero-return robustness: B=%d bootstrap, alpha grid |%d pts|\n", B, length(ag)))
summ <- list(); grid <- list()
for (s in series) {
  n_zero <- sum(s$x == 0)
  for (arm in c("zeros_kept", "zeros_excluded")) {
    cat(sprintf("  %s / %s (n_zero=%d) ...\n", s$key, arm, n_zero))
    xs <- if (arm == "zeros_kept") s$x else s$x[s$x != 0]
    r <- analyse(list(key=s$key, x=xs))
    summ[[length(summ)+1]] <- cbind(arm=arm, n_zero_removed=if (arm=="zeros_kept") 0L else n_zero, r$summary)
    grid[[length(grid)+1]] <- cbind(arm=arm, r$grid)
  }
}
summ <- do.call(rbind, summ); grid <- do.call(rbind, grid)
summ <- summ[, c("key","arm","n","n_zero_removed", setdiff(names(summ), c("key","arm","n","n_zero_removed")))]

# --- control: zeros_kept must equal the stored 07b panel -------------------
if (B == 2000L) {
  panel <- read.csv(file.path("results", "real_data_panel.csv"))
  cols <- c("n","exkurt","alpha_star_emp","g2_star","var_reduction_pct",
            "g2_fractal_a005","g2_classical_a095","g2_huber","g2_median")
  for (k in unique(summ$key)) {
    a <- summ[summ$key == k & summ$arm == "zeros_kept", cols]
    p <- panel[panel$key == k, cols]
    if (!isTRUE(all.equal(unlist(a), unlist(p), check.attributes = FALSE, tolerance = 1e-9)))
      stop(sprintf("control arm for %s does not reproduce results/real_data_panel.csv", k))
  }
  cat("\nControl PASS: zeros_kept reproduces results/real_data_panel.csv for",
      paste(unique(summ$key), collapse=", "), "\n")
} else {
  cat("\nControl skipped: B != 2000, stored panel not comparable\n")
}

cat("\n=== Zero-return robustness ===\n")
print(summ[, c("key","arm","n","exkurt","alpha_star_emp","g2_star","var_reduction_pct",
               "g2_huber","g2_median","median_tie_artifact")], row.names=FALSE)

if (B == 2000L) {
  dir.create("results", showWarnings = FALSE)
  write.csv(summ, "results/zero_return_robustness.csv", row.names = FALSE)
  write.csv(grid, "results/zero_return_robustness_grid.csv", row.names = FALSE)
  cat("\nSaved results/zero_return_robustness.csv, results/zero_return_robustness_grid.csv\n")
}
