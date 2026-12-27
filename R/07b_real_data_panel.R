#!/usr/bin/env Rscript
# 07b_real_data_panel.R
# Multi-series real-data demonstration of the *adaptive role of alpha*.
# 07_real_data_application.R shows ONE series (FTSE) in depth;
# here we apply the same validated full F_2^{-1}b estimator (patp_full, R/05)
# to a panel of SYMMETRIC real series spanning a range of tail weight, and show
# that the data-driven alpha* moves predictably with kurtosis and that a fixed
# basis (classical alpha=1, or fractal alpha=0) leaves efficiency on the table.
#
# Panel (all |skew| < 0.12, finite variance -> symmetric g_2(alpha) regime):
#   FTSE       EuStockMarkets daily log-returns        exkurt ~ 2.6  (light)
#   TW-dollar  FRED DTWEXBGS broad US$ index, dlog     exkurt ~ 4.3  (moderate)
#   CAD/USD    FRED DEXCAUS spot rate, dlog            exkurt ~ 9.1  (heavy)
#
# FX series resolve via R/fetch_fred.R (lake / FRED download, SHA-verified).
# Note on baselines: raw FX quotes are discretised, so the sample MEDIAN's
# bootstrap variance is artefactually inflated by ties; Huber is the clean
# robust baseline and is reported as primary. Median is reported with a flag.

suppressPackageStartupMessages({ library(dplyr) })

.this_dir <- if (file.exists("05_full_patp_estimator.R")) "." else "R"
source(file.path(.this_dir, "05_full_patp_estimator.R"))  # patp_full
source(file.path(.this_dir, "01_theoretical_g2.R"))       # g2_alpha, nu_q_t
source(file.path(.this_dir, "fetch_fred.R"))              # read_fred

set.seed(2026)

.skew   <- function(x){m<-mean(x);s<-sqrt(mean((x-m)^2));mean((x-m)^3)/s^3}
.exkurt <- function(x){m<-mean(x);v<-mean((x-m)^2);mean((x-m)^4)/v^2-3}
huber_loc <- function(x,k=1.345,tol=1e-8,max_iter=50){
  mu<-median(x);s<-mad(x);if(!is.finite(s)||s<=1e-12)s<-sd(x)
  for(i in seq_len(max_iter)){r<-(x-mu)/s;w<-pmin(1,k/pmax(abs(r),1e-12))
    mn<-sum(w*x)/sum(w);if(abs(mn-mu)<tol*max(1,abs(mu)))return(mn);mu<-mn};mu}

# log-returns of a positive price/level series. Zero-return (unchanged-quote)
# days are KEPT, matching 07_real_data_application.R so the FTSE point here is
# identical to the standalone §6.6 example; a robustness note in the manuscript
# reports the (qualitatively unchanged) result when they are excluded.
dlog <- function(p){ p<-p[is.finite(p)&p>0]; r<-diff(log(p)); r[is.finite(r)] }

# series loaders -> numeric vector of returns
load_panel <- function() {
  data(EuStockMarkets, package = "datasets")
  ftse <- dlog(as.numeric(EuStockMarkets[, "FTSE"]))
  list(
    list(key="FTSE",    label="FTSE (equity index)",        x=ftse),
    list(key="TWUSD",   label="Broad US$ index (DTWEXBGS)", x=dlog(read_fred("DTWEXBGS")$value)),
    list(key="CADUSD",  label="CAD/USD rate (DEXCAUS)",      x=dlog(read_fred("DEXCAUS")$value))
  )
}

ag <- setdiff(seq(0.05, 0.95, 0.05), 0.5)
B  <- 2000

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
  # theoretical kurtosis-matched Student-t curve
  nu <- 4 + 6/ek
  g2_th <- if (nu > 4) sapply(ag, function(a)
             g2_alpha(a, 1, function(q) nu_q_t(q,nu), function(q) 0)) else rep(NA, length(ag))
  a_th <- if (all(is.finite(g2_th))) ag[which.min(g2_th)] else NA_real_
  list(
    summary = data.frame(
      key=s$key, label=s$label, n=n,
      skew=round(.skew(x),3), exkurt=round(.exkurt(x),2),
      alpha_star_emp=a_emp, g2_star=round(g2[ks],4),
      var_reduction_pct=round(100*(1-g2[ks]),1),
      g2_fractal_a005=round(g2[i0],4), g2_classical_a095=round(g2[i1],4),
      curvature_classical=round(g2[i1]/g2[ks],3),
      g2_huber=round(var(est_hub)/v_mean,4),
      g2_median=round(var(est_med)/v_mean,4),
      median_tie_artifact = (var(est_med)/v_mean) > 1.5,
      nu_matched_t=round(nu,2), alpha_star_theory=a_th,
      g2_theory_at_emp=round(if(all(is.finite(g2_th))) g2_th[ks] else NA,4)
    ),
    grid = data.frame(key=s$key, label=s$label, alpha=ag,
                      g2_emp=round(g2,5), g2_theory=round(g2_th,5))
  )
}

cat(sprintf("PATP real-data panel: B=%d bootstrap, alpha grid |%d pts|\n", B, length(ag)))
res <- lapply(load_panel(), function(s){ cat("  analysing", s$key, "...\n"); analyse(s) })

summ <- do.call(rbind, lapply(res, `[[`, "summary"))
grid <- do.call(rbind, lapply(res, `[[`, "grid"))
summ <- summ[order(summ$exkurt), ]

cat("\n=== Adaptive role of alpha across symmetric real series (ordered by tail weight) ===\n")
print(summ[, c("label","exkurt","alpha_star_emp","g2_star","var_reduction_pct",
               "g2_classical_a095","curvature_classical","g2_huber")], row.names=FALSE)
cat("\nReading: heavier tails -> deeper gain (g2_star down, var_reduction up) and larger\n",
    "curvature (classical alpha=1 increasingly suboptimal vs the adaptive alpha*).\n")

dir.create("results", showWarnings = FALSE)
write.csv(summ, "results/real_data_panel.csv", row.names = FALSE)
write.csv(grid, "results/real_data_panel_grid.csv", row.names = FALSE)
cat("\nSaved results/real_data_panel.csv, results/real_data_panel_grid.csv\n")
