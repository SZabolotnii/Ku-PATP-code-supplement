#!/usr/bin/env Rscript
# 11_real_data_robust.R
# Real-data panel of 07b/07c with every robust comparator of 10_robust_comparison.R
# For each series and each treatment
# of zero-return days:
#   full    bootstrap variance ratio to the mean, SAME resamples as 07b/07c (seed 2026, B = 2000),
#           so the PATP and Huber columns must reproduce the stored files (checked below);
#   split   alpha chosen on one half of the record, efficiency measured on the other half
#           (real_data_split.csv): removes the optimism of an in-sample minimum;
#   block   the full-record ratios under a circular block bootstrap (block length 20 days);
#   sym     z = (PATP - mean)/sqrt(c2*(1-g2)/n), a specification check of symmetry.
# Usage: Rscript 11_real_data_robust.R          (about 1 min on 12 cores)
# atom_z, centre_z: position of a zero return and of the PATP estimate on the standardised scale.

.this_dir <- if (file.exists("05_full_patp_estimator.R")) "." else "R"
source(file.path(.this_dir, "05_full_patp_estimator.R"))
source(file.path(.this_dir, "fetch_fred.R"))
suppressPackageStartupMessages(library(parallel))
res <- function(f) file.path(.this_dir, "results", f)

huber_loc <- function(x, k = 1.345, tol = 1e-8, max_iter = 50) {      # as in 07b
  mu <- median(x); s <- mad(x); if (!is.finite(s) || s <= 1e-12) s <- sd(x)
  for (i in seq_len(max_iter)) { r <- (x - mu) / s; w <- pmin(1, k / pmax(abs(r), 1e-12))
    mn <- sum(w * x) / sum(w); if (abs(mn - mu) < tol * max(1, abs(mu))) return(mn); mu <- mn }
  mu
}
tl_mean <- function(x) { n <- length(x); i <- seq_len(n); w <- (i - 1) * (n - i)
  sum(w * sort(x)) / sum(w) }
dlog <- function(p) { p <- p[is.finite(p) & p > 0]; r <- diff(log(p)); r[is.finite(r)] }
ag <- setdiff(round(seq(0.05, 0.95, 0.05), 2), 0.5)
B  <- 2000L

data(EuStockMarkets, package = "datasets")
raw <- list(FTSE = dlog(as.numeric(EuStockMarkets[, "FTSE"])),
            TWUSD = dlog(read_fred("DTWEXBGS")$value), CADUSD = dlog(read_fred("DEXCAUS")$value))
stored <- read.csv(res("zero_return_robustness.csv")); panel <- read.csv(res("real_data_panel.csv"))

all_est <- function(z, a) { m <- mean(z)
  c(mean = m, median = median(z), trimmed = mean(z, trim = .1), huber = huber_loc(z),
    tl_mean = tl_mean(z), flom = patp_proxy_internal(z, 0, m), patp = patp_full(z, a, mu_init = m)) }
ratios <- function(E) apply(E, 2, var) / var(E[, "mean"])
boot <- function(z, a, B, idx) { E <- t(vapply(seq_len(B), function(b) all_est(z[idx(length(z))], a),
                                               numeric(7))); E }
iid   <- function(n) sample.int(n, n, replace = TRUE)
block <- function(n, l = 20L) { s <- sample.int(n, ceiling(n / l), replace = TRUE)
  ((rep(s, each = l) + rep(0:(l - 1L), length(s)) - 1L) %% n + 1L)[seq_len(n)] }
pick <- function(z, B = 2000L) {                                 # criterion of the paper: bootstrap variance
  E <- vapply(seq_len(B), function(b) { zb <- z[iid(length(z))]; m <- mean(zb)
    vapply(ag, function(a) patp_full(zb, a, mu_init = m), 0) }, numeric(length(ag)))
  ag[which.min(apply(E, 1, var))] }
sdiff <- function(E) sd(replicate(400, { i <- sample.int(nrow(E), nrow(E), TRUE); r <- ratios(E[i, ])
  r["patp"] - r["huber"] }))
series <- function(key, arm) { x <- raw[[key]]; if (arm == "zeros_excluded") x[x != 0] else x }
std    <- function(x) (x - median(x)) / mad(x)

full_job <- function(key, arm) {
  x <- series(key, arm); n <- length(x); z <- std(x)
  ref <- if (key == "TWUSD") panel[panel$key == key, ] else stored[stored$key == key & stored$arm == arm, ]
  a <- ref$alpha_star_emp
  set.seed(2026); E <- boot(z, a, B, iid); g <- ratios(E); se <- sdiff(E)
  bl <- ratios(boot(z, a, B, block))
  full <- all_est(z, a); c2 <- mean((z - mean(z))^2)
  zs <- (full["patp"] - full["mean"]) / sqrt(c2 * (1 - g["patp"]) / n)
  data.frame(key = key, arm = arm, n = n, alpha = a, t(round(g[-1], 4)),
    patp_minus_huber = round(g["patp"] - g["huber"], 4), se_diff = round(se, 4),
    block_patp = round(bl["patp"], 4), block_huber = round(bl["huber"], 4),
    sym_z = round(zs, 2), n_zero = sum(x == 0),
    atom_z = round((0 - median(x)) / mad(x), 4), centre_z = round(full[["patp"]], 4),
    stored_patp = ref$g2_star, stored_huber = ref$g2_huber, row.names = NULL)
}
# alpha chosen on one half, efficiency measured on the other. "time": first against second half of
# the record; "interleaved": odd against even days (same volatility regimes in both halves).
split_job <- function(key, arm, type, half) {
  z <- std(series(key, arm)); n <- length(z)
  h <- if (type == "time") seq_len(n) <= n / 2 else seq_len(n) %% 2 == 1
  tr <- if (half == 1) h else !h
  set.seed(7000L + 10L * match(key, names(raw)) + half + 100L * (arm == "zeros_excluded") + 1000L * (type == "time"))
  ah <- pick(z[tr]); E <- boot(z[!tr], ah, B, iid); r <- ratios(E)
  data.frame(key = key, arm = arm, split = type, half = half, alpha = ah, patp = r["patp"], huber = r["huber"],
             median = r["median"], diff = r["patp"] - r["huber"], se = sdiff(E), row.names = NULL)
}
J <- list(c("FTSE", "zeros_kept"), c("FTSE", "zeros_excluded"), c("TWUSD", "zeros_kept"),
          c("CADUSD", "zeros_kept"), c("CADUSD", "zeros_excluded"))
S <- do.call(rbind, lapply(J, function(j) expand.grid(key = j[1], arm = j[2],
       type = c("time", "interleaved"), half = 1:2, stringsAsFactors = FALSE)))
S <- S[order(match(S$key, c("CADUSD", "TWUSD", "FTSE"))), ]          # longest jobs first
mc <- min(12L, max(1L, if (is.na(detectCores())) 8L else detectCores() - 2L))
run <- function(X, f) { o <- mclapply(X, f, mc.cores = mc, mc.preschedule = FALSE)
  bad <- vapply(o, inherits, TRUE, "try-error"); if (any(bad)) stop(o[bad][[1]]); do.call(rbind, o) }
out <- run(J, function(j) full_job(j[1], j[2]))
stopifnot(all(abs(out$patp - out$stored_patp) < 5e-4), all(abs(out$huber - out$stored_huber) < 5e-4))
write.csv(out[setdiff(names(out), c("stored_patp", "stored_huber"))], res("real_data_robust.csv"), row.names = FALSE)
sp <- run(seq_len(nrow(S)), function(i) split_job(S$key[i], S$arm[i], S$type[i], S$half[i]))
sp <- sp[order(sp$key, sp$arm, sp$split, sp$half), ]; sp[, 6:10] <- round(sp[, 6:10], 4)
write.csv(sp, res("real_data_split.csv"), row.names = FALSE)
options(width = 200); print(out, row.names = FALSE); print(sp, row.names = FALSE)
cat("\nControl passed: PATP and Huber columns reproduce the stored 07b/07c results.\n")
