#!/usr/bin/env Rscript
# 10_robust_comparison.R
# PATP against robust and moment-based location estimators. Two parts:
#   A. asymptotic relative variance c_2-normalised (exact integrals, no simulation);
#   B. Monte Carlo with common random numbers, including the ADAPTIVE estimator that
#      selects alpha on every sample (the fixed-alpha runs of 03 do not show that cost).
# Everything is reported as N*Var/c_2, i.e. relative to the exact variance of the mean.
# Usage: Rscript 10_robust_comparison.R [M]     (default M = 16000; about 2 min on 12 cores)

.this_dir <- if (file.exists("05_full_patp_estimator.R")) "." else "R"
source(file.path(.this_dir, "05_full_patp_estimator.R"))   # p_i, patp_full, patp_proxy_internal
suppressPackageStartupMessages(library(parallel))
RNGkind("L'Ecuyer-CMRG")

arg   <- commandArgs(trailingOnly = TRUE)
M     <- if (length(arg)) as.integer(arg[1]) else 16000L
cores <- max(1L, min(12L, if (is.na(detectCores())) 8L else detectCores() - 2L))
grid  <- setdiff(round(seq(0.05, 0.95, 0.05), 2), 0.5)      # protected band |alpha-1/2| < 0.05

# ---- laws: density f, quantile q, generator r, second moment c2, Fisher information I --------
gg_law <- function(b) list(
  f = function(x) b / (2 * gamma(1 / b)) * exp(-abs(x)^b),
  q = function(u) sign(u - .5) * qgamma(2 * abs(u - .5), 1 / b)^(1 / b),
  r = function(n) sample(c(-1, 1), n, TRUE) * rgamma(n, 1 / b)^(1 / b),
  c2 = gamma(3 / b) / gamma(1 / b),
  I  = b^2 * gamma(2 - 1 / b) / gamma(1 / b))
cn_q <- function(u) vapply(u, function(v) if (v == .5) 0 else uniroot(function(x)
  .9 * pnorm(x) + .1 * pnorm(x, sd = 3) - v, c(-60, 60), tol = 1e-11)$root, 0)
laws <- list(
  "GG(4)"        = gg_law(4),
  "Gaussian"     = list(f = dnorm, q = qnorm, r = rnorm, c2 = 1, I = 1),
  "GG(1.5)"      = gg_law(1.5),
  "Student-t(6)" = list(f = function(x) dt(x, 6), q = function(u) qt(u, 6),
                        r = function(n) rt(n, 6), c2 = 6 / 4, I = 7 / 9),
  "Cont. normal" = list(f = function(x) .9 * dnorm(x) + .1 * dnorm(x, sd = 3), q = cn_q,
                        r = function(n) rnorm(n) * ifelse(runif(n) < .1, 3, 1),
                        c2 = 1.8, I = NA),
  "Laplace"      = gg_law(1),
  "Student-t(3)" = list(f = function(x) dt(x, 3), q = function(u) qt(u, 3),
                        r = function(n) rt(n, 3), c2 = 3, I = 4 / 6))

half <- function(g, up = Inf) {                               # 2 * integral over (0, up)
  br <- c(0, .5, 2, 6, 20); br <- c(br[br < up], up)
  2 * sum(vapply(seq_len(length(br) - 1), function(i)
    integrate(g, br[i], br[i + 1], rel.tol = 1e-10, subdivisions = 2000)$value, 0))
}
nu_of <- function(L) function(q) half(function(x) x^q * L$f(x))
g2_of <- function(nu, p) {
  c2 <- nu(2); m <- nu(p + 1); D <- c2 * nu(2 * p) - m^2; S <- m - p * c2 * nu(p - 1)
  D / (D + S^2)
}
finite_ok <- function(name, p) !(name == "Student-t(3)" && 2 * p >= 3)
laws[["Cont. normal"]]$I <- local({
  f <- laws[["Cont. normal"]]$f
  half(function(x) (.9 * x * dnorm(x) + .1 * x / 9 * dnorm(x, sd = 3))^2 / f(x), 40)
})

# ---- A. asymptotic relative variances ---------------------------------------------------------
asym <- function(name) {
  L <- laws[[name]]; f <- L$f; c2 <- L$c2; nu <- nu_of(L)
  s <- 1.4826 * L$q(.75); k <- 1.345 * s
  huber <- (half(function(x) x^2 * f(x), k) + k^2 * (1 - half(f, k))) / half(f, k)^2
  a <- L$q(.9)
  trim <- (half(function(x) x^2 * f(x), a) + .2 * a^2) / .8^2
  Fx <- function(x) vapply(x, function(t) .5 + integrate(f, 0, t, rel.tol = 1e-10)$value, 0)
  IF <- function(x) vapply(x, function(t) integrate(function(v) {u <- Fx(v); 6 * u * (1 - u)},
                                                     0, t, rel.tol = 1e-8)$value, 0)
  tl <- 2 * integrate(function(u) IF(L$q(u))^2, .5, 1 - 1e-10, rel.tol = 1e-5,
                      stop.on.error = FALSE)$value
  g <- vapply(grid, function(al) { p <- p_i(2, al)
    if (finite_ok(name, p)) g2_of(nu, p) else NA_real_ }, 0)
  ks <- which.min(g)
  data.frame(law = name, exkurt = if (name == "Student-t(3)") Inf else nu(4) / c2^2 - 3,
    mean = 1, median = 1 / (4 * f(0)^2 * c2), trimmed = trim / c2, huber = huber / c2,
    tl_mean = tl / c2, flom = nu(1) / (.25 * nu(-.5)^2) / c2,
    patp = g[ks], alpha_star = grid[ks], floor = 1 / (c2 * L$I))
}
A <- do.call(rbind, mclapply(names(laws), asym, mc.cores = min(cores, length(laws))))
dir.create(file.path(.this_dir, "results"), showWarnings = FALSE)
num <- vapply(A, is.numeric, TRUE); A_out <- A; A_out[num] <- lapply(A[num], round, 4)
write.csv(A_out, file.path(.this_dir, "results/robust_asymptotic.csv"), row.names = FALSE)
cat("\n=== Asymptotic variance relative to the sample mean ===\n"); print(A_out, row.names = FALSE)

# ---- B. Monte Carlo ----------------------------------------------------------------------------
huber_loc <- function(x, k = 1.345) {
  mu <- median(x); s <- mad(x)
  for (i in 1:50) { r <- (x - mu) / s; w <- pmin(1, k / pmax(abs(r), 1e-12))
    mn <- sum(w * x) / sum(w); if (abs(mn - mu) < 1e-8 * s) return(mn); mu <- mn }
  mu
}
tl_mean <- function(x) { n <- length(x); i <- seq_len(n)
  sum((i - 1) * (n - i) * sort(x)) / choose(n, 3) }
pg <- p_i(2, grid)
plug_in <- function(x) {                                      # criterion (b) of the paper on the grid
  r <- x - mean(x); a <- abs(r); la <- log(pmax(a, 1e-300)); sg <- sign(r); c2 <- mean(r^2)
  ph <- exp(outer(la, pg))
  nd <- colMeans(ph / a); m <- colMeans(ph * a); sp <- colMeans(sg * ph)
  F22 <- colMeans(ph^2) - sp^2; D <- c2 * F22 - m^2; S <- m - pg * c2 * nd
  D / (D + S^2)
}
one <- function(L, n, a_star) {
  x <- L$r(n); m0 <- mean(x); g <- plug_in(x); ah <- grid[which.min(g)]
  s2 <- mean((x - m0)^2)
  c(mean = m0, median = median(x), trimmed = mean(x, trim = .1), huber = huber_loc(x),
    tl_mean = tl_mean(x), flom = patp_proxy_internal(x, 0, m0),
    patp_oracle = patp_full(x, a_star, mu_init = m0, max_iter = 10),
    patp_adaptive = patp_full(x, ah, mu_init = m0, max_iter = 10),
    alpha_hat = ah, g_hat = min(g), kurt = mean((x - m0)^4) / s2^2, geary = mean(abs(x - m0)) / sqrt(s2))
}
est <- c("mean", "median", "trimmed", "huber", "tl_mean", "flom", "patp_oracle", "patp_adaptive")
Ns  <- c(50L, 100L, 200L, 500L, 1000L)
cells <- expand.grid(law = names(laws), N = Ns, stringsAsFactors = FALSE)
nchunk <- 8L
jobs <- merge(cells, data.frame(chunk = seq_len(nchunk)))
jobs <- jobs[order(-jobs$N), ]
run <- function(j) {
  L <- laws[[jobs$law[j]]]; n <- jobs$N[j]
  set.seed(20261227L + 1000L * match(jobs$law[j], names(laws)) + 100L * match(n, Ns) + jobs$chunk[j])
  t(replicate(M %/% nchunk, one(L, n, A$alpha_star[A$law == jobs$law[j]])))
}
raw <- mclapply(seq_len(nrow(jobs)), run, mc.cores = cores, mc.preschedule = FALSE)
stopifnot(!any(vapply(raw, inherits, TRUE, "try-error")))
mc <- lapply(seq_len(nrow(cells)), function(i) {
  hit <- which(jobs$law == cells$law[i] & jobs$N == cells$N[i])
  X <- do.call(rbind, raw[hit[order(jobs$chunk[hit])]]); n <- cells$N[i]; c2 <- laws[[cells$law[i]]]$c2
  E2 <- X[, est]^2 * n / c2                                   # true location is 0: squared error
  rel <- colMeans(E2)
  d <- E2[, "patp_adaptive"] - E2[, "huber"]
  kap <- X[, "kurt"]; ge <- X[, "geary"]
  data.frame(law = cells$law[i], N = n, M = nrow(X), t(round(rel, 4)),
    se_adaptive = round(sd(E2[, "patp_adaptive"]) / sqrt(nrow(X)), 4),
    adaptive_minus_huber = round(mean(d), 4), se_diff = round(sd(d) / sqrt(nrow(X)), 4),
    alpha_q10 = quantile(X[, "alpha_hat"], .1, names = FALSE),
    alpha_q50 = quantile(X[, "alpha_hat"], .5, names = FALSE),
    alpha_q90 = quantile(X[, "alpha_hat"], .9, names = FALSE),
    share_fractal = round(mean(X[, "alpha_hat"] < .5), 3),
    g_hat_mean = round(mean(X[, "g_hat"]), 4),
    cv_kurt = round(sd(kap) / mean(kap), 4), kurt_mean = round(mean(kap), 3),
    cv_geary = round(sd(ge) / mean(ge), 4))
})
mc <- do.call(rbind, mc)
write.csv(mc, file.path(.this_dir, "results/robust_monte_carlo.csv"), row.names = FALSE)
cat("\n=== Monte Carlo: N*MSE/c2 ===\n")
print(mc[order(match(mc$law, names(laws)), mc$N), c("law", "N", est, "adaptive_minus_huber", "se_diff")],
      row.names = FALSE)
print(mc[order(match(mc$law, names(laws)), mc$N), c("law", "N", "alpha_q10", "alpha_q50", "alpha_q90",
      "share_fractal", "g_hat_mean", "cv_kurt", "kurt_mean", "cv_geary")], row.names = FALSE)
cat(sprintf("\nM = %d per cell; Monte Carlo standard error of a relative MSE is about %.1f%%.\n",
            M, 100 * sqrt(2 / M)))
