#!/usr/bin/env Rscript
# 15_asymmetry_bias.R
# What happens outside the symmetric scope: probability limit of the full S = 2 estimator minus the
# mean, in units of sigma, for centred gamma errors of skewness gamma3. N0 is the sample size at
# which the squared asymptotic bias equals the variance of the sample mean.
# Deterministic (numerical integration), a few seconds. Usage: Rscript 15_asymmetry_bias.R
.this_dir <- if (file.exists("05_full_patp_estimator.R")) "." else "R"
source(file.path(.this_dir, "05_full_patp_estimator.R"))
lim <- function(g3, a) {
  k <- 4 / g3^2; p <- p_i(2, a); f <- function(x) dgamma(x, k, rate = sqrt(k))   # variance 1, mean sqrt(k)
  E <- function(g, t) { m <- sqrt(k) + t
    integrate(function(x) g(x - m) * f(x), 0, m, rel.tol = 1e-10, subdivisions = 2000L)$value +
    integrate(function(x) g(x - m) * f(x), m, Inf, rel.tol = 1e-10, subdivisions = 2000L)$value }
  step <- function(t) { s <- E(function(u) sign(u) * abs(u)^p, t); np <- E(function(u) abs(u)^(p + 1), t)
    F22 <- E(function(u) abs(u)^(2 * p), t) - s^2; F12 <- np - (-t) * s
    b2 <- p * E(function(u) abs(u)^(p - 1), t); D <- F22 - F12^2
    h <- c(F22 - F12 * b2, -F12 + b2) / D; t + (h[1] * (-t) + h[2] * s) / (h[1] + h[2] * b2) }
  t <- 0; for (i in 1:200) { u <- step(t); if (abs(u - t) < 1e-10) break; t <- u }
  c(first = step(0), root = u) }
out <- expand.grid(skewness = c(0.25, 0.5, 1), alpha = c(0.05, 0.3, 0.7, 0.95))
v <- t(mapply(lim, out$skewness, out$alpha)); out$bias_sigma <- round(v[, "root"], 4)
out$bias_first_step <- round(v[, "first"], 4); out$N0 <- round(1 / v[, "root"]^2)
set.seed(1); k <- 4; x <- (rgamma(4e6, k) - k) / sqrt(k)               # simulation control at skewness 1
ctl <- vapply(c(0.05, 0.95), function(a) patp_full(x, a, mu_init = mean(x), max_iter = 50) - mean(x), 0)
stopifnot(all(abs(ctl - out$bias_sigma[out$skewness == 1 & out$alpha %in% c(0.05, 0.95)]) < 5e-3))
write.csv(out, file.path(.this_dir, "results/asymmetry_bias.csv"), row.names = FALSE)
print(out, row.names = FALSE); cat("control (N = 4e6):", round(ctl, 4), "\n")
