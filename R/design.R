# Shared definitions from the original comparison.
.this_dir <- if (file.exists("05_full_patp_estimator.R")) "." else "R"
source(file.path(.this_dir, "05_full_patp_estimator.R"))   # p_i, patp_full, patp_proxy_internal
suppressPackageStartupMessages(library(parallel))
RNGkind("L'Ecuyer-CMRG")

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


huber_loc <- function(x, k = 1.345) {
  mu <- median(x); s <- mad(x)
  for (i in 1:50) { r <- (x - mu) / s; w <- pmin(1, k / pmax(abs(r), 1e-12))
    mn <- sum(w * x) / sum(w); if (abs(mn - mu) < 1e-8 * s) return(mn); mu <- mn }
  mu
}
tl_mean <- function(x) { n <- length(x); i <- seq_len(n)
  sum((i - 1) * (n - i) * sort(x)) / choose(n, 3) }
pg <- p_i(2, grid)
plug_in <- function(x) {                                      # criterion (a) of the paper on the grid
  r <- x - mean(x); a <- abs(r); la <- log(pmax(a, 1e-300)); sg <- sign(r); c2 <- mean(r^2)
  ph <- exp(outer(la, pg))
  nd <- colMeans(ph / a); m <- colMeans(ph * a); sp <- colMeans(sg * ph)
  F22 <- colMeans(ph^2) - sp^2; D <- c2 * F22 - m^2; S <- m - pg * c2 * nd
  D / (D + S^2)
}
