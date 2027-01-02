#!/usr/bin/env Rscript
# 21_scalar_vs_full.R
# Data of Figure 6 and of the bias statement in Section 6.2: the sample mean, the scalar signed-power
# estimator and the full estimator on the SAME samples in every cell, M = 20000 replications.
# Replaces monte_carlo.csv as the source of Figure 6; there the variance of the mean came from other samples.
# Every cell (law, N, alpha) has its own samples, so the 32 bias estimates are independent.
# Usage: Rscript 21_scalar_vs_full.R      (about 1 min on 12 cores)
.this_dir <- if (file.exists("05_full_patp_estimator.R")) "." else "R"
source(file.path(.this_dir, "05_full_patp_estimator.R"))
suppressPackageStartupMessages(library(parallel)); RNGkind("L'Ecuyer-CMRG")
sgn <- function(n) sample(c(-1, 1), n, TRUE)
gg  <- function(b) list(r = function(n) rgamma(n, 1 / b)^(1 / b) * sgn(n),
                        nu = function(q) gamma((q + 1) / b) / gamma(1 / b))
laws <- list(Laplace = gg(1), `GG(1.5)` = gg(1.5), `GG(4)` = gg(4),
  `Student-t(6)` = list(r = function(n) rt(n, 6), nu = function(q)
    6^(q / 2) * gamma((q + 1) / 2) * gamma((6 - q) / 2) / (gamma(.5) * gamma(3))))
g2 <- function(nu, p) { m <- nu(p + 1); D <- nu(2) * nu(2 * p) - m^2
  D / (D + (m - p * nu(2) * nu(p - 1))^2) }
scalar <- function(x, p, m) { f <- function(t) { u <- x - t; mean(sign(u) * abs(u)^p) }
  w <- 5 * sd(x); uniroot(f, c(m - w, m + w), tol = 1e-8)$root }
M <- 20000L; K <- 10L
cell <- expand.grid(alpha = c(.05, .30, .70, .95), law = names(laws), N = c(100L, 500L), stringsAsFactors = FALSE)
job <- expand.grid(k = seq_len(K), i = seq_len(nrow(cell)))
job <- job[order(-cell$N[job$i]), ]
val <- mclapply(seq_len(nrow(job)), function(j) { i <- job$i[j]; set.seed(41000L + 100L * i + job$k[j])
  L <- laws[[cell$law[i]]]; a <- cell$alpha[i]; p <- p_i(2, a)
  t(replicate(M / K, { x <- L$r(cell$N[i]); m <- mean(x)
    c(m, scalar(x, p, m), patp_full(x, a, mu_init = m, max_iter = 10)) }))
}, mc.cores = min(12L, max(1L, if (is.na(detectCores())) 8L else detectCores() - 2L)), mc.preschedule = FALSE)
stopifnot(!vapply(val, inherits, TRUE, "try-error")); set.seed(1)
out <- do.call(rbind, lapply(seq_len(nrow(cell)), function(i) {
  E <- do.call(rbind, val[job$i == i]); stopifnot(dim(E) == c(M, 3), is.finite(E)); v <- apply(E, 2, var)
  B <- replicate(200, { s <- sample.int(M, M, TRUE); w <- apply(E[s, ], 2, var); w[2:3] / w[1] })
  nu <- laws[[cell$law[i]]]$nu
  data.frame(distribution = cell$law[i], N = cell$N[i], alpha = cell$alpha[i], M = M, var_mean = v[1],
             g2_scalar = v[2] / v[1], se_scalar = sd(B[1, ]), g2_full = v[3] / v[1], se_full = sd(B[2, ]),
             g2_closed = g2(nu, p_i(2, cell$alpha[i])), bias_full = mean(E[, 3]), var_full = v[3]) }))
write.csv(out, file.path(.this_dir, "results/scalar_vs_full.csv"), row.names = FALSE)
