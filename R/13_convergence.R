#!/usr/bin/env Rscript
# 13_convergence.R
# Convergence of the empirical variance ratio of the full estimator to the closed form g_2(alpha),
# M = 20000 replications, with bootstrap standard errors. Replaces the convergence block of
# 03_monte_carlo.R, whose smaller M left deviations of 5-7 per cent at N = 4000 that were noise.
# Usage: Rscript 13_convergence.R      (about 1 min on 12 cores)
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
al <- c(0.05, 0.95); M <- 20000L; K <- 10L
job <- expand.grid(k = seq_len(K), law = names(laws), N = c(4000L, 2000L, 1000L, 500L, 250L, 100L),
                   stringsAsFactors = FALSE)
val <- mclapply(seq_len(nrow(job)), function(j) { set.seed(31000L + j); L <- laws[[job$law[j]]]
  t(replicate(M / K, { x <- L$r(job$N[j]); m <- mean(x)
    c(m, vapply(al, function(a) patp_full(x, a, mu_init = m, max_iter = 10), 0)) }))
}, mc.cores = min(12L, max(1L, if (is.na(detectCores())) 8L else detectCores() - 2L)), mc.preschedule = FALSE)
key <- unique(job[c("law", "N")]); set.seed(1)
out <- do.call(rbind, lapply(seq_len(nrow(key)), function(i) {
  E <- do.call(rbind, val[job$law == key$law[i] & job$N == key$N[i]]); v <- apply(E, 2, var)
  B <- replicate(200, { s <- sample.int(M, M, TRUE); w <- apply(E[s, ], 2, var); w[2:3] / w[1] })
  data.frame(distribution = key$law[i], N = key$N[i], alpha = al, var_ols = v[1], var_full = v[2:3],
             g2_empirical_full = v[2:3] / v[1], se = apply(B, 1, sd),
             g2_closed = vapply(al, function(a) g2(laws[[key$law[i]]]$nu, p_i(2, a)), 0)) }))
out <- out[order(match(out$distribution, names(laws)), out$N, out$alpha), ]
write.csv(out, file.path(.this_dir, "results/convergence_g2.csv"), row.names = FALSE)
o <- out[out$N == 4000, ]; o$rel_gap_pct <- round(100 * (o$g2_empirical_full / o$g2_closed - 1), 2)
o$z <- round((o$g2_empirical_full - o$g2_closed) / o$se, 2); print(o[, c(1, 3, 6:10)], digits = 4, row.names = FALSE)
