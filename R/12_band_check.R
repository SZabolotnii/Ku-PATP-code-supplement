#!/usr/bin/env Rscript
# 12_band_check.R
# Why the calibration grid keeps |alpha - 1/2| >= 0.05: finite-sample relative variance
# N*MSE/c2 of the full estimator for FIXED alpha approaching 1/2, against the closed form
# (which stays bounded and tends to the efficiency of the basis {xi, xi ln|xi|}).
# Usage: Rscript 12_band_check.R       (about 20 s)
.this_dir <- if (file.exists("05_full_patp_estimator.R")) "." else "R"
source(file.path(.this_dir, "05_full_patp_estimator.R"))
suppressPackageStartupMessages(library(parallel)); RNGkind("L'Ecuyer-CMRG")
laws <- list(Laplace = list(r = function(n) sample(c(-1, 1), n, TRUE) * rexp(n), c2 = 2,
                            nu = function(q) gamma(q + 1)),
             `Student-t(6)` = list(r = function(n) rt(n, 6), c2 = 1.5, nu = function(q)
               6^(q / 2) * gamma((q + 1) / 2) * gamma((6 - q) / 2) / (gamma(.5) * gamma(3))))
g2 <- function(nu, p) { m <- nu(p + 1); D <- nu(2) * nu(2 * p) - m^2
  D / (D + (m - p * nu(2) * nu(p - 1))^2) }
al <- c(0.05, 0.25, 0.40, 0.45, 0.47, 0.48, 0.52, 0.53, 0.55, 0.60, 0.75, 0.95); M <- 6000L
job <- expand.grid(law = names(laws), N = c(200L, 1000L), alpha = al, stringsAsFactors = FALSE)
val <- mclapply(seq_len(nrow(job)), function(j) { set.seed(5000L + j); L <- laws[[job$law[j]]]
  e <- replicate(M, { x <- L$r(job$N[j]); patp_full(x, job$alpha[j], mu_init = mean(x), max_iter = 10) })
  c(mse = mean(e^2) * job$N[j] / L$c2, iqr = (IQR(e) / 1.349)^2 * job$N[j] / L$c2) }, mc.cores = 12L)
job$g2_closed <- mapply(function(l, a) g2(laws[[l]]$nu, p_i(2, a)), job$law, job$alpha)
job <- cbind(job, round(do.call(rbind, val), 4)); job$g2_closed <- round(job$g2_closed, 4)
write.csv(job, file.path(.this_dir, "results/band_check.csv"), row.names = FALSE)
print(job[order(job$law, job$N, job$alpha), ], row.names = FALSE)
