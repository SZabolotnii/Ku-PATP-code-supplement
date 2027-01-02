# 16_check_text_numbers.R -- the statements in the text of the paper against results/*.csv.
# Table bodies come from 14_latex_tables.R; this script covers the sentences around them.
# Stops with an error if one statement no longer holds. Runs in seconds. Usage: Rscript 16_check_text_numbers.R

rd <- function(f) read.csv(file.path("results", f), stringsAsFactors = FALSE)
bad <- 0
ok <- function(what, cond) {
  cond <- isTRUE(all(cond)); if (!cond) bad <<- bad + 1
  cat(sprintf("[%s] %s\n", if (cond) "PASS" else "FAIL", what))
}
r <- function(x, y, d) all(abs(x - y) <= 0.5 * 10^-d + 1e-9)       # x printed with d decimals is y

a <- rd("robust_asymptotic.csv"); A <- function(l, k) a[a$law == l, k]
ok("GG(4): PATP 0.741, Huber 1.133, all others above 1",
   c(r(A("GG(4)", "patp"), .741, 3), r(A("GG(4)", "huber"), 1.133, 3),
     a[a$law == "GG(4)", c("median", "trimmed", "huber", "tl_mean", "flom")] > 1))
ok("Laplace: 0.546 / 0.717 / median 0.500",
   c(r(A("Laplace", "patp"), .546, 3), r(A("Laplace", "huber"), .717, 3), r(A("Laplace", "median"), .5, 3)))
ok("Contaminated normal: 0.720 against 0.729",
   c(r(A("Cont. normal", "huber"), .720, 3), r(A("Cont. normal", "trimmed"), .720, 3), r(A("Cont. normal", "patp"), .729, 3)))
ok("t(6): PATP = Huber = trimmed = 0.862, TL-mean 0.859, bound 0.857",
   c(r(A("Student-t(6)", "patp"), .862, 3), r(A("Student-t(6)", "huber"), .862, 3), r(A("Student-t(6)", "trimmed"), .862, 3),
     r(A("Student-t(6)", "tl_mean"), .859, 3), r(A("Student-t(6)", "floor"), .857, 3)))
ok("t(3): PATP ahead of Huber by 0.007", r(A("Student-t(3)", "huber") - A("Student-t(3)", "patp"), .007, 3))
ok("FLOM within 0.05 of PATP for GG(1.5), t(6), t(3)",
   abs(a$flom - a$patp)[a$law %in% c("GG(1.5)", "Student-t(6)", "Student-t(3)")] < .05)

m <- rd("robust_monte_carlo.csv"); d <- function(N) { x <- m[m$N == N, ]; setNames(x$adaptive_minus_huber, x$law) }
d50 <- d(50); d100 <- d(100); d500 <- d(500); d1000 <- d(1000)
ok("16000 replications", m$M == 16000)
ok("N=50: worse than Huber for six of seven laws, by 0.02 to 0.17", c(sum(d50 > 0) == 6, r(range(d50[d50 > 0]), c(.02, .17), 2)))
ok("N=50: worse than the mean for Gaussian and GG(1.5) only",
   setequal(m$law[m$N == 50 & m$patp_adaptive > m$mean], c("Gaussian", "GG(1.5)")))
ok("N=100: Huber better for four laws, t(3) within 0.005",
   c(sum(d100 > .005) == 4, abs(d100["Student-t(3)"]) < .005))
ok("GG(4): PATP better at every N", m$adaptive_minus_huber[m$law == "GG(4)"] < 0)
ok("N>=500: better than Huber for the same five laws",
   c(setequal(names(d500)[d500 < 0], c("GG(4)", "Gaussian", "GG(1.5)", "Laplace", "Student-t(3)")), setequal(names(d1000)[d1000 < 0], names(d500)[d500 < 0])))
ok("N>=500: GG(4) 0.35-0.38, Laplace 0.14-0.15, the other three at most 0.03",
   c(r(-c(d500["GG(4)"], d1000["GG(4)"]), c(.35, .38), 2), r(-c(d500["Laplace"], d1000["Laplace"]), c(.14, .15), 2),
     -c(d500, d1000)[names(c(d500, d1000)) %in% c("Gaussian", "GG(1.5)", "Student-t(3)")] <= .0305))
ok("t(6) and contaminated normal: Huber better at every N, 0.01 and 0.02 at N=1000",
   c(m$adaptive_minus_huber[m$law %in% c("Student-t(6)", "Cont. normal")] > 0, r(d1000["Student-t(6)"], .01, 2), r(d1000["Cont. normal"], .02, 2)))
L <- m[m$law == "Laplace", ]
ok("Laplace: median best at every N; FLOM better than PATP at N=50",
   c(L$median < pmin(L$huber, L$flom, L$trimmed, L$tl_mean, L$patp_oracle, L$patp_adaptive), L$flom[L$N == 50] < L$patp_adaptive[L$N == 50]))
ok("N=100: central 80% of alpha-hat covers the grid for five laws",
   sum(m$N == 100 & m$alpha_q10 == .05 & m$alpha_q90 == .95) == 5)
ok("N=1000, Laplace: alpha-hat in [0.05, 0.35]", c(L$alpha_q10[L$N == 1000] == .05, L$alpha_q90[L$N == 1000] == .35))
ok("Gaussian, N=100: mean of the minimized criterion 0.86", r(m$g_hat_mean[m$law == "Gaussian" & m$N == 100], .86, 2))
k <- function(l, N, c) m[m$law == l & m$N == N, c]
ok("CV of the kurtosis, t(6): 0.53 and 0.56; Geary ratio 0.058 and 0.018",
   c(r(k("Student-t(6)", 50, "cv_kurt"), .53, 2), r(k("Student-t(6)", 1000, "cv_kurt"), .56, 2),
     r(k("Student-t(6)", 50, "cv_geary"), .058, 3), r(k("Student-t(6)", 1000, "cv_geary"), .018, 3)))
ok("t(3): mean sample kurtosis 7.2 and 32.3",
   c(r(k("Student-t(3)", 50, "kurt_mean"), 7.2, 1), r(k("Student-t(3)", 1000, "kurt_mean"), 32.3, 1)))

v <- rd("convergence_g2.csv"); V <- v[v$N == 4000, ]; gap <- V$g2_empirical_full / V$g2_closed - 1; z <- (V$g2_empirical_full - V$g2_closed) / V$se
t6 <- V$distribution == "Student-t(6)" & V$alpha == .95
ok("N=4000: seven ratios within 1.8% and 2.1 s.e.", c(sum(!t6) == 7, abs(gap[!t6]) < .018, abs(z[!t6]) < 2.1))
ok("t(6), alpha 0.95: 0.861, 2.3% below 0.881", c(r(V$g2_empirical_full[t6], .861, 3), r(-100 * gap[t6], 2.3, 1), r(V$g2_closed[t6], .881, 3)))
w <- v[v$N == 100 & v$alpha == .05, ]
ok("N=100, alpha 0.05: above the limit, by up to 20%", c(w$g2_empirical_full > w$g2_closed, r(max(w$g2_empirical_full / w$g2_closed - 1), .20, 2)))

s <- rd("scalar_vs_full.csv"); q <- abs(s$bias_full) / sqrt(s$var_full); h <- s[s$N == 500, ]
ok("bias below 0.02 s.d. in 32 cells, chi-square 25.0", c(length(q) == 32, s$M == 20000, q < .02, r(sum(s$M * q^2), 25.0, 1)))
ok("scalar estimator, Laplace, alpha 0.95, N=500: above 2.5", h$g2_scalar[h$distribution == "Laplace" & h$alpha == .95] > 2.5)
ok("full estimator, N=500: 16 points within 4% of the closed form", c(nrow(h) == 16, abs(h$g2_full / h$g2_closed - 1) < .04))
ok("alpha 0.05: scalar better for GG(1.5) and t(6) only",
   setequal(h$distribution[h$alpha == .05 & h$g2_scalar < h$g2_full], c("GG(1.5)", "Student-t(6)")))
ok("scalar: largest gap at alpha < 1/2 for GG(4), at alpha > 1/2 for the other laws",
   { e <- abs(h$g2_scalar / h$g2_closed - 1); vapply(unique(h$distribution), function(l) { k <- h$distribution == l
     (h$alpha[k][which.max(e[k])] < .5) == (l == "GG(4)") }, TRUE) })

g <- rd("regression_mc.csv"); G <- function(l, al, k) g[g$law == l & g$alpha == al, k]
ok("regression ratios", c(r(G("Laplace", .05, "g2_emp"), .597, 3), r(G("Laplace", .95, "g2_emp"), .710, 3), r(G("GG(4)", .05, "g2_emp"), .844, 3),
   r(G("GG(4)", .95, "g2_emp"), .763, 3), r(G("Student-t(6)", .05, "g2_emp"), .924, 3), r(G("Student-t(6)", .95, "g2_emp"), .847, 3)))
gg <- g[g$alpha != .5 & g$law %in% c("Laplace", "GG(4)", "Student-t(6)"), ]
ok("regression: largest deviation 9%, Laplace, alpha 0.05",
   { e <- abs(gg$g2_emp / gg$g2_theo - 1); c(r(100 * max(e), 9, 0), gg$law[which.max(e)] == "Laplace", gg$alpha[which.max(e)] == .05) })
ok("GMM: 16 configurations, at most 1.3%", { e <- rd("gmm_equivalence.csv"); c(nrow(e) == 16, r(max(abs(e$rel_patp_vs_gmm_pct)), 1.3, 1)) })
ok("near alpha = 1/2: within 6% of the closed form",
   { b <- rd("band_check.csv"); b <- b[abs(b$alpha - .5) > .015 & abs(b$alpha - .5) < .035, ]; abs(b$mse / b$g2_closed - 1) < .06 })

p <- rd("real_data_robust.csv"); P <- p[match(c("FTSE zeros_kept", "FTSE zeros_excluded", "TWUSD zeros_kept", "CADUSD zeros_kept", "CADUSD zeros_excluded"), paste(p$key, p$arm)), ]
ok("return series: reductions 10% to 54%, 10/28/39% without zeros", c(r(100 * (1 - range(P$patp)), c(54, 10), 0), r(100 * (1 - P$patp[c(2, 3, 5)]), c(10, 28, 39), 0)))
ok("all but the median below 1", P[, c("trimmed", "huber", "tl_mean", "flom", "patp")] < 1)
ok("CAD/USD without zeros: PATP and Huber 0.614", c(r(P$patp[5], .614, 3), r(P$huber[5], .614, 3)))
ok("block bootstrap differences", r(P$block_patp - P$block_huber, c(-.05, .02, -.03, -.13, -.02), 2))
ok("symmetry check between -1.37 and -0.11", r(range(P$sym_z), c(-1.37, -.11), 2))
ok("atom of CAD/USD within 0.002 scale units of the centre", abs(P$atom_z[4] - P$centre_z[4]) < .002)

h <- rd("real_data_split.csv"); h$id <- paste(h$key, h$arm, h$split)
D <- tapply(h$diff, h$id, mean); E <- sqrt(tapply(h$se^2, h$id, sum)) / 2; o <- names(D) != "CADUSD zeros_kept interleaved"
ok("held-out: ten rows, all below 1", c(length(D) == 10, tapply(h$patp, h$id, mean) < 1))
ok("held-out: nine differences in [-0.018, 0.055]; beyond 2 s.e. four favour Huber, one PATP",
   c(sum(o) == 9, r(range(D[o]), c(-.018, .055), 3), sum(D[o] > 2 * E[o]) == 4, sum(D[o] < -2 * E[o]) == 1))

b <- rd("asymmetry_bias.csv"); x <- b[b$skewness == 1, ]
ok("asymmetry: 0.025-0.062 at skewness 1, N0 260 to 1550", c(r(range(abs(x$bias_sigma)), c(.025, .062), 3), abs(range(x$N0) - c(260, 1550)) <= 10))
ok("asymmetry: about 0.002 at skewness 0.25", max(abs(b$bias_sigma[b$skewness == .25])) < .0025)

if (bad) stop(bad, " statement(s) in the text do not match results/")
cat("all statements match\n")
