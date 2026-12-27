#!/usr/bin/env Rscript
# 08_gmm_equivalence.R
# ---------------------------------------------------------------------------
# Numerical check of the GMM correspondence (Section 7.1 of the paper).
#
# Claim under test:
#   PATP (weighting F_S) IS the efficient optimally-weighted GMM estimator for
#   the moment set g_i(x;theta) = phi_i(x - theta; alpha), because
#     (A) the centered correlant matrix F_S equals the moment covariance
#         S_0 = Cov[phi_i, phi_j]  (= GMM's efficient-weight source), and
#         b equals the moment Jacobian  b_i = d/dtheta E[phi_i];
#     (B) hence Var[PATP] = (b' F_S^{-1} b)^{-1}/N = g_S(alpha)*Var[OLS]
#         coincides with the efficient two-step GMM variance.
#
# Two independent checks:
#   PART A (deterministic): F_2(sample) vs S_0 = cov(moment matrix), and
#           b vs the moment Jacobian -G. Should agree to ~machine/MC precision.
#   PART B (Monte Carlo): empirical Var[PATP full] vs Var[GMM two-step] vs the
#           closed form g_2(alpha)*Var[OLS], for symmetric canonical laws.
#
# Symmetric, finite-variance scope only (matches the paper; F_2 must exist).
# ---------------------------------------------------------------------------

suppressWarnings(suppressMessages({
  here <- tryCatch(dirname(sub("^--file=", "",
             grep("^--file=", commandArgs(FALSE), value = TRUE)[1])),
             error = function(e) ".")
  if (is.na(here) || here == "") here <- "R"
}))

# Paper's actual full F_2^{-1} b estimator + p_i + build_F2_b_hstar:
source(file.path(here, "05_full_patp_estimator.R"))

set.seed(2026)

# ---- closed-form g_2(alpha) (mirror of patp_core.R / R/01) ----------------
g2_closed <- function(alpha, c_2, nu_q) {
  if (abs(alpha - 0.5) < 0.005) return(1.0)
  p <- p_i(2, alpha)
  if (p - 1 <= -1) return(NA_real_)
  nu_pm1 <- nu_q(p - 1); nu_pp1 <- nu_q(p + 1); nu_2p <- nu_q(2 * p)
  # symmetric laws: sigma_p = 0
  F22 <- nu_2p
  num <- c_2 * F22 - nu_pp1^2
  den <- c_2 * (F22 - 2 * p * nu_pp1 * nu_pm1 + p^2 * c_2 * nu_pm1^2)
  if (abs(den) < 1e-12) return(NA_real_)
  num / den
}

# ---- canonical symmetric laws: RNG + closed-form absolute moments ---------
c_scale_gg <- function(beta) sqrt(gamma(1 / beta) / gamma(3 / beta))
laws <- list(
  Laplace = list(
    c2 = 2,
    rng = function(n) rexp(n) - rexp(n),                 # standard Laplace, var 2
    nu  = function(q) if (q <= -1) NA_real_ else gamma(q + 1)),
  `GG(1.5)` = list(
    c2 = 1,
    rng = function(n) { c <- c_scale_gg(1.5)
      c * rgamma(n, 1 / 1.5, 1)^(1 / 1.5) * sample(c(-1, 1), n, TRUE) },
    nu  = function(q) if (q <= -1) NA_real_ else
      c_scale_gg(1.5)^q * gamma((q + 1) / 1.5) / gamma(1 / 1.5)),
  `GG(4)` = list(
    c2 = 1,
    rng = function(n) { c <- c_scale_gg(4)
      c * rgamma(n, 1 / 4, 1)^(1 / 4) * sample(c(-1, 1), n, TRUE) },
    nu  = function(q) if (q <= -1) NA_real_ else
      c_scale_gg(4)^q * gamma((q + 1) / 4) / gamma(1 / 4)),
  `Student-t(6)` = list(
    c2 = 1,
    rng = function(n) rt(n, 6) * sqrt((6 - 2) / 6),      # standardized var 1
    nu  = function(q) { if (q <= -1 || q >= 6) return(NA_real_)
      s <- sqrt((6 - 2) / 6)
      s^q * 6^(q / 2) * gamma((q + 1) / 2) * gamma((6 - q) / 2) /
        (gamma(0.5) * gamma(6 / 2)) })
)

# ---- efficient two-step GMM for the SAME moment set -----------------------
# moment matrix M(mu) = [ xi , sign(xi)|xi|^p ] ; efficient W = cov(M)^{-1}.
gmm_twostep <- function(x, p, mu_init = mean(x)) {
  mom <- function(mu) { xi <- x - mu; cbind(xi, sign(xi) * abs(xi)^p) }
  M0  <- mom(mu_init)
  S   <- cov(M0)                                    # sample cov = F_2 (see PART A)
  W   <- tryCatch(solve(S), error = function(e) NULL)
  if (is.null(W) || !all(is.finite(W))) return(mean(x))
  Q   <- function(mu) { g <- colMeans(mom(mu)); as.numeric(t(g) %*% W %*% g) }
  s   <- sd(x)
  opt <- tryCatch(optimize(Q, c(mu_init - 5 * s, mu_init + 5 * s))$minimum,
                  error = function(e) mean(x))
  opt
}

alphas <- c(0.05, 0.30, 0.70, 0.95)

# ===========================================================================
# PART A — deterministic structural identity  F_2 == S_0 ,  b == -G
# ===========================================================================
cat("== PART A: structural identity (large single sample, N=2e5) ==\n")
cat(sprintf("%-14s %-6s %14s %14s %12s\n",
            "law", "alpha", "max|F2-cov|", "max|b-(-G)|", "cond(F2)"))
Na <- 2e5
partA_maxF <- 0; partA_maxb <- 0
for (nm in names(laws)) {
  x <- laws[[nm]]$rng(Na)
  for (a in alphas) {
    p   <- p_i(2, a)
    fbh <- build_F2_b_hstar(x, mean(x), p)
    # S_0 = sample covariance of the moment vector at mu = mean(x)
    xi  <- x - mean(x)
    Mx  <- cbind(xi, sign(xi) * abs(xi)^p)
    S0  <- cov(Mx) * (Na - 1) / Na            # population-normalized to match F_2
    # moment Jacobian G_i = mean d/dmu phi_i = ( -1 , -p*mean|xi|^{p-1} )
    G   <- c(-1, -p * mean(abs(xi)^(p - 1)))
    dF  <- max(abs(fbh$F2 - S0))
    db  <- max(abs(fbh$b - (-G)))
    partA_maxF <- max(partA_maxF, dF); partA_maxb <- max(partA_maxb, db)
    cat(sprintf("%-14s %-6.2f %14.2e %14.2e %12.2e\n",
                nm, a, dF, db, fbh$cond_F2))
  }
}

# ===========================================================================
# PART B — Monte Carlo variance equivalence  Var[PATP] == Var[GMM] == g2*VarOLS
# ===========================================================================
N <- 800L; M <- 2000L
cat(sprintf("\n== PART B: MC variance equivalence  (N=%d, M=%d) ==\n", N, M))
cat(sprintf("MC SE on a variance ratio ~ sqrt(2/M) = %.1f%%\n\n", 100 * sqrt(2 / M)))
hdr <- sprintf("%-14s %-6s %10s %10s %10s %9s %9s %9s %10s",
               "law", "alpha", "varOLS", "varPATP", "varGMM",
               "g2_patp", "g2_gmm", "g2_clsd", "|P-G|/G%")
cat(hdr, "\n")

rows <- list()
for (nm in names(laws)) {
  L <- laws[[nm]]
  for (a in alphas) {
    p <- p_i(2, a)
    est_ols <- est_patp <- est_gmm <- numeric(M)
    for (m in seq_len(M)) {
      x <- L$rng(N)
      est_ols[m]  <- mean(x)
      est_patp[m] <- patp_full_estimator(x, a)$estimate
      est_gmm[m]  <- gmm_twostep(x, p)
    }
    vO <- var(est_ols); vP <- var(est_patp); vG <- var(est_gmm)
    g2c <- g2_closed(a, L$c2, L$nu)
    rows[[length(rows) + 1]] <- data.frame(
      law = nm, alpha = a, N = N, M = M,
      var_ols = vO, var_patp = vP, var_gmm = vG,
      g2_patp_emp = vP / vO, g2_gmm_emp = vG / vO, g2_closed = g2c,
      rel_patp_vs_gmm_pct = 100 * abs(vP - vG) / vG)
    cat(sprintf("%-14s %-6.2f %10.2e %10.2e %10.2e %9.3f %9.3f %9.3f %10.2f\n",
                nm, a, vO, vP, vG, vP / vO, vG / vO, g2c,
                100 * abs(vP - vG) / vG))
  }
}
res <- do.call(rbind, rows)

out <- file.path(here, "results", "gmm_equivalence.csv")
dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
write.csv(res, out, row.names = FALSE)

cat(sprintf("\nmax |PATP-GMM|/GMM across all cells: %.2f%%\n",
            max(res$rel_patp_vs_gmm_pct)))
cat(sprintf("max |g2_gmm_emp - g2_closed|:        %.4f\n",
            max(abs(res$g2_gmm_emp - res$g2_closed))))
cat(sprintf("wrote %s\n", out))
cat("\nInterpretation: PART A ~0 confirms F_2 = Cov[phi] = GMM S_0 and b = -Jacobian;\n")
cat("PART B agreement (within MC SE) confirms Var[PATP]=Var[efficient GMM]=g2*VarOLS.\n")

# ---- regression gate: fail loudly if the identity/equivalence breaks ------
tol_A_F   <- 1e-8    # structural: F_2 vs Cov[phi]   (machine-precision expected)
tol_A_b   <- 1e-10   # structural: b vs -Jacobian    (exact expected)
tol_B_rel <- 5.0     # MC: |PATP-GMM|/GMM %          (MC SE ~3.2%, observed <=1.3%)
tol_B_g2  <- 0.05    # MC: |g2_gmm_emp - g2_closed|  (observed <=0.023)
fails <- c(
  if (partA_maxF > tol_A_F) sprintf("PART A F_2 vs cov: %.2e > %.0e", partA_maxF, tol_A_F),
  if (partA_maxb > tol_A_b) sprintf("PART A b vs -G: %.2e > %.0e", partA_maxb, tol_A_b),
  if (max(res$rel_patp_vs_gmm_pct) > tol_B_rel)
    sprintf("PART B PATP vs GMM: %.2f%% > %.1f%%", max(res$rel_patp_vs_gmm_pct), tol_B_rel),
  if (max(abs(res$g2_gmm_emp - res$g2_closed)) > tol_B_g2)
    sprintf("PART B g2_gmm vs closed: %.4f > %.2f",
            max(abs(res$g2_gmm_emp - res$g2_closed)), tol_B_g2))
if (length(fails)) {
  cat("\nGMM-EQUIVALENCE CHECK: FAIL\n  -", paste(fails, collapse = "\n  - "), "\n")
  quit(status = 1)
} else {
  cat("\nGMM-EQUIVALENCE CHECK: PASS (structural identity + variance equivalence)\n")
}
