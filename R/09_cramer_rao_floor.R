#!/usr/bin/env Rscript
# 09_cramer_rao_floor.R
# How much efficiency is there to gain at all?
#
# For a symmetric law with variance c_2 and location Fisher information I, no
# regular estimator of location -- PATP, median, Huber, any dictionary of any
# width -- has asymptotic variance below 1/(N*I). In g-units (variance relative
# to the sample mean) the floor is g_floor = 1/(c_2*I).
#
# Part A (panel): the S=2 optimum min_alpha g_2(alpha) against g_floor on the
#   canonical laws of §6.1, and the residual headroom 1 - g_floor/g_2min.
# Part B (GG family): the GG(p) location score is a single signed-power column,
#   s(x) ∝ sign(x)|x|^{p-1}. The S=2 rung p_2(alpha) = 1/2 + alpha/2 + alpha^2
#   sweeps [1/2, 2] on alpha in [0, 1], so whenever p-1 lies in that interval
#   (p in [3/2, 3]) the basis contains the efficient score and g_2 equals the
#   floor at the alpha solving p_2(alpha) = p-1. Outside it the floor is not
#   reached. The script stops if either half of that statement fails.
# Cross-check: Ku-HL-PATP/Ku-Confluent-Conditioning/audit/numeric_check.py N4
#   (50-digit mpmath, S<=3), whose S=2 entries this reproduces in double precision.

suppressPackageStartupMessages({ library(dplyr) })

.this_dir <- if (file.exists("01_theoretical_g2.R")) "." else "R"
source(file.path(.this_dir, "01_theoretical_g2.R"))   # p_i, g2_alpha, nu_q_*

# c_2 * I for each law, in the parametrisation 01_theoretical_g2.R uses
#   Laplace(0,1): c_2 = 2, I = 1
#   GG(beta) at unit variance: c_2*I = beta^2 Γ(2-1/beta) Γ(3/beta) / Γ(1/beta)^2
#   t(nu) at unit variance:    c_2*I = nu(nu+1) / ((nu+3)(nu-2))
c2I_gg <- function(beta) beta^2 * gamma(2 - 1/beta) * gamma(3/beta) / gamma(1/beta)^2
c2I_t  <- function(nu) nu * (nu + 1) / ((nu + 3) * (nu - 2))

# minimise g_2 on each side of the pole alpha = 1/2, endpoints included
g2_min <- function(c_2, nu_fn) {
  f <- function(a) g2_alpha(a, c_2, nu_fn, function(q) 0)
  eps <- 1e-3
  cand <- c(0, 1,
            optimize(f, c(0, 0.5 - eps), tol = 1e-12)$minimum,
            optimize(f, c(0.5 + eps, 1), tol = 1e-12)$minimum)
  v <- sapply(cand, f)
  list(alpha = cand[which.min(v)], g2 = min(v))
}

# ---------------------------------------------------------------- Part A
panel <- list(
  list(law = "Laplace",      c_2 = 2, c2I = 2,           nu = nu_q_laplace),
  list(law = "GG(1.5)",      c_2 = 1, c2I = c2I_gg(1.5), nu = function(q) nu_q_gg(q, 1.5)),
  list(law = "GG(4)",        c_2 = 1, c2I = c2I_gg(4),   nu = function(q) nu_q_gg(q, 4)),
  list(law = "Student-t(6)", c_2 = 1, c2I = c2I_t(6),    nu = function(q) nu_q_t(q, 6))
)
partA <- bind_rows(lapply(panel, function(d) {
  m <- g2_min(d$c_2, d$nu)
  floor <- 1 / d$c2I
  data.frame(law = d$law, c2_times_I = d$c2I, g_floor = floor,
             alpha_star = m$alpha, g2_min = m$g2,
             headroom_pct = 100 * (1 - floor / m$g2))
}))

# ---------------------------------------------------------------- Part B
alpha_match <- function(p) (-0.5 + sqrt(0.25 - 4 * (1.5 - p))) / 2   # p_2(alpha) = p - 1
p_in  <- c(1.5, 1.75, 2.25, 2.5, 2.75, 3.0)    # p = 2 is Gaussian: alpha = 1/2, g = 1 trivially
p_out <- c(1.25, 3.5, 4.0)
partB <- bind_rows(lapply(c(p_in, p_out), function(p) {
  nu <- function(q) nu_q_gg(q, p)
  floor <- 1 / c2I_gg(p)
  am <- if (p >= 1.5 && p <= 3) alpha_match(p) else NA_real_
  g_at <- if (is.na(am)) NA_real_ else g2_alpha(am, 1, nu, function(q) 0)
  m <- g2_min(1, nu)
  data.frame(gg_shape = p, score_exponent = p - 1,
             in_rung2_range = p >= 1.5 && p <= 3,
             alpha_match = am, g_floor = floor,
             g2_at_alpha_match = g_at, g2_min = m$g2,
             gap_min_minus_floor = m$g2 - floor)
}))

# ---------------------------------------------------------------- checks
inr <- partB$in_rung2_range
if (any(abs(partB$g2_at_alpha_match[inr] - partB$g_floor[inr]) > 1e-10))
  stop("S=2 PATP does not attain the Cramer-Rao floor inside p in [3/2, 3]")
if (any(partB$gap_min_minus_floor[!inr] < 1e-6))
  stop("S=2 PATP reaches the floor outside p in [3/2, 3] -- the range claim is wrong")
if (any(partA$g2_min < partA$g_floor - 1e-10))
  stop("g_2 below the Cramer-Rao floor -- formula or moment error")
cat("Checks PASS: floor attained exactly for p in [3/2,3]; not reached at p =",
    paste(p_out, collapse = ", "), "\n")

cat("\n=== Part A: residual headroom on the §6.1 panel (S = 2) ===\n")
print(transform(partA, g_floor = round(g_floor, 6), alpha_star = round(alpha_star, 4),
                g2_min = round(g2_min, 6), headroom_pct = round(headroom_pct, 3)),
      row.names = FALSE)
cat("\n=== Part B: GG(p) -- S = 2 attains the floor iff p in [3/2, 3] ===\n")
print(transform(partB, alpha_match = round(alpha_match, 5),
                gap_min_minus_floor = signif(gap_min_minus_floor, 3)), row.names = FALSE)

dir.create("results", showWarnings = FALSE)
write.csv(partA, "results/cramer_rao_floor_panel.csv", row.names = FALSE)
write.csv(partB, "results/cramer_rao_floor_gg.csv", row.names = FALSE)
cat("\nSaved results/cramer_rao_floor_panel.csv, results/cramer_rao_floor_gg.csv\n")
