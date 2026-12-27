#!/usr/bin/env Rscript
# 14_latex_tables.R
# LaTeX tables of the paper, written from the stored CSV files so that no number
# is typed by hand. Usage: Rscript 14_latex_tables.R      (seconds)
.this_dir <- if (file.exists("05_full_patp_estimator.R")) "." else "R"
rd  <- function(f) read.csv(file.path(.this_dir, "results", f), check.names = FALSE)
out <- function(f, x) writeLines(x, file.path(.this_dir, "..", "tables", f))
f3  <- function(x) sprintf("%.3f", x)
law <- c(`GG(4)` = "$\\mathrm{GG}(4)$", Gaussian = "Gaussian", `GG(1.5)` = "$\\mathrm{GG}(1.5)$",
         `Student-t(6)` = "Student-$t(6)$", `Cont. normal` = "Cont.\\ normal", Laplace = "Laplace",
         `Student-t(3)` = "Student-$t(3)$")

a <- rd("robust_asymptotic.csv"); e <- c("median", "trimmed", "huber", "tl_mean", "flom", "patp")
rows <- vapply(names(law), function(l) { r <- a[a$law == l, ]; v <- unlist(r[e]); s <- f3(v)
  s[round(v, 3) == min(round(v, 3))] <- paste0("\\textbf{", s[round(v, 3) == min(round(v, 3))], "}")
  paste(c(law[l], if (is.finite(r$exkurt)) sprintf("$%.2f$", r$exkurt) else "$\\infty$", s,
          if (l == "Gaussian") "--" else sprintf("%.2f", r$alpha_star), f3(r$floor)), collapse = " & ") }, "")
out("tab_asymptotic.tex", paste0(rows, " \\\\"))

m <- rd("robust_monte_carlo.csv"); Ns <- sort(unique(m$N))
lab <- c(median = "median", huber = "Huber", flom = "FLOM, $p=\\tfrac12$",
         patp_oracle = "PATP, $\\alpha^{*}$ known", patp_adaptive = "PATP, $\\hat\\alpha$ from the sample")
rows <- unlist(lapply(names(law), function(l) { d <- m[m$law == l, ]; d <- d[order(d$N), ]
  r <- vapply(names(lab), function(k) paste(c(if (k == "median") law[l] else "", lab[k], f3(d[[k]])),
                                            collapse = " & "), "")
  dif <- paste(c("", "\\quad $\\hat\\alpha$ minus Huber (s.e.)",
                 sprintf("$%+.3f$ (%.3f)", d$adaptive_minus_huber, d$se_diff)), collapse = " & ")
  c(paste0(c(r, dif), " \\\\"), "\\hline") }))
out("tab_montecarlo.tex", head(rows, -1))

r <- rd("real_data_robust.csv")
nm <- c("FTSE/zeros_kept" = "FTSE", "FTSE/zeros_excluded" = "FTSE, zeros removed", "TWUSD/zeros_kept" = "Dollar index",
        "CADUSD/zeros_kept" = "CAD/USD", "CADUSD/zeros_excluded" = "CAD/USD, zeros removed")
key <- paste(r$key, r$arm, sep = "/"); r <- r[match(names(nm), key), ]
out("tab_realdata.tex", paste0(nm, " & $", trimws(format(r$n, big.mark = "{,}")), "$ & ", sprintf("%.2f", r$alpha), " & ",
  f3(r$median), " & ", f3(r$trimmed), " & ", f3(r$huber), " & ", f3(r$flom), " & ", f3(r$patp), " & $",
  sprintf("%+.3f", r$patp_minus_huber), "$ (", f3(r$se_diff), ") \\\\"))

s <- rd("real_data_split.csv"); k <- paste(s$key, s$arm, sep = "/")
cell <- function(n, ty) { d <- s[k == n & s$split == ty, ]; d <- d[order(d$half), ]
  paste(sprintf("%.2f, %.2f", d$alpha[1], d$alpha[2]), f3(mean(d$patp)), f3(mean(d$huber)),
        sprintf("$%+.3f$ (%.3f)", mean(d$diff), sqrt(sum(d$se^2)) / 2), sep = " & ") }
out("tab_split.tex", vapply(names(nm), function(n) paste0(nm[n], " & ", cell(n, "interleaved"), " & ",
                                                          cell(n, "time"), " \\\\"), ""))
b <- rd("asymmetry_bias.csv")
out("tab_asymmetry.tex", vapply(sort(unique(b$skewness)), function(g) { d <- b[b$skewness == g, ]
  d <- d[order(d$alpha), ]; paste0(sprintf("$%.2f$", g), " & ", paste(sprintf("$%.4f$ ($%s$)", abs(d$bias_sigma),
    trimws(format(signif(d$N0, 2), big.mark = "{,}", scientific = FALSE))), collapse = " & "), " \\\\") }, ""))
for (f in c("tab_asymptotic", "tab_montecarlo", "tab_realdata", "tab_split", "tab_asymmetry")) {
  cat("\n%", f, "\n"); cat(readLines(file.path(.this_dir, "../tables", paste0(f, ".tex"))), sep = "\n") }
