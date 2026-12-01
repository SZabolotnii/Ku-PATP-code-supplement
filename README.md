# PATP Code Supplement

This repository contains the reproducibility code for the paper:

**Parametrically Adaptive Transition Polynomial: a Signed-Parity Continuous-alpha Extension of Kunchenko Stochastic Polynomials**

The repository is intentionally separate from the manuscript repository. It contains only code, computed CSV summaries, rendered figures, and Lean formalization files that are suitable for public release.

## Contents

- `R/` - numerical pipeline for the theoretical curves, the Monte Carlo experiments, the large-N convergence validation, robust baselines, alpha ablations, runtime diagnostics, the regression-coefficient check, and the real-data application. The illustrations are restricted to symmetric error laws (Laplace, GG(1.5), GG(4), Student-t(6)), the regime in which the closed-form g_2(alpha) is exact.
  - `R/05_full_patp_estimator.R` - reference implementation of Algorithm 1 (full F_2^{-1} b normal-equation solver via one-step Newey linearisation); this is the headline estimator used throughout.
  - `R/03_monte_carlo.R` - Monte Carlo driver: the full estimator is primary; the scalar M-estimator proxy is reported alongside for comparison (fig8); a large-N convergence sweep (M=5000, N up to 4000) writes `convergence_g2.csv`.
  - `R/06_patp_regression.R` - confirms by Monte Carlo that the same g_2(alpha) factor governs the variance of regression coefficients (`regression_mc.csv`).
  - `R/07_real_data_application.R` - real-data location example on `EuStockMarkets` daily log-returns; selects alpha* by a bootstrap criterion (B=2000), reports the realised variance reduction (`real_data_application.csv`, `real_data_g2_curve.csv`), and saves the bootstrap draws used for the boxplots of fig9 (`real_data_bootstrap_estimators.csv`, `real_data_bootstrap_grid.csv`).
- `R/results/` - CSV outputs used by the manuscript figures and tables; includes `monte_carlo*.csv` (with `*_full` columns), `convergence_g2.csv`, `regression_mc.csv`, `real_data_*.csv`, and `real_data_bootstrap_*.csv`.
- `figures/` - rendered PDF figures `fig1`-`fig9`; `fig6_validation.pdf` shows the full estimator's empirical g_2 converging to the closed form as N grows, `fig8_proxy_vs_full.pdf` contrasts the full estimator with the scalar proxy against the theoretical curve, and `fig9_real_data_bootstrap.pdf` shows the bootstrap analysis of the real-data example (estimator comparison and the PATP estimate across the alpha grid).
- `Lean/` - Lean 4 formalization of the PATP exponent map, signed-parity basis facts, degeneracy at `alpha = 1/2`, entropy-coefficient algebra, and the compact algebraic step behind the `g_2(alpha)` formula. Its scope relative to the manuscript is in `SCOPE.md`; the axiom audit is `Lean/AxiomAudit.lean` with output `Lean/AXIOMS.txt`.
- `lakefile.lean`, `lean-toolchain` - Lean project configuration.

## Reproduce the R outputs

Install the R packages used by the scripts:

```r
install.packages(c("ggplot2", "dplyr", "tidyr", "gridExtra"))
```

Run the full numerical pipeline from the repository root:

```bash
Rscript R/run_all.R
```

The scripts regenerate:

- CSV summaries under `R/results/` (theoretical, Monte Carlo, convergence,
  robust baselines, alpha ablation, runtime, regression, and real-data)
- PDF figures `fig1`-`fig9` under `figures/`

Wall-clock on a single thread is a few minutes end-to-end; the dominant costs
are the convergence sweep in `03_monte_carlo.R` (5000 replicates up to N=4000)
and the bootstrap in `07_real_data_application.R`. Scripts `06` and `07` are
launched as separate `Rscript` processes by `run_all.R`, which then sources
`04_results_viz.R` last so that fig9 can consume the bootstrap CSVs written by
`07`.

## Check the Lean formalization

Install Lean via `elan`, then run:

```bash
lake exe cache get   # optional: prebuilt Mathlib
lake build
```

The project is pinned to `leanprover/lean4:v4.26.0` and mathlib `v4.26.0`.
The library `PATP` is the default Lake target, so a bare `lake build` compiles
all seven modules. The GitHub Actions workflow `.github/workflows/lean.yml`
runs `lake build --wfail` (any warning, including `sorry`, fails the job),
scans the sources for `sorry`, `admit`, `native_decide` and `axiom`, and checks
the axiom audit below against the recorded output.

To audit the axioms behind every public theorem, run after the build:

```bash
lake env lean Lean/AxiomAudit.lean
```

The recorded output is `Lean/AXIOMS.txt`: all 25 theorems depend only on
`propext`, `Classical.choice` and `Quot.sound`. Which manuscript statements the
Lean files cover, how each declaration differs from the printed statement, and
what is left outside the formal layer is set out in [`SCOPE.md`](SCOPE.md).

### Correspondence between the manuscript and the Lean files

Numbering follows arXiv:2605.14610 v5. The full table, with every difference
between a Lean hypothesis and the printed statement, is in
[`SCOPE.md`](SCOPE.md).

| Manuscript (arXiv v5) | Lean declarations | Covered |
|---|---|---|
| Eq. (29), Eq. (27), §3.2: exponent map `p_i(α)` and its values at `α = 0, 1/2, 1` | `Param.lean`: `piAlpha`, `piAlpha_at_zero`, `piAlpha_at_half`, `piAlpha_at_one` | yes, with the closed form (29) as the definition |
| Eq. (26), §3.3: signed-parity basis, limiting cases, oddness | `Basis.lean`: `patpBasis`, `patpBasis_at_zero`, `patpBasis_at_half`, `patpBasis_at_one`, `patpBasis_odd` | yes, pointwise |
| Theorem 3.2: exponent separation | `ExponentSeparation.lean`: `piAlpha_sub_eq_factor`, `exponentCollisionFactor_at_half`, `exponentCollisionFactor_at_second_root` | in part: the factorization and both roots, not uniqueness on `[0,1]` |
| §3.4, Eq. (54): degeneracy at `α = 1/2` | `Degeneracy.lean`: `patpBasis_pair_eq_at_half`, `patpBasis_pair_sub_eq_zero_at_half`, `patpBasis_collinear_with_linear_at_half` | pointwise collapse only; no matrix statement |
| Eq. (50) → Eq. (51), §4.2: closed form of `g₂(α)` | `G2Algebra.lean`: `g2Formula_eq_from_bFb`, plus a non-vacuity witness at the Laplace moments | the last algebraic step only; moments are free real variables |
| Eqs. (23)–(24), §2.5: entropy coefficient and its canonical values | `Entropy.lean`: `entropyCoefficient_*` | algebra only; entropies are postulated closed forms |
| Proposition 3.1, Theorem 3.3, Theorem 4.1 | — | not formalized |

## Use of AI tools

The R pipeline, the Lean files and the documentation in this repository were
written with the help of the AI coding assistant Claude Code (Anthropic).
Commits made with it carry a `Co-Authored-By: Claude …` trailer in the git
history. The author chose the statements to formalize, checked every Lean
statement against the manuscript (see `SCOPE.md`), ran the builds and the
axiom audit, and takes responsibility for all code and results.

## Citation

If this code is useful, cite the associated PATP manuscript and use the metadata in `CITATION.cff`.

## License

Code and reproducibility scripts are released under the MIT License. Rendered figures and CSV summaries are included to support reproducibility of the manuscript.
