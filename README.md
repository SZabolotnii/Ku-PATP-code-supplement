# PATP Code Supplement

This repository contains the reproducibility code for the paper:

**Parametrically Adaptive Transition Polynomials for Symmetric Errors: Efficiency, Singular Limits and Calibration** (S. Zabolotnii)

Version 1.1.1 accompanies the January 2027 revision. An earlier version of the paper is
arXiv:2605.14610 (v5); its text and numbering differ, see "Changes" below. The repository contains code,
stored results, figures, tables and Lean files. The manuscript itself is not included.

## Contents

| Path | Content |
|---|---|
| `R/05_full_patp_estimator.R` | the estimator (one-step solution of the estimating equation with estimated `F_2`, `b`) and the calibration |
| `R/01`, `02` | closed form of g_2(alpha); theoretical figures |
| `R/03`, `13`, `12` | Monte Carlo study; convergence to the closed form; behaviour near alpha = 1/2 |
| `R/06`, `08`, `09` | regression coefficients; equivalence with efficient GMM; Cramer-Rao bound |
| `R/10` | comparison with the median, trimmed mean, Huber estimator, TL-mean and FLOM for seven laws, N = 50 to 1000 |
| `R/07`, `07b`, `07c`, `11` | real return series: FTSE, trade-weighted US dollar, CAD/USD; unchanged quotes; held-out halves; block bootstrap |
| `R/15` | bias of the estimator under asymmetric errors |
| `R/14`, `04` | LaTeX tables (`tables/`); figures of the experiments (`figures/`) |
| `R/17` to `R/20` | independent calibration, restricted grid for t(3), logarithmic limit for t(5) and paired checks |
| [Numerical supplement](results.pdf) | all 35 designs, paired contrasts and both Student experiments |
| `R/21` | scalar signed-power estimator and full estimator on the same samples as the mean (Figure 6 of the paper, bias statement of Section 6.2) |
| `R/16_check_text_numbers.R` | compares the numbers quoted in the text of the paper with `R/results/` |
| `R/data/`, `R/fetch_fred.R` | FRED series `DTWEXBGS` and `DEXCAUS` (public domain) with a loader that checks SHA-256 |
| `certify/unimodality.py` | interval-arithmetic (Arb) certificate for the shape of g_2 for four laws, and the counterexample to unimodality; output in `unimodality.csv` |
| `Lean/` | Lean 4 formalization of elementary algebra; scope in `SCOPE.md` |

## Reproduce the results

R packages:

```r
install.packages(c("ggplot2", "dplyr", "tidyr", "gridExtra", "viridisLite"))
```

All results, from the repository root (about 10 minutes on a 16-core computer):

```bash
Rscript R/run_all.R
```

Every script runs in its own process with fixed seeds. Scripts 16 and 20 check the baseline and revision results. `runtime_summary.csv` contains timings and
differs from run to run. Scripts 10 to 13, 17, 18 and 21 use forked processes and need Linux or macOS.

The certificate (about 15 seconds):

```bash
pip install python-flint
python certify/unimodality.py
```

## Changes

**1.1.1 (January 2027).** Corrects Figure 6 (`fig8_proxy_vs_full.pdf`): the mean, the scalar and the full estimator now use the same samples, 20,000 per cell (`R/21_scalar_vs_full.R`). Before, the variance of the mean came from other samples with 1000 replications, which made the points deviate from the closed form by up to 13%. The bias check of Section 6.2 uses the same new results. All other results are unchanged.

**1.1.0 (January 2027).** Adds 140,000 independent training and evaluation pairs, 80,000 paired grid checks and 20,000 pairs for the logarithmic basis. See REPRODUCIBILITY.md for the experiment definitions. Scripts 10, 11 and 13 use eight workers when core detection fails. OpenAI Codex assisted with code, checks and documentation for this release.

**1.0.0 (December 2026).** New: scripts `07b`, `07c`, `08` to `16`, the
FRED data, the certificate and the tables. Corrected against arXiv v5: the limit of g_2 at alpha = 1/2 is
below 1 when the logarithmic discrepancy is nonzero (the rank-one value is 1); the entropy coefficients of the Laplace
and triangular laws; the convergence study now uses the same samples for the mean and the estimator. The
estimator itself is unchanged.

**0.1.0 (May 2026).** First public version, for the preprint.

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
All versions are archived at Zenodo under https://doi.org/10.5281/zenodo.25696466, which leads to the
latest one.

## License

Code and reproducibility scripts are released under the MIT License. Rendered figures and CSV summaries are included to support reproducibility of the manuscript.
