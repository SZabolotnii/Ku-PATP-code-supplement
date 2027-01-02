# Reproducibility Notes

## Numerical experiments

Seeds are fixed in every script. Running

```bash
Rscript R/run_all.R
```

from the repository root regenerates the CSV files in `R/results/`, the figures and the LaTeX tables, and then
compares the numbers in the text of the paper with the results (`R/16_check_text_numbers.R`). Every script
runs in its own `Rscript` process. The only file that changes from run to run is `runtime_summary.csv`;
other files may differ in the last floating-point digit between platforms.

`python certify/unimodality.py` (package `python-flint`) recomputes the certificate for Propositions 4.5 and
4.6 and exits with an error if one claim fails.

## Formal checks

The Lean files are a compact formal supplement, not a full mechanization of the statistical theory. They cover structural algebraic facts used in the manuscript:

- the quadratic exponent map `p_i(alpha)`;
- the three special regimes `alpha = 0`, `alpha = 1/2`, and `alpha = 1`;
- signed-parity basis identities;
- degeneracy at `alpha = 1/2`;
- entropy-coefficient algebra;
- a compact algebraic step for the `g_2(alpha)` formula.

Run:

```bash
lake update
lake build
```

to verify the Lean project.

## January 2027 experiments

From the R directory run scripts 17 through 20 in order. From the root, run python3 supplement.py and pdflatex results.tex to rebuild the numerical supplement.

- R/17_calibration.R draws 4000 pairs per cell, training first and evaluation second, with L'Ecuyer-CMRG and seed 20270101 plus the one-based cell index. Laws vary fastest in the order GG(4), Gaussian, GG(1.5), Student-t(6), contaminated normal, Laplace, Student-t(3). Sizes are 50, 100, 200, 500 and 1000. The plug-in choice and the entire normalized coefficient use only the training sample. The update uses the test mean and centred test powers. No iteration or step cap is applied. On the first 20 pairs in every cell the selected coefficient is checked against a matrix solve. Population coefficients are independently checked for every cell.
- calibration_risk.csv gives bias, bias_se and mse in original units. relative and mcse refer to N times squared error divided by the population variance. oracle means known law and known optimal grid point. fixed estimates weights at that point. low and high use estimated weights at admissible endpoints. adaptive estimates both. Under Gaussian ties the fixed point is 0.05.
- calibration_pairs.csv gives fixed minus oracle (weights), adaptive minus fixed (selection) and adaptive minus each named comparator. MCSE is the sample standard deviation of paired loss differences divided by the square root of the replication count. For heavy tails these estimates can be unstable. No simultaneous inference is claimed.
- calibration_diagnostics.csv gives the median and 99th percentile of selected scaled condition numbers and the maximum over all candidates. fallback counts ill-conditioned candidates treated as the mean. hit is the fraction selecting the designated population point, including the arbitrary Gaussian tie convention.
- R/18_t3.R replays the original eight seeds per size with 2000 repetitions per seed. It checks the original normalized risks to their stored precision. In t3_control.csv outside is a fraction. Difference is restricted minus full.
- R/19_midpoint.R checks the Student-t(5) population values and compares the raw rank-one pair, logarithmic basis at scale one and fixed grid point 0.45. Each size uses seed 20270800 + N. In midpoint.csv the paired difference, repeated across rows for each size, is log minus grid. Conditioning uses the spectral condition number of the sample correlation matrix.
- R/20_check_revision.R checks the new contrasts and produces the body of Table 4. Scripts 14 and 16 generate the other results tables and check the baseline numerical summaries. Machine timings depend on the host.
- R/21_scalar_vs_full.R gives the data of Figure 6 and the bias statement of Section 6.2. In each of 32 independent cells (four laws, four values of alpha, N = 100 and 500) the mean, the scalar and the full estimator use the same 20000 samples, with seed 41000 + 100 * cell + block. Standard errors come from 200 bootstrap resamples. It replaces monte_carlo.csv as the source of Figure 6.
