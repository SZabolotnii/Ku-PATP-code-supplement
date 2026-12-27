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
