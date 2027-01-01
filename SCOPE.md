# Scope of the Lean formalization

This file says which statements of the manuscript the Lean library `PATP`
certifies, how each Lean declaration differs from the printed statement, and
what is left outside the formal layer. It is meant to be read before relying
on the Lean files as evidence for any claim of the paper.

- **Manuscript:** S. Zabolotnii, *Parametrically Adaptive Transition
  Polynomial: a Signed-Parity Continuous-α Extension of Kunchenko Stochastic
  Polynomials*, arXiv:2605.14610. Numbers of equations, sections and
  statements below refer to **arXiv v5** (19 June 2026). The manuscript's own
  summary of the formal layer is Table 2 in Appendix A.2.
- **Library:** `Lean/PATP.lean` (umbrella) and
  `Lean/PATP/{Param, Basis, ExponentSeparation, Degeneracy, Entropy,
  G2Algebra}.lean`; Lean `v4.26.0`, Mathlib `v4.26.0`.
- **Status (2026-11-30, re-checked 2026-12-01):** `lake build` (the library is
  the default target) succeeds with no warnings and no `sorry`; CI
  (`.github/workflows/lean.yml`) repeats the build with `--wfail`, the source
  scan and the axiom audit on every push. The sources contain no `axiom`, `sorry`, `admit`, `native_decide`,
  `unsafe` or `implemented_by`. A transitive-axiom audit of all 25 theorems
  (`Lean/AxiomAudit.lean`, output in `Lean/AXIOMS.txt`) reports only
  `propext`, `Classical.choice` and `Quot.sound` for every one of them.

- **Revised manuscript (December 2026, supplement 1.0.0):** the Lean files are the same. The new
  Propositions 4.2 to 4.6, 5.1 and 5.2 and Lemma A.1 are **not** formalized. Two points below refer to
  arXiv v5 only: the statement "g₂(α) → 1 as α → 1/2" is wrong and has been replaced by the correct
  limit (Proposition 4.3), and the mismatches of §4 are corrected.

**In one sentence:** the library checks the algebraic core of the PATP
definition (the exponent map, the signed-parity basis and its limiting cases,
the exponent-separation identity, the pointwise degeneracy at α = 1/2, the
last algebraic step of the closed form for g₂(α), and the algebra of the
entropy coefficient). It does **not** formalize any statement about
expectations, matrices or probability measures. Of the four numbered
statements of the manuscript, only Theorem 3.2 is covered, and only in part.

## 1. Statements of the manuscript and their coverage

| Manuscript (arXiv v5) | Statement | Covered |
|---|---|---|
| Eq. (29), Eq. (27), §3.2 | quadratic exponent map `p_i(α)` and its values `1/i, 1, i` at `α = 0, 1/2, 1` | yes, for the closed form (29) taken as the definition |
| Eq. (26), §3.3 | signed-parity basis `sign(ξ)|ξ|^{p_i(α)}`, its three limiting cases, oddness | yes, for `i ≥ 2` |
| Theorem 3.2 (exponent separation) | roots `1/2` and `−1/(ij−1)` of `p_i = p_j`; `1/2` is the only collision on `[0,1]` | the factorization identity and that both values are roots; **not** the "only collision" part |
| Degeneracy at α = 1/2 (§3.4, Eq. (54)) | basis collapse at the midpoint; `Δ_S(1/2) = 0`, rank 1, reduction to OLS | the pointwise collapse of the basis functions only |
| Eq. (50) → Eq. (51), §4.2 | closed form of `g₂(α)` | the last algebraic step only |
| Eqs. (23)–(24), §2.5, table of `k` | entropy coefficient, its positivity and scale invariance, canonical values | algebra only, with the entropies taken as given closed forms |
| Proposition 3.1, Theorem 3.3, Theorem 4.1 | linear independence of the basis, positive definiteness of `F_S(α)`, moment and regularity conditions for `g₂(α)` | **no** (§3 below) |

Table 2 of the manuscript lists five modules and omits `PATP.Entropy`; the
library has six (see §4).

## 2. Lean declarations and how they differ from the manuscript

All declarations are in namespace `PATP`, over `ℝ`; indices are `i j : ℕ`.

| Lean declaration | Manuscript | Difference from the manuscript |
|---|---|---|
| `piAlpha` (definition) | Eq. (29) | The closed form is the **definition**; the Lagrange derivation (Eq. (28)) and the uniqueness of the quadratic interpolant are not formalized. Defined for every `i : ℕ`; at `i = 1` it is identically `1`, which matches `φ₁ ≡ ξ` but is not stated. |
| `piAlpha_at_zero` | Eq. (27), `p_i(0) = 1/i` | No hypothesis on `i` (at `i = 0` both sides are `0` under Lean's `1/0 = 0`); the manuscript has `i ≥ 2`. |
| `piAlpha_at_half`, `piAlpha_at_one` | Eq. (27), `p_i(1/2) = 1`, `p_i(1) = i` | Hypothesis `i ≠ 0`; the manuscript has `i ≥ 2`. |
| `patpBasis` (definition) | Eq. (26), `i ≥ 2` | `Real.sign ξ * |ξ| ^ piAlpha i α` with a real power. `φ₁ ≡ ξ` is not defined in Lean. `α` ranges over all of `ℝ`, not `[0,1]`. |
| `sign_mul_abs_eq_self` | — | Helper, `sign(ξ)|ξ| = ξ`; not a manuscript statement. |
| `patpBasis_at_zero`, `patpBasis_at_half`, `patpBasis_at_one` | §3.3, the three limiting cases | Pointwise identities for every real `ξ`. `at_one` gives `sign(ξ)|ξ|^i` as a real power; the remark that this equals `ξ^i` for odd `i` (and differs for even `i`) is not formalized. |
| `patpBasis_odd` | oddness of the signed-parity basis (§3.1) | For all `i`, `α`, `ξ`. The consequences drawn from it in the manuscript (non-trivial `F_ij` under asymmetry, the even derivative used in `b₂`) are not formalized. |
| `patpBasis_at_zero_input` | — | `φ_i(0; α) = 0` under `0 < p_i(α)`; no manuscript statement. The hypothesis is stronger than needed, since `sign 0 = 0`. |
| `exponentCollisionFactor` (definition) | the factor `1 + (ij−3)α − (2ij−2)α²` in the proof of Theorem 3.2 | — |
| `piAlpha_sub_eq_factor` | Theorem 3.2, first display of the proof | Same identity, hypotheses `i ≠ 0`, `j ≠ 0`; `i ≠ j` is not required. |
| `exponentCollisionFactor_at_half`, `piAlpha_sub_at_half_eq_zero` | Theorem 3.2, root `α = 1/2` | The factor vanishes at `1/2` for all `i, j`; the exponent difference vanishes for nonzero `i, j`. |
| `exponentCollisionFactor_at_second_root` | Theorem 3.2, root `α = −1/(ij−1)` | Hypothesis `ij ≠ 1` (as a real number), where the manuscript derives `ij > 1` from `i ≠ j`. Shows only that this value **is** a root. The factorization `−(2ij−2)(α−1/2)(α+1/(ij−1))`, the absence of other roots, the negativity of the second root and the conclusion that `1/2` is the only collision point on `[0,1]` are not formalized. |
| `patpBasis_pair_eq_at_half`, `patpBasis_pair_sub_eq_zero_at_half`, `patpBasis_collinear_with_linear_at_half` | degeneracy at α = 1/2 (§3.4) | Pointwise coincidence of the basis functions with nonzero index at `1/2`. The matrix statements (`Δ_S(1/2) = 0`, Eq. (54), rank 1) and the reduction to OLS are not formalized; the collinearity lemma is a direct rewrite of the collapse. |
| `delta2`, `bFbNumerator`, `g2Formula` (definitions) | Eq. (46), numerator of Eq. (50), Eq. (51) | The moments `c₂, ν_{p−1}, ν_{p+1}, ν_{2p}, σ_p` and the exponent `p` are **free real variables**: they are not expectations, and `p` is not tied to `p₂(α)`. |
| `g2Formula_eq_from_bFb` | Eq. (50) → Eq. (51) | Proves `1 / (c₂ · (A/Δ)) = Δ / (c₂ · A)` with `A = bFbNumerator`, `Δ = delta2`, under `c₂ ≠ 0`, `A ≠ 0`, `Δ ≠ 0`. The representation `bᵀF₂⁻¹b = A/Δ` (first line of Eq. (50)) is **taken as the starting point**, not derived; `F₂` and `b` are not defined. The manuscript requires `Δ > 0` and finite moments (Theorem 4.1); Lean requires only that they are nonzero. The manuscript states this restriction in §4 ("Formal verification of boundary cases"). Non-vacuity: two `example`s at the end of `G2Algebra.lean` show that the hypotheses hold strictly (`c₂ > 0`, `A > 0`, `Δ > 0`) at the moments of the unit Laplace law with `p = piAlpha 2 1 = 2`, where the closed form gives `g₂(1) = 3/4`; the moment values are entered by hand. |
| `inv_c_mul_div_eq` | — | Helper, field identity; not a manuscript statement. |
| `entropicError`, `entropyCoefficient` (definitions) | Eqs. (23)–(24) | `H` and `σ` are free real numbers, not the entropy and standard deviation of a distribution; the entropy integral (Eq. (22)) is not formalized. |
| `entropyCoefficient_via_error` | Eq. (24), equality of the two forms | Hypothesis `σ ≠ 0`. |
| `entropyCoefficient_pos` | §2.5, positivity of `k` | Hypothesis `σ > 0`, any real `H`; the manuscript conditions on finite entropy and variance of a distribution. |
| `entropyCoefficient_scale_invariant` | §2.5, scale and shift invariance of `k` | Only scaling by `c > 0`, no shift. The transformation laws `H(cξ) = H(ξ) + ln c` and `σ(cξ) = cσ(ξ)` are **written into the arguments**, not proved. |
| `exp_half_log` | — | Helper, `exp(½ ln x) = √x` for `x > 0`. |
| `gaussianEntropy`, `uniformEntropy`, `laplaceEntropy` (definitions) | entropy values behind the table of `k` | Closed forms **postulated** as definitions (the module docstring says so); not derived from Eq. (22). |
| `entropyCoefficient_gaussian`, `entropyCoefficient_uniform` | table of `k`: Gaussian `2.0663`, uniform `1.7321` | Exact values `√(2πe)/2` and `√3` from the postulated entropies. The maximum-entropy upper bound `k ≤ √(2πe)/2` is not formalized. |
| `entropyCoefficient_laplace` | table of `k`: Laplace | Proves `k = e/√2 ≈ 1.9221`. See §4: the printed values differ. |

## 3. Outside the formal layer

- **Proposition 3.1 (linear independence) and Theorem 3.3 (positive
  definiteness of `F_S(α)` in `L₂(P)`).** Not formalized; the docstrings of
  `ExponentSeparation.lean` and `Degeneracy.lean` state that measure-theoretic
  linear independence, matrix rank and positive definiteness are left out, and
  Appendix A.2 says the formal layer does not claim existence of moments.
- **Theorem 4.1 (moment and regularity conditions for `g₂(α)`)** and the
  local-integrability note of Appendix A.1. Not formalized: expectations as
  integrals against a probability measure are, in the manuscript's words (§4),
  beyond the current Lean layer.
- **The computation of `F₂(α)`, `b(α)` and `bᵀF₂⁻¹b`** (Eqs. (43)–(50)). Not
  formalized; only the step from Eq. (50) to Eq. (51) is. §8 lists the
  formalization of the remaining `g₂(α)` algebra as further work.
- **Eq. (54) and the limit `g₂(α) → 1` as `α → 1/2`; Eq. (52); the no-gain
  condition Eq. (53); the asymptotic variance, Eqs. (38)–(39).** Not attempted.
- **The entropy integral, Eq. (22), and the maximum-entropy upper bound on
  `k`.** Not formalized; the docstring of `Entropy.lean` defers the integral to
  a future module, which does not exist. The Simpson, arcsine and Cauchy rows
  of the table of `k` are not attempted.
- **The choice of `α*`, the estimation algorithms (§5), the simulations and the
  real-data example (§6).** Outside Lean; these are reproduced by the R
  pipeline in `R/`.

## 4. Known mismatches between the printed text and the Lean files

Recorded here and to be corrected in the next version of the manuscript; the
Lean statements are unaffected.

- **Laplace entropy coefficient.** Lean proves `k = e/√2 ≈ 1.9221`. The table
  of `k` in §2.5 of arXiv v5 prints `1.9300`, the text after it says
  `k ≈ 1.93`. The docstring of `Lean/PATP/Entropy.lean` said `≈ 1.9230` up to
  commit f508270 and now says `≈ 1.9221`.
- **Number of modules.** Table 2 (Appendix A.2) lists five modules and omits
  `PATP.Entropy`, and §7 speaks of "five small modules"; the library imports
  six.

## 5. Reproduce

```bash
lake exe cache get            # optional: prebuilt Mathlib
lake build PATP
lake env lean Lean/AxiomAudit.lean
```

`lake build` with no target also builds `PATP`, the only library. The last
command should print the 25 lines recorded in `Lean/AXIOMS.txt`.

The January 2027 revision describes the same Lean modules in Table 8. The Student-t(5) result and the calibration experiments are outside the formalization.
