/-
Transitive-axiom audit of every public theorem in the `PATP` library.

This file is not imported by the library, so `lake build` does not run it.
After `lake build PATP`, run from the repository root:

    lake env lean Lean/AxiomAudit.lean

Each line must report only the standard axioms
`[propext, Classical.choice, Quot.sound]`; anything else (`sorryAx`, a custom
axiom, `Lean.ofReduceBool` from `native_decide`) is a finding. The recorded
output is in `Lean/AXIOMS.txt`. The list below covers all 25 `theorem`
declarations in `Lean/PATP/*.lean`, in file order.
-/
import PATP

-- Basis.lean
#print axioms PATP.sign_mul_abs_eq_self
#print axioms PATP.patpBasis_at_zero
#print axioms PATP.patpBasis_at_half
#print axioms PATP.patpBasis_at_one
#print axioms PATP.patpBasis_odd
#print axioms PATP.patpBasis_at_zero_input

-- G2Algebra.lean
#print axioms PATP.inv_c_mul_div_eq
#print axioms PATP.g2Formula_eq_from_bFb

-- Entropy.lean
#print axioms PATP.entropyCoefficient_via_error
#print axioms PATP.entropyCoefficient_pos
#print axioms PATP.entropyCoefficient_scale_invariant
#print axioms PATP.exp_half_log
#print axioms PATP.entropyCoefficient_gaussian
#print axioms PATP.entropyCoefficient_uniform
#print axioms PATP.entropyCoefficient_laplace

-- Degeneracy.lean
#print axioms PATP.patpBasis_pair_eq_at_half
#print axioms PATP.patpBasis_collinear_with_linear_at_half
#print axioms PATP.patpBasis_pair_sub_eq_zero_at_half

-- ExponentSeparation.lean
#print axioms PATP.piAlpha_sub_eq_factor
#print axioms PATP.piAlpha_sub_at_half_eq_zero
#print axioms PATP.exponentCollisionFactor_at_half
#print axioms PATP.exponentCollisionFactor_at_second_root

-- Param.lean
#print axioms PATP.piAlpha_at_zero
#print axioms PATP.piAlpha_at_half
#print axioms PATP.piAlpha_at_one
