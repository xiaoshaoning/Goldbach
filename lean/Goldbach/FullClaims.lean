module

import Mathlib.Basic.Real.Basic
import Mathlib.Data.Rat.Defs
import Mathlib.Tactic

namespace Goldbach

/-! # Additional deterministic claim checks for the full paper

These complement `Arguments.lean`, `GaloisResults.lean`, and
`CohomologyFrobenius.lean` by recording the rational-arithmetic implications
used in the exact-degree/gcd-overlap discussion.
-/

/-- At the worst point, the sum of the normalized discriminant-radical degree
bounds equals `56/19`, and dividing by `d_v=1/38` gives `R_actual=112`. -/
theorem worst_case_R_from_E_bounds :
    ((37 : ℚ) / 38 + (75 : ℚ) / 38) = 56 / 19 ∧
    (((37 : ℚ) / 38 + (75 : ℚ) / 38) / ((1 : ℚ) / 38)) = 112 := by
  constructor <;> norm_num

/-- To obtain `R <= 100.98 = 5049/50` after removing a common factor of
normalized degree `g`, one must have `g >= 29/100`. -/
theorem gcd_required_of_R_le_5049_50 {g : ℚ}
    (h : ((56 : ℚ) / 19 - g) / ((1 : ℚ) / 38) ≤ (5049 : ℚ) / 50) :
    (29 : ℚ) / 100 ≤ g := by
  have h1 : (56 : ℚ) / 19 - g ≤ ((5049 : ℚ) / 50) * ((1 : ℚ) / 38) := by
    have := (div_le_iff₀ (by norm_num : (0 : ℚ) < (1 : ℚ) / 38)).mp h
    simpa [mul_comm] using this
  norm_num at h1 ⊢
  linarith

/-- Conversely, removing exactly `g=29/100` gives the boundary value
`R = 5049/50 = 100.98`. -/
theorem gcd_29_100_gives_R_10098 :
    ((56 : ℚ) / 19 - (29 : ℚ) / 100) / ((1 : ℚ) / 38) = 5049 / 50 := by
  norm_num

/-- The individual `E1` bound does not rule out the required common factor. -/
theorem required_gcd_not_contradicted_by_E1 :
    (29 : ℚ) / 100 ≤ (37 : ℚ) / 38 := by
  norm_num

/-- With the rational upper bound `e < 2.7183`, reaching `(e R)^2 <= 75353`
forces `R < 101`; in fact `R = 101` is already too large. -/
theorem threshold_R101_too_large :
    75353 < (((27183 : ℚ) / 10000) * 101) ^ 2 := by
  norm_num

/-- A rational value `R = 5049/50 = 100.98` is sufficient for the rational
bound `(e R)^2 < 75353`. -/
theorem threshold_R_5049_50_sufficient :
    (((27183 : ℚ) / 10000) * ((5049 : ℚ) / 50)) ^ 2 < 75353 := by
  norm_num

/-- The limit case `R = 5049/50` is strictly below `101`. -/
theorem R_5049_50_lt_101 :
    ((5049 : ℚ) / 50) < 101 := by
  norm_num

end Goldbach
