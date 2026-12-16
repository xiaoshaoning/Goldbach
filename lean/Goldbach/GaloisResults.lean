module

import Mathlib.Basic.Real.Basic
import Mathlib.Data.Rat.Defs
import Mathlib.Algebra.Group.Basic
import Mathlib.Tactic

namespace Goldbach

/-! # Deterministic consequences of the Galois/cohomology investigation

The analytic components (Deligne purity, Frobenius weights, Bagshaw's
averaged energy) are conditions.  This file verifies the group-theoretic
and rational-arithmetic consequences recorded in
`GALOIS_GROUP_ACTION_INVESTIGATION.md` and `FF_GALOIS_IMPROVEMENTS.md`.
-/

/-- In a commutative group every conjugacy class is a singleton.  Applied to
cyclotomic quotients `Gal(Q(zeta_q)/Q) ≅ (Z/qZ)^×`, this shows that Galois
conjugation cannot average the `max_a` condition. -/
theorem conjugacy_trivial_of_commGroup {G : Type*} [CommGroup G] {a b : G}
    (h : ∃ c : G, b = c * a * c⁻¹) : b = a := by
  rcases h with ⟨c, rfl⟩
  simp [mul_comm]

/-- The worst-case normalized degree data in the exact-degree SS22 bound:
`theta' = 9/19`, `delta = 1/38`, `D = n - e = 10/19 n`,
`s = 1/2 n` (long-divisor cutoff), and `d_v = D - s = 1/38 n`. -/
theorem worst_case_degree_sum :
    (10 : ℚ) / 19 + 1 + 3 * ((9 : ℚ) / 19) = 56 / 19 := by
  norm_num

/-- The exact-degree factor at the worst-case point is
`(56/19) / (1/38) = 112`. -/
theorem worst_case_R_actual :
    ((56 : ℚ) / 19) / ((1 : ℚ) / 38) = 112 := by
  norm_num

/-- The two individual discriminant-radical degree bounds at the worst point:
`E1 <= d_v + 2e = 37/38 n` and `E2 <= 1 + s + e = 75/38 n`. -/
theorem worst_case_E_bounds :
    (1 : ℚ) / 38 + 2 * ((9 : ℚ) / 19) = 37 / 38 ∧
    1 + (1 : ℚ) / 2 + ((9 : ℚ) / 19) = 75 / 38 := by
  constructor <;> norm_num

/-- To reach the threshold `q > 75353 p^2` from the E=3 SS22 condition one
needs (as a sufficient rational bound) `e * R < 100.98`.  This is below
`101`; the margin is genuine. -/
theorem threshold_ratio_below_101 :
    ((10098 : ℚ) / 100) < 101 := by
  norm_num

/-- A rational upper bound `e < 27183/10000 = 2.7183` and `R < 5049/50 =
100.98` yields `(e R)^2 < 75353`. -/
theorem rational_threshold_75353 :
    (((27183 : ℚ) / 10000) * ((5049 : ℚ) / 50)) ^ 2 < 75353 := by
  norm_num

/-- `R = 101` is already too large for the sufficient rational bound
`e < 2.7183`: `(2.7183 * 101)^2 > 75353`. -/
theorem ratio_101_not_enough :
    75353 < (((27183 : ℚ) / 10000) * 101) ^ 2 := by
  norm_num

/-- If a common gcd factor of normalized degree `g` is removed from the sum
of discriminant-radical degrees, the new degree factor is
`(56/19 - g) / (1/38)`.  For this to be at most `5049/50 = 100.98`, one
needs `g >= 29/100 = 0.29` (i.e. a common factor of degree at least `29n/100`). -/
theorem gcd_saving_required :
    ((56 : ℚ) / 19 - (29 : ℚ) / 100) / ((1 : ℚ) / 38) = 5049 / 50 := by
  norm_num

/-- The required common-factor degree `29/100 n` is compatible with the
individual `E1` degree bound `37/38 n`, so the degree bound alone does not
forbid it. -/
theorem required_gcd_below_E1_bound :
    (29 : ℚ) / 100 ≤ (37 : ℚ) / 38 := by
  norm_num

/-- Conversely, a common factor of normalized degree `g` reduces the degree
sum linearly; the maximum possible saving from a factor of degree at most
`37/38 n` would bring the factor down to `75`, whereas a saving of `29/100 n`
gives `100.98`.  This records the arithmetic of the target range. -/
theorem gcd_saving_range :
    ((56 : ℚ) / 19 - (37 : ℚ) / 38) / ((1 : ℚ) / 38) = 75 := by
  norm_num

end Goldbach
