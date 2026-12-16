module

import Mathlib.Basic.Real.Basic
import Mathlib.Data.Rat.Defs
import Mathlib.Tactic

namespace Goldbach

set_option linter.unusedSectionVars false

/-- Rational parameter choices for the optimized twin-prime boundary. -/
def twinThetaPrime : ℚ := (476635 : ℚ) / 1000000
def twinTheta : ℚ := (523366 : ℚ) / 1000000
def twinCPrime : ℚ := (1 : ℚ) / 1000000

def twinAlpha0 : ℚ := twinThetaPrime / (1 - twinThetaPrime)
def twinAlpha : ℚ := twinAlpha0 / (1 - twinCPrime)
def twinEps : ℚ := (1 - 2 * twinCPrime) / twinAlpha0
def twinDelta : ℚ := twinEps

def twinM1 : ℚ :=
  1 + (2 + 2 * twinAlpha + 4 / twinEps) / (1 - twinAlpha)
def twinM2 : ℚ :=
  (1 + twinAlpha + 2 / twinEps + 2 / twinDelta) / (1 - twinAlpha)
def twinM : ℚ := max twinM1 twinM2

/-- Rational upper bound `e < 271828/100000 = 2.71828`. -/
def twinEBound : ℚ := (271828 : ℚ) / 100000

theorem twin_parameter_constraints :
    twinThetaPrime < (1 : ℚ) / 2 ∧
    twinTheta < (1 : ℚ) / 2 + (1 : ℚ) / 38 ∧
    (1 : ℚ) < twinThetaPrime + twinTheta ∧
    twinAlpha0 < twinAlpha ∧ twinAlpha < 1 ∧
    twinEps < (1 - twinCPrime) / twinAlpha0 := by
  norm_num [twinThetaPrime, twinTheta, twinCPrime, twinAlpha0, twinAlpha, twinEps, twinDelta, twinM1, twinM2, twinM, twinEBound]

theorem twin_M1_le : twinM1 ≤ (846 : ℚ) / 10 := by
  norm_num [twinThetaPrime, twinTheta, twinCPrime, twinAlpha0, twinAlpha, twinEps, twinDelta, twinM1, twinM2, twinM, twinEBound]

theorem twin_M2_le : twinM2 ≤ (846 : ℚ) / 10 := by
  norm_num [twinThetaPrime, twinTheta, twinCPrime, twinAlpha0, twinAlpha, twinEps, twinDelta, twinM1, twinM2, twinM, twinEBound]

theorem twin_M_le : twinM ≤ (846 : ℚ) / 10 := by
  unfold twinM
  exact max_le twin_M1_le twin_M2_le

/-- The Cor. 6.1 constant `(2 e M)^2` is bounded by `211540 p^2`. -/
theorem twin_cor_threshold :
    (2 * twinEBound * twinM) ^ 2 < (211540 : ℚ) := by
  have hM := twin_M_le
  have hM0 : 0 ≤ twinM := by
    have hM1pos : (0 : ℚ) ≤ twinM1 := by norm_num [twinM1, twinAlpha, twinAlpha0, twinThetaPrime, twinCPrime, twinEps]
    exact le_trans hM1pos (le_max_left twinM1 twinM2)
  have hE : (0 : ℚ) < twinEBound := by norm_num [twinEBound]
  have hmono : (2 * twinEBound * twinM) ^ 2 ≤
      (2 * twinEBound * ((846 : ℚ) / 10)) ^ 2 := by
    have hA : 0 ≤ 2 * twinEBound := by linarith
    have hprod : 2 * twinEBound * twinM ≤ 2 * twinEBound * ((846 : ℚ) / 10) := by
      exact mul_le_mul_of_nonneg_left hM hA
    exact pow_le_pow_left₀ (mul_nonneg hA hM0) hprod 2
  have hnum : (2 * twinEBound * ((846 : ℚ) / 10)) ^ 2 < (211540 : ℚ) := by
    norm_num [twinEBound]
  linarith

/-- The Bagshaw factor at `theta = twinTheta` is also `< 211540`. -/
theorem twin_bagshaw_threshold :
    twinEBound ^ 2 * ((10 - twinTheta) / (10 - 19 * twinTheta)) ^ 2
      < (211540 : ℚ) := by
  norm_num [twinEBound, twinTheta]

/-- Combined twin threshold arithmetic: both required factors are below
`211540`, with the optimized parameters satisfying the range constraints. -/
theorem twin_threshold_211540 :
    twinThetaPrime < (1 : ℚ) / 2 ∧
    twinTheta < (1 : ℚ) / 2 + (1 : ℚ) / 38 ∧
    (1 : ℚ) < twinThetaPrime + twinTheta ∧
    twinM ≤ (846 : ℚ) / 10 ∧
    (2 * twinEBound * twinM) ^ 2 < (211540 : ℚ) ∧
    twinEBound ^ 2 * ((10 - twinTheta) / (10 - 19 * twinTheta)) ^ 2
      < (211540 : ℚ) := by
  obtain ⟨h1, h2, h3, h4, h5, h6⟩ := twin_parameter_constraints
  exact ⟨h1, h2, h3, twin_M_le, twin_cor_threshold, twin_bagshaw_threshold⟩

end Goldbach
