module

import Mathlib.Basic.Real.Basic
import Mathlib.Data.Rat.Defs
import Mathlib.NumberTheory.ArithmeticFunction.Moebius
import Mathlib.Tactic

open scoped ArithmeticFunction.Moebius
open ArithmeticFunction

namespace Goldbach

/-! # Algebraic cohomology/Frobenius relations

These lemmas verify the deterministic algebra behind the twisted exterior
model `C_{Z,q}` and the prime-suspension operator:

* finite twisted Euler-product/crosscut identity;
* `T_p` shift eigenvalues under the twisted crosscut `m ↦ χ(m) m^{-s}`;
* the grading relation `D T_p = p T_p D` on q-series coefficients.

Analytic estimates (small model, purity, max_a, pair correlation) remain
conditions and are not proved here.
-/

/-- Finite twisted Euler-product identity:
`∏_{p|n} (1 - χ(p)) = Σ_{d|n} μ(d) χ(d)` for a multiplicative function `χ`. -/
theorem twisted_euler_product_finite {n : ℕ} (hn : n ≠ 0)
    (f : ArithmeticFunction ℚ) (hf : f.IsMultiplicative) :
    (Finset.prod n.primeFactors fun p => 1 - f p) =
      Finset.sum n.divisors fun d => (μ d : ℚ) * f d :=
  IsMultiplicative.prodPrimeFactors_one_sub f hf hn

/-- Squarefree prime suspension on q-series coefficients: it maps the basis
`[m]` to `[p*m]` only when `p` is not already present (equivalently `n` is
divisible by `p` but not by `p^2` in the exponent support). -/
def shift (p : ℕ) (f : ℕ → ℚ) : ℕ → ℚ :=
  fun n => if p ∣ n ∧ ¬ p * p ∣ n then f (n / p) else 0

/-- Crosscut weight `w`: multiplies coefficient at `m` by `w m`
(e.g. `w m = χ(m) m^{-s}`). -/
def crosscut (w : ℕ → ℚ) (f : ℕ → ℚ) : ℕ → ℚ :=
  fun n => w n * f n

/-- `D` is multiplication by the index `n` on q-series coefficients
(`D = q d/dq` on `q^n`). -/
def D (f : ℕ → ℚ) : ℕ → ℚ :=
  fun n => (n : ℚ) * f n

/-- Apply the squarefree prime suspension at an index divisible by `p` but
not by `p^2`. -/
lemma shift_apply_of {p : ℕ} {f : ℕ → ℚ} {n : ℕ}
    (h : p ∣ n ∧ ¬ p * p ∣ n) : shift p f n = f (n / p) := by
  unfold shift
  rw [if_pos h]

lemma shift_apply_not {p : ℕ} {f : ℕ → ℚ} {n : ℕ}
    (h : ¬ (p ∣ n ∧ ¬ p * p ∣ n)) : shift p f n = 0 := by
  unfold shift
  rw [if_neg h]

/-- Twisted eigenvalue relation: if `w(p*m) = a * w(m)`, then shifting by
`p` multiplies the twisted crosscut by `a` (for `w(m)=χ(m)m^{-s}`, `a` is
the local Frobenius eigenvalue `χ(p)p^{-s}`). -/
theorem crosscut_shift_eigen {p : ℕ} (_hp : 0 < p) (w : ℕ → ℚ) (a : ℚ)
    (hw : ∀ m : ℕ, w (p * m) = a * w m) (f : ℕ → ℚ) :
    crosscut w (shift p f) = fun n => a * shift p (crosscut w f) n := by
  funext n
  by_cases h : p ∣ n ∧ ¬ p * p ∣ n
  · change w n * shift p f n = a * shift p (crosscut w f) n
    rw [shift_apply_of h, shift_apply_of h]
    have h1 : p ∣ n := h.1
    have hn : p * (n / p) = n := Nat.mul_div_cancel' h1
    have hwn : w n = a * w (n / p) := by
      calc
        w n = w (p * (n / p)) := by rw [hn]
        _ = a * w (n / p) := hw (n / p)
    rw [hwn]
    unfold crosscut
    ring
  · change w n * shift p f n = a * shift p (crosscut w f) n
    rw [shift_apply_not h, shift_apply_not h]
    simp

/-- The grading relation `D T_p = p T_p D` on q-series coefficients. -/
theorem D_shift_comm {p : ℕ} (_hp : 0 < p) (f : ℕ → ℚ) :
    D (shift p f) = fun n => (p : ℚ) * shift p (D f) n := by
  funext n
  by_cases h : p ∣ n ∧ ¬ p * p ∣ n
  · change (n : ℚ) * shift p f n = (p : ℚ) * shift p (D f) n
    rw [shift_apply_of h, shift_apply_of h]
    change (n : ℚ) * f (n / p) =
      (p : ℚ) * (((n / p : ℕ) : ℚ) * f (n / p))
    have h1 : p ∣ n := h.1
    have hn : n = p * (n / p) := (Nat.mul_div_cancel' h1).symm
    have hcast : (n : ℚ) = (p : ℚ) * ((n / p : ℕ) : ℚ) := by
      exact_mod_cast hn
    rw [hcast]
    ring
  · change (n : ℚ) * shift p f n = (p : ℚ) * shift p (D f) n
    rw [shift_apply_not h, shift_apply_not h]
    simp

/-- In the exterior squarefree sector, prime suspension is nilpotent:
`T_p^2 = 0`. -/
theorem shift_twice_zero {p : ℕ} (_hp : 0 < p) (f : ℕ → ℚ) :
    shift p (shift p f) = fun _ => (0 : ℚ) := by
  funext n
  by_cases h : p ∣ n ∧ ¬ p * p ∣ n
  · rw [shift_apply_of h]
    have h2 : ¬ (p ∣ n / p ∧ ¬ p * p ∣ n / p) := by
      intro hinner
      apply h.2
      rcases hinner with ⟨hd, _⟩
      rcases hd with ⟨k, hk⟩
      have hn : n = p * (n / p) := (Nat.mul_div_cancel' h.1).symm
      refine ⟨k, ?_⟩
      rw [hn, hk]
      ring
    rw [shift_apply_not h2]
  · rw [shift_apply_not h]

end Goldbach
