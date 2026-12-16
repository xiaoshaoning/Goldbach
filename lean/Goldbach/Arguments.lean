module

import Mathlib.Basic.Real.Basic
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Data.Nat.Prime.Basic
import Mathlib.Data.Rat.Defs
import Mathlib.Tactic

open scoped BigOperators
open Finset

namespace Goldbach

/-! # Conditional argument chains for the full paper

Analytic conditions (GRH, AC2, EH_Lambda, twisted EH_mu, Bagshaw,
Sawin--Shusterman, etc.) are left as hypotheses.  This file verifies the
deterministic steps connecting those conditions to positivity and the
existence of Goldbach/twin representations.
-/

/-- A binary Goldbach representation of `N`. -/
def GoldbachRep (N : ℕ) : Prop :=
  ∃ p q : ℕ, Nat.Prime p ∧ Nat.Prime q ∧ p + q = N

/-- A twin-prime pair with gap `h`. -/
def TwinRep (h : ℕ) : Prop :=
  ∃ p : ℕ, Nat.Prime p ∧ Nat.Prime (p + h)

/-- Final positivity step of the transfer inequalities:
if a main term `S(1-A)X` is positive and the error is at most half of it,
then `main + error > 0`. -/
theorem transfer_positivity {S A X E r : ℝ}
    (hS : 0 < S) (hA : A < 1) (hX : 0 < X)
    (hr : S * (1 - A) * X + E ≤ r)
    (hE : |E| ≤ S * (1 - A) * X / 2) :
    0 < r := by
  have h1A : 0 < 1 - A := by linarith
  have hmain : 0 < S * (1 - A) * X := by positivity
  have hneg : -(S * (1 - A) * X / 2) ≤ E := by
    have := neg_abs_le E
    linarith
  have hsum : 0 < S * (1 - A) * X + E := by linarith
  exact lt_of_lt_of_le hsum hr

/-- A positive weighted sum of nonnegative-supported weights forces a
Goldbach representation when nonzero weights are supported on Goldbach
representations. -/
theorem goldbach_of_positive_weighted_sum
    (s : Finset ℕ) (w : ℕ → ℝ) (N : ℕ)
    (hsum : 0 < s.sum w)
    (hsupp : ∀ n ∈ s, 0 < w n →
      ∃ p q : ℕ, Nat.Prime p ∧ Nat.Prime q ∧ p + q = N) :
    GoldbachRep N := by
  by_contra hno
  have hnonpos : ∀ n ∈ s, w n ≤ 0 := by
    intro n hn
    by_contra hle
    have hpos : 0 < w n := lt_of_not_ge hle
    exact hno (hsupp n hn hpos)
  have hle := Finset.sum_nonpos hnonpos
  linarith

/-- Combined deterministic Goldbach chain: transfer inequality plus error
bound gives a positive weighted sum, and support on prime sums gives an
actual Goldbach representation. -/
theorem goldbach_from_transfer
    (s : Finset ℕ) (w : ℕ → ℝ) (N : ℕ) (S A X E : ℝ)
    (hS : 0 < S) (hA : A < 1) (hX : 0 < X)
    (hr : S * (1 - A) * X + E ≤ s.sum w)
    (hE : |E| ≤ S * (1 - A) * X / 2)
    (hsupp : ∀ n ∈ s, 0 < w n →
      ∃ p q : ℕ, Nat.Prime p ∧ Nat.Prime q ∧ p + q = N) :
    GoldbachRep N := by
  have hpos : 0 < s.sum w :=
    transfer_positivity hS hA hX hr hE
  exact goldbach_of_positive_weighted_sum s w N hpos hsupp

/-- A positive weighted sum supported on twin pairs forces a twin pair. -/
theorem twin_of_positive_weighted_sum
    (s : Finset ℕ) (w : ℕ → ℝ) (h : ℕ)
    (hsum : 0 < s.sum w)
    (hsupp : ∀ n ∈ s, 0 < w n →
      ∃ p : ℕ, Nat.Prime p ∧ Nat.Prime (p + h)) :
    TwinRep h := by
  by_contra hno
  have hnonpos : ∀ n ∈ s, w n ≤ 0 := by
    intro n hn
    by_contra hle
    have hpos : 0 < w n := lt_of_not_ge hle
    exact hno (hsupp n hn hpos)
  have hle := Finset.sum_nonpos hnonpos
  linarith

/-- Combined deterministic twin chain. -/
theorem twin_from_transfer
    (s : Finset ℕ) (w : ℕ → ℝ) (h : ℕ) (S A X E : ℝ)
    (hS : 0 < S) (hA : A < 1) (hX : 0 < X)
    (hr : S * (1 - A) * X + E ≤ s.sum w)
    (hE : |E| ≤ S * (1 - A) * X / 2)
    (hsupp : ∀ n ∈ s, 0 < w n →
      ∃ p : ℕ, Nat.Prime p ∧ Nat.Prime (p + h)) :
    TwinRep h := by
  have hpos : 0 < s.sum w :=
    transfer_positivity hS hA hX hr hE
  exact twin_of_positive_weighted_sum s w h hpos hsupp

/-! ## QY fraction equality and determinant gcd split -/

theorem qy_fraction_parameterization {A B k k' : ℕ}
    (hA : 0 < A) (hB : 0 < B) (h : k' * A = k * B) :
    let g := Nat.gcd A B
    ∃ t : ℕ, k = t * (A / g) ∧ k' = t * (B / g) := by
  intro g
  have hgpos : 0 < g := Nat.gcd_pos_of_pos_left B hA
  have hAd : g * (A / g) = A := Nat.mul_div_cancel' (Nat.gcd_dvd_left A B)
  have hBd : g * (B / g) = B := Nat.mul_div_cancel' (Nat.gcd_dvd_right A B)
  let A1 := A / g
  let B1 := B / g
  have hA1pos : 0 < A1 := Nat.div_pos (Nat.le_of_dvd hA (Nat.gcd_dvd_left A B)) hgpos
  have hB1pos : 0 < B1 := Nat.div_pos (Nat.le_of_dvd hB (Nat.gcd_dvd_right A B)) hgpos
  have hcop : Nat.Coprime A1 B1 := by
    simpa [A1, B1] using Nat.coprime_div_gcd_div_gcd (m := A) (n := B) (by omega)
  have hcancel : k' * A1 = k * B1 := by
    have h1 : k' * (g * A1) = k * (g * B1) := by
      simpa [A1, B1, hAd, hBd] using h
    have h2 : g * (k' * A1) = g * (k * B1) := by
      calc
        g * (k' * A1) = k' * (g * A1) := by ring
        _ = k * (g * B1) := h1
        _ = g * (k * B1) := by ring
    exact Nat.eq_of_mul_eq_mul_left hgpos h2
  have hdvd : A1 ∣ k := by
    have hmul : A1 ∣ k * B1 := ⟨k', by simpa [Nat.mul_comm] using hcancel.symm⟩
    exact hcop.dvd_of_dvd_mul_right hmul
  rcases hdvd with ⟨t, ht⟩
  have hk : k = t * A1 := by simpa [Nat.mul_comm] using ht
  have hk' : k' = t * B1 := by
    have h3 : k' * A1 = t * B1 * A1 := by
      calc
        k' * A1 = k * B1 := hcancel
        _ = (t * A1) * B1 := by rw [hk]
        _ = t * B1 * A1 := by ring
    exact Nat.eq_of_mul_eq_mul_right hA1pos h3
  exact ⟨t, hk, hk'⟩

theorem determinant_gcd_split {k d m l h : ℕ}
    (hdet : k * m = d * l + h) :
    Nat.gcd k d ∣ h := by
  let g := Nat.gcd k d
  have h1 : g ∣ k * m := dvd_mul_of_dvd_left (Nat.gcd_dvd_left k d) m
  have h2 : g ∣ d * l := dvd_mul_of_dvd_left (Nat.gcd_dvd_right k d) l
  have h3 : g ∣ k * m - d * l := Nat.dvd_sub h1 h2
  have hsub : k * m - d * l = h := by omega
  simpa [g, hsub] using h3

/-! ## Exact-degree and major-arc rational arithmetic -/

theorem exact_degree_factor_112 :
    (4 * (1 + (9 : ℚ) / 19) / (1 - 2 * ((9 : ℚ) / 19))) = 112 := by
  norm_num

theorem major_arc_exponent_saving :
    ((1 : ℚ) / 2 + ((9 : ℚ) / 19) / 2 < 1) ∧
    (1 - ((1 : ℚ) / 2 + ((9 : ℚ) / 19) / 2) = (5 : ℚ) / 19) := by
  constructor <;> norm_num

/-! ## Residual field count arithmetic -/

def primeCount (a b : ℕ) : ℕ :=
  ((Finset.Icc a b).filter Nat.Prime).card

theorem residual_prime_counts :
    primeCount 75354 127276 = 4497 ∧
    primeCount 277 353 = 13 ∧
    primeCount 43 47 = 2 ∧
    primeCount 17 17 = 1 ∧
    primeCount 7 7 = 1 ∧
    primeCount 5 5 = 1 := by
  native_decide

theorem residual_total_4515 :
    primeCount 75354 127276 + primeCount 277 353 +
    primeCount 43 47 + primeCount 17 17 +
    primeCount 7 7 + primeCount 5 5 = 4515 := by
  rw [residual_prime_counts.1, residual_prime_counts.2.1,
      residual_prime_counts.2.2.1, residual_prime_counts.2.2.2.1,
      residual_prime_counts.2.2.2.2.1, residual_prime_counts.2.2.2.2.2]

end Goldbach
