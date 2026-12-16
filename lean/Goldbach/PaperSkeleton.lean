module

import Mathlib.Data.Rat.Defs
import Mathlib.Data.Nat.GCD.Basic
import Mathlib.Tactic

open scoped BigOperators
open Finset

namespace Goldbach

/-! ## Deterministic transfer positivity

The analytic transfer theorems produce an inequality of the shape
`r >= S * (1 - A) * X + E`, where `S > 0`, `0 <= A < 1`, `X > 0`,
and the error `E` is bounded by half the main term.  The following
lemma is the final deterministic step showing `r > 0`. -/

theorem positivity_of_transfer {S A X E r : ℝ}
    (hS : 0 < S) (hA : A < 1) (hX : 0 < X)
    (hr : S * (1 - A) * X + E ≤ r)
    (hE : |E| ≤ S * (1 - A) * X / 2) :
    0 < r := by
  have h1A : 0 < 1 - A := by linarith
  have hmain : 0 < S * (1 - A) * X := by positivity
  have hEge : -|E| ≤ E := neg_abs_le E
  have hEge' : -(S * (1 - A) * X / 2) ≤ E := by linarith
  have hhalf : 0 < S * (1 - A) * X / 2 := by linarith
  have hsum : 0 < S * (1 - A) * X + E := by linarith
  exact lt_of_lt_of_le hsum hr

/-! ## QY fraction equality parameterization

Exact fraction equality `(D+h)/k = (D'+h)/k'` becomes
`k' * A = k * B` with `A = D+h`, `B = D'+h`.  The following lemma is
the elementary parameterization by `t` after dividing by `gcd A B`. -/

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
    -- gcd A B divided by itself is coprime
    simpa [A1, B1] using Nat.coprime_div_gcd_div_gcd (m := A) (n := B) (by omega)
  have hcancel : k' * A1 = k * B1 := by
    have h1 : k' * (g * A1) = k * (g * B1) := by
      simpa [A1, B1, hAd, hBd] using h
    -- cancel g on both sides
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

/-! ## Determinant equation and gcd of coefficients

For `k*m - d*l = h`, any common divisor of `k` and `d` must divide `h`.
This is the elementary reason the Twin Type II determinant splits by
`g | h` into primitive coefficient pairs. -/

theorem gcd_dvd_shift_of_det {k d m l h : ℕ}
    (hdet : k * m = d * l + h) :
    Nat.gcd k d ∣ h := by
  let g := Nat.gcd k d
  have h1 : g ∣ k * m := dvd_mul_of_dvd_left (Nat.gcd_dvd_left k d) m
  have h2 : g ∣ d * l := dvd_mul_of_dvd_left (Nat.gcd_dvd_right k d) l
  have hle : d * l ≤ k * m := by omega
  have h3 : g ∣ k * m - d * l := Nat.dvd_sub h1 h2
  have hsub : k * m - d * l = h := by omega
  simpa [g, hsub] using h3

/-! ## Exact-degree rational arithmetic

The exact-degree product theorem specialisation uses
`theta' = 9/19`, where the degree factor is
`4(1+theta')/(1-2 theta') = 112`.  This is verified by exact rational
arithmetic. -/

theorem exact_degree_factor_112 :
    (4 * (1 + (9 : ℚ) / 19) / (1 - 2 * ((9 : ℚ) / 19))) = 112 := by
  norm_num

end Goldbach
