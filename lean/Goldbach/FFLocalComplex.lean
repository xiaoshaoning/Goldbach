module

import Mathlib.Basic.Real.Basic
import Mathlib.Data.Rat.Defs
import Mathlib.Tactic

open scoped BigOperators

namespace Goldbach

/-! # Coprime-restricted local complexes over `F_q[t]`

For a prime `P` dividing a monic polynomial `f` with exponent `v_P(f)` and
fixed squarefree `k`, the local Euler factor is:
* acyclic `0` if `v_P >= 2` or `P | k`;
* `Q[1]` with Euler characteristic `-1` if `v_P = 1` and `P ∤ k`.

The tensor product over primes has Euler characteristic `mu(f) * 1_{(f,k)=1}`.
This file verifies the finite Euler-product and status case analysis.
-/

inductive LocalStatus where
  | acyclic
  | odd
  deriving DecidableEq, Repr

/-- Euler characteristic of a local two-term/one-term complex:
acyclic `[Q --id--> Q]` has `1-1=0`; `Q[1]` has `-1`. -/
def localEuler : LocalStatus → ℤ
  | .acyclic => 0
  | .odd => -1

/-- Local status determined by exponent `v_P(f)` and whether `P | k`. -/
def localStatus (v : ℕ) (shares : Bool) : LocalStatus :=
  if shares = true ∨ 2 ≤ v then .acyclic else .odd

/-- Tensor-product Euler characteristic over prime factors. -/
def tensorEuler (l : List LocalStatus) : ℤ :=
  (l.map localEuler).prod

lemma localEuler_acyclic : localEuler .acyclic = 0 := rfl
lemma localEuler_odd : localEuler .odd = -1 := rfl

lemma localStatus_bad {v : ℕ} {shares : Bool}
    (h : shares = true ∨ 2 ≤ v) : localStatus v shares = .acyclic := by
  simp [localStatus, h]

lemma localStatus_good {v : ℕ} {shares : Bool}
    (h : shares = false) (hv : v = 1) : localStatus v shares = .odd := by
  simp [localStatus, h, hv]

/-- The Euler characteristic of a tensor product vanishes if any local
factor is acyclic. -/
lemma tensorEuler_eq_zero_of_mem_acyclic (l : List LocalStatus)
    (h : LocalStatus.acyclic ∈ l) : tensorEuler l = 0 := by
  induction l with
  | nil => simp at h
  | cons a t ih =>
    simp only [tensorEuler, List.map_cons, List.prod_cons]
    rcases List.mem_cons.mp h with rfl | ht
    · simp [localEuler]
    · have hfold : (List.map localEuler t).prod = tensorEuler t := rfl
      rw [hfold, ih ht, mul_zero]

/-- If all local factors are odd (`Q[1]`), the tensor Euler characteristic is
`(-1)^{#factors}`. -/
lemma tensorEuler_eq_pow_of_all_odd (l : List LocalStatus)
    (h : ∀ x ∈ l, x = .odd) :
    tensorEuler l = (-1 : ℤ) ^ l.length := by
  induction l with
  | nil => simp [tensorEuler]
  | cons a t ih =>
    have ha : a = .odd := h a (by simp)
    have ht : ∀ x ∈ t, x = .odd := fun x hx => h x (by simp [hx])
    subst ha
    simp only [tensorEuler, List.map_cons, List.prod_cons,
      localEuler_odd, List.length_cons]
    have hfold : (List.map localEuler t).prod = tensorEuler t := rfl
    rw [hfold, ih ht, pow_succ]
    ring

/-- Combined local-complex Euler identity in status form:
the tensor Euler characteristic is zero if an acyclic factor occurs, otherwise
it is `(-1)^{#prime factors}` (the squarefree/coprime Möbius sign). -/
theorem tensorEuler_status_identity (l : List LocalStatus) :
    tensorEuler l =
      if LocalStatus.acyclic ∈ l then 0
      else (-1 : ℤ) ^ l.length := by
  by_cases h : LocalStatus.acyclic ∈ l
  · rw [if_pos h]
    exact tensorEuler_eq_zero_of_mem_acyclic l h
  · rw [if_neg h]
    apply tensorEuler_eq_pow_of_all_odd
    intro x hx
    cases x with
    | acyclic => exact False.elim (h hx)
    | odd => rfl

/-- For a list of exponent/share pairs, `restrictedEuler` is the product of
the local Euler characteristics. -/
def restrictedEuler (facs : List (ℕ × Bool)) : ℤ :=
  (facs.map (fun x => localEuler (localStatus x.1 x.2))).prod

/-- If every consumed prime has exponent 1 and is coprime to `k`, the
restricted tensor complex has Euler characteristic `(-1)^{omega(f)}`. -/
theorem restrictedEuler_squarefree_coprime
    (facs : List (ℕ × Bool))
    (h : ∀ p ∈ facs, p.1 = 1 ∧ p.2 = false) :
    restrictedEuler facs = (-1 : ℤ) ^ facs.length := by
  simp only [restrictedEuler, List.map_map]
  have hmap : facs.map (fun x => localEuler (localStatus x.1 x.2)) =
      facs.map (fun _ => (-1 : ℤ)) := by
    apply List.map_congr_left
    intro x hx
    obtain ⟨hv, hs⟩ := h x hx
    have hst : localStatus x.1 x.2 = .odd :=
      localStatus_good hs hv
    simp [hst, localEuler_odd]
  rw [hmap]
  simp

/-- If a non-squarefree or shared prime factor occurs, the restricted Euler
characteristic vanishes. -/
theorem restrictedEuler_zero_of_bad_factor
    (facs : List (ℕ × Bool))
    (h : ∃ x ∈ facs, x.2 = true ∨ 2 ≤ x.1) :
    restrictedEuler facs = 0 := by
  rcases h with ⟨x, hx, hbad⟩
  unfold restrictedEuler
  have hmem : (fun p : ℕ × Bool => localEuler (localStatus p.1 p.2)) x ∈
      facs.map (fun p : ℕ × Bool => localEuler (localStatus p.1 p.2)) :=
    List.mem_map.mpr ⟨x, hx, rfl⟩
  have hzero : (fun p : ℕ × Bool => localEuler (localStatus p.1 p.2)) x = 0 := by
    rcases x with ⟨v, shares⟩
    simp [localStatus, hbad, localEuler]
  apply List.prod_eq_zero
  simpa [hzero] using hmem

end Goldbach
