module

import Mathlib.Basic.Real.Basic
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Tactic

open scoped BigOperators
open Finset

namespace Goldbach

set_option linter.unusedSectionVars false

section IncidenceModel

variable {α κ : Type*} [Fintype α] [DecidableEq α]
  [Fintype κ]

/-- `W(k) = sum_x 1_{k | y_x} w_x` in the abstract incidence model. -/
def W (inc : κ → α → Bool) (w : α → ℝ) (k : κ) : ℝ :=
  ∑ x : α, if inc k x then w x else 0

/-- Diagonal weight `D = sum_x w_x^2 #{k : k|x}`. -/
def D (inc : κ → α → Bool) (w : α → ℝ) : ℝ :=
  ∑ x : α, (w x) ^ 2 *
    ((univ.filter (fun k : κ => inc k x)).card : ℝ)

/-- Second moment `S2 = sum_k W(k)^2`. -/
def S2 (inc : κ → α → Bool) (w : α → ℝ) : ℝ :=
  ∑ k : κ, (W inc w k) ^ 2

/-- Pair kernel `K(x,y) = #{k : k|x and k|y}`. -/
def Kpair (inc : κ → α → Bool) (x y : α) : ℝ :=
  ((univ.filter (fun k : κ => inc k x && inc k y)).card : ℝ)

/-- Ordered off-diagonal pair sum. -/
def OffPair (inc : κ → α → Bool) (w : α → ℝ) : ℝ :=
  ∑ x : α, ∑ y ∈ (univ.erase x), w x * w y * Kpair inc x y

/-- Expansion `S2 = sum_{x,y} w_x w_y K(x,y)`. -/
theorem S2_eq_pair_sum (inc : κ → α → Bool) (w : α → ℝ) :
    S2 inc w = ∑ x : α, ∑ y : α, w x * w y * Kpair inc x y := by
  unfold S2 W Kpair
  calc
    ∑ k : κ, (∑ x : α, if inc k x then w x else 0) ^ 2
        = ∑ k : κ, (∑ x : α, if inc k x then w x else 0) *
              (∑ y : α, if inc k y then w y else 0) := by
          refine Finset.sum_congr rfl ?_
          intro k _
          rw [sq]
    _ = ∑ k : κ, ∑ x : α, ∑ y : α,
            (if inc k x then w x else 0) * (if inc k y then w y else 0) := by
          refine Finset.sum_congr rfl ?_
          intro k _
          rw [Finset.sum_mul_sum]
    _ = ∑ x : α, ∑ y : α, ∑ k : κ,
            (if inc k x then w x else 0) * (if inc k y then w y else 0) := by
          rw [Finset.sum_comm]
          refine Finset.sum_congr rfl ?_
          intro x _
          rw [Finset.sum_comm]
    _ = ∑ x : α, ∑ y : α, w x * w y * Kpair inc x y := by
          refine Finset.sum_congr rfl ?_
          intro x _
          refine Finset.sum_congr rfl ?_
          intro y _
          have hterm : ∀ k : κ,
              (if inc k x then w x else 0) * (if inc k y then w y else 0)
                = if (inc k x && inc k y) then w x * w y else 0 := by
            intro k
            by_cases hx : inc k x <;> by_cases hy : inc k y <;> simp [hx, hy]
          calc
            ∑ k : κ, (if inc k x then w x else 0) * (if inc k y then w y else 0)
                = ∑ k : κ, if (inc k x && inc k y) then w x * w y else 0 := by
                  refine Finset.sum_congr rfl ?_
                  intro k _
                  exact hterm k
            _ = w x * w y * Kpair inc x y := by
                  unfold Kpair
                  rw [← Finset.sum_filter]
                  simp [Finset.sum_const, nsmul_eq_mul, mul_comm]

/-- Diagonal plus ordered off-diagonal decomposition. -/
theorem S2_eq_D_add_OffPair (inc : κ → α → Bool) (w : α → ℝ) :
    S2 inc w = D inc w + OffPair inc w := by
  rw [S2_eq_pair_sum]
  unfold D OffPair
  calc
    ∑ x : α, ∑ y : α, w x * w y * Kpair inc x y
      = ∑ x : α, ((w x * w x) * Kpair inc x x
          + ∑ y ∈ (univ.erase x), w x * w y * Kpair inc x y) := by
        refine Finset.sum_congr rfl ?_
        intro x _
        rw [← Finset.add_sum_erase _ _ (Finset.mem_univ x)]
    _ = (∑ x : α, (w x) ^ 2 *
          ((univ.filter (fun k : κ => inc k x)).card : ℝ))
        + ∑ x : α, ∑ y ∈ (univ.erase x), w x * w y * Kpair inc x y := by
        rw [Finset.sum_add_distrib]
        congr 1
        refine Finset.sum_congr rfl ?_
        intro x _
        rw [sq]
        unfold Kpair
        simp [Bool.and_self]

/-- Pointwise `(AB-star)` implication: if every `W(k)^2` is at most
`C * D / |K|`, then `S2 <= C * D`.  The analytic content is the
pointwise hypothesis; this is the deterministic summation step. -/
theorem S2_le_of_pointwise (inc : κ → α → Bool) (w : α → ℝ)
    (C : ℝ)
    (hN : 0 < ((univ : Finset κ).card : ℝ))
    (h : ∀ k : κ,
      ((univ : Finset κ).card : ℝ) * (W inc w k) ^ 2 ≤ C * D inc w) :
    S2 inc w ≤ C * D inc w := by
  have hsum := Finset.sum_le_sum
    (s := (univ : Finset κ)) (fun k (_ : k ∈ (univ : Finset κ)) => h k)
  rw [← Finset.mul_sum] at hsum
  have hsum' : ((univ : Finset κ).card : ℝ) * S2 inc w
      ≤ ((univ : Finset κ).card : ℝ) * (C * D inc w) := by
    simpa [S2, Finset.sum_const, nsmul_eq_mul, mul_assoc] using hsum
  exact le_of_mul_le_mul_left hsum' hN

end IncidenceModel

end Goldbach

namespace Goldbach

section RandomSigns

variable {α κ : Type*} [Fintype α] [DecidableEq α] [Fintype κ]

/-- Sign function `Bool -> {+1,-1}`. -/
def sgn (b : Bool) : ℝ := if b then 1 else -1

/-- Sum over all sign functions of a product of coordinate factors. -/
lemma sum_prod_fun (g : α → Bool → ℝ) :
    (∑ s : α → Bool, ∏ a : α, g a (s a))
      = ∏ a : α, ∑ b : Bool, g a b := by
  have h := Finset.sum_prod_piFinset
    (s := (Finset.univ : Finset Bool)) (g := g)
  rw [Fintype.piFinset_univ] at h
  exact h

/-- Orthogonality of independent sign characters on `α → Bool`. -/
lemma sum_sign_mul (x y : α) :
    (∑ s : α → Bool, sgn (s x) * sgn (s y))
      = if x = y then ((Fintype.card (α → Bool) : ℕ) : ℝ) else 0 := by
  by_cases hxy : x = y
  · subst hxy
    simp only [ite_true]
    have h1 : ∀ s : α → Bool, sgn (s x) * sgn (s x) = 1 := by
      intro s; cases s x <;> simp [sgn]
    calc
      ∑ s : α → Bool, sgn (s x) * sgn (s x)
          = ∑ s : α → Bool, (1 : ℝ) := by
            refine Finset.sum_congr rfl ?_
            intro s _; exact h1 s
      _ = ((Fintype.card (α → Bool) : ℕ) : ℝ) := by simp
  · simp only [hxy, ite_false]
    let g : α → Bool → ℝ := fun a b =>
      if a = x then sgn b else if a = y then sgn b else 1
    have hprod : ∀ s : α → Bool, (∏ a : α, g a (s a)) = sgn (s x) * sgn (s y) := by
      intro s
      rw [← Finset.mul_prod_erase (Finset.univ) (fun a : α => g a (s a))
        (Finset.mem_univ x)]
      have hx : g x (s x) = sgn (s x) := by simp [g]
      rw [hx]
      congr 1
      rw [← Finset.mul_prod_erase (Finset.univ.erase x) (fun a : α => g a (s a))
        (Finset.mem_erase.mpr ⟨Ne.symm hxy, Finset.mem_univ y⟩)]
      have hy : g y (s y) = sgn (s y) := by simp [g, Ne.symm hxy]
      rw [hy]
      have hprod1 : (∏ a ∈ (Finset.univ.erase x).erase y, g a (s a)) = 1 := by
        rw [Finset.prod_eq_one]
        intro a ha
        have hay : a ≠ y := (Finset.mem_erase.mp ha).1
        have hax : a ≠ x := (Finset.mem_erase.mp (Finset.mem_erase.mp ha).2).1
        simp [g, hax, hay]
      rw [hprod1]
      ring
    have hsumprod : (∑ s : α → Bool, sgn (s x) * sgn (s y))
        = ∑ s : α → Bool, ∏ a : α, g a (s a) := by
      refine Finset.sum_congr rfl ?_
      intro s _; exact (hprod s).symm
    rw [hsumprod, sum_prod_fun (g := g)]
    have hxzero : (∑ b : Bool, g x b) = 0 := by
      simp [g, sgn]
    rw [Finset.prod_eq_zero (Finset.mem_univ x) hxzero]

/-- Random-sign expectation identity:
`sum_s S2(signed w) = 2^{|α|} D`. -/
theorem sum_signed_S2_eq_card_mul_D
    (inc : κ → α → Bool) (w : α → ℝ) :
    (∑ s : α → Bool, S2 inc (fun x => sgn (s x) * w x))
      = ((Fintype.card (α → Bool) : ℕ) : ℝ) * D inc w := by
  let N : ℝ := ((Fintype.card (α → Bool) : ℕ) : ℝ)
  have hKxx : ∀ x : α, Kpair inc x x =
      ((univ.filter (fun k : κ => inc k x)).card : ℝ) := by
    intro x
    have hset : (univ.filter (fun k : κ => inc k x && inc k x))
        = univ.filter (fun k : κ => inc k x) := by
      ext k
      simp [Bool.and_self]
    unfold Kpair
    rw [hset]
  have hstep : (∑ s : α → Bool, S2 inc (fun x => sgn (s x) * w x))
      = ∑ x : α, ∑ y : α,
          (w x * w y * Kpair inc x y) *
            (∑ s : α → Bool, sgn (s x) * sgn (s y)) := by
    calc
      ∑ s : α → Bool, S2 inc (fun x => sgn (s x) * w x)
          = ∑ s : α → Bool, ∑ x : α, ∑ y : α,
              (w x * w y * Kpair inc x y) *
                (sgn (s x) * sgn (s y)) := by
            refine Finset.sum_congr rfl ?_
            intro s _
            rw [S2_eq_pair_sum]
            refine Finset.sum_congr rfl ?_
            intro x _
            refine Finset.sum_congr rfl ?_
            intro y _
            ring
      _ = ∑ x : α, ∑ y : α,
            (w x * w y * Kpair inc x y) *
              (∑ s : α → Bool, sgn (s x) * sgn (s y)) := by
            rw [Finset.sum_comm]
            refine Finset.sum_congr rfl ?_
            intro x _
            rw [Finset.sum_comm]
            refine Finset.sum_congr rfl ?_
            intro y _
            rw [Finset.mul_sum]
  rw [hstep]
  simp_rw [sum_sign_mul]
  have hinner : ∀ x : α,
      (∑ y : α, (w x * w y * Kpair inc x y) *
        (if x = y then N else 0))
        = (w x * w x * Kpair inc x x) * N := by
    intro x
    rw [Finset.sum_eq_single x]
    · simp
    · intro y _ hxy
      have hxy' : x ≠ y := Ne.symm hxy
      simp [hxy']
    · intro hx
      exact (hx (Finset.mem_univ x)).elim
  calc
    (∑ x : α, ∑ y : α, (w x * w y * Kpair inc x y) *
        (if x = y then N else 0))
        = ∑ x : α, (w x * w x * Kpair inc x x) * N := by
          refine Finset.sum_congr rfl ?_
          intro x _
          exact hinner x
    _ = N * ∑ x : α, (w x) ^ 2 *
            ((univ.filter (fun k : κ => inc k x)).card : ℝ) := by
          rw [Finset.mul_sum]
          refine Finset.sum_congr rfl ?_
          intro x _
          rw [hKxx x]
          ring
    _ = N * D inc w := by rfl

end RandomSigns

end Goldbach
