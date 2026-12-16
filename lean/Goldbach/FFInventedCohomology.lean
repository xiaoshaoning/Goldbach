module

import Mathlib.Basic.Real.Basic
import Mathlib.Data.Rat.Defs
import Mathlib.NumberTheory.MulChar.Duality
import Mathlib.NumberTheory.MulChar.Lemmas
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Tactic

open scoped BigOperators
open Finset

namespace Goldbach

/-! # Algebraic identities for the invented FF incidence/Witt layer

These lemmas verify finite-character orthogonality and Fourier inversion
used in the scalar-line/Witt-character expansion of the invented
function-field Möbius incidence cohomology.  The analytic uniform
growing-conductor bound and the geometric chain homotopy statements remain
conditions/analytic inputs.
-/

noncomputable section

/-- Orthogonality of multiplicative characters on a finite abelian group. -/
theorem mulChar_sum_eq {G R : Type*} [CommGroup G] [Fintype G]
    [DecidableEq G] [Field R] [Fintype (MulChar G R)]
    [HasEnoughRootsOfUnity R (Monoid.exponent Gˣ)] (a : G) :
    (∑ χ : MulChar G R, χ a) =
      if a = 1 then (Fintype.card (MulChar G R) : R) else 0 := by
  classical
  by_cases ha : a = 1
  · subst ha
    simp
  · rw [if_neg ha]
    obtain ⟨χ0, hχ0⟩ :=
      MulChar.exists_apply_ne_one_of_hasEnoughRootsOfUnity (M := G) (R := R) ha
    have hbij : (∑ χ : MulChar G R, (χ0 * χ) a) =
        (∑ χ : MulChar G R, χ a) :=
      Fintype.sum_bijective
        (fun χ : MulChar G R => χ0 * χ)
        (Group.mulLeft_bijective χ0)
        (fun χ : MulChar G R => (χ0 * χ) a)
        (fun χ : MulChar G R => χ a) (fun _ => rfl)
    have hmul : χ0 a * (∑ χ : MulChar G R, χ a) =
        ∑ χ : MulChar G R, χ a := by
      calc
        χ0 a * (∑ χ : MulChar G R, χ a)
            = ∑ χ : MulChar G R, (χ0 * χ) a := by
                simp [MulChar.mul_apply, Finset.mul_sum]
        _ = ∑ χ : MulChar G R, χ a := hbij
    exact eq_zero_of_mul_eq_self_left hχ0 hmul

/-- Pair orthogonality `∑_χ χ(a)⁻¹ χ(b)` on a finite abelian group. -/
theorem mulChar_pair_orthogonality {G R : Type*} [CommGroup G] [Fintype G]
    [DecidableEq G] [Field R] [Fintype (MulChar G R)]
    [HasEnoughRootsOfUnity R (Monoid.exponent Gˣ)] (a b : G) :
    (∑ χ : MulChar G R, χ a⁻¹ * χ b) =
      if a = b then (Fintype.card (MulChar G R) : R) else 0 := by
  classical
  have hiff : a⁻¹ * b = 1 ↔ a = b := by
    constructor
    · intro h
      have hh := congrArg (fun x : G => a * x) h
      have hb : b = a := by simpa using hh
      exact hb.symm
    · intro h
      subst h
      simp
  calc
    (∑ χ : MulChar G R, χ a⁻¹ * χ b)
        = ∑ χ : MulChar G R, χ (a⁻¹ * b) := by
          refine Finset.sum_congr rfl ?_
          intro χ _
          rw [← map_mul]
    _ = (if a⁻¹ * b = 1 then
          (Fintype.card (MulChar G R) : R) else 0) := by
          exact mulChar_sum_eq _
    _ = (if a = b then
          (Fintype.card (MulChar G R) : R) else 0) := by
          by_cases h : a = b
          · simp [h]
          · have hne : a⁻¹ * b ≠ 1 := fun hh => h (hiff.mp hh)
            simp [h, hne]

/-- Fourier coefficient of a function on a finite abelian group. -/
def fourierCoeff {G R : Type*} [CommGroup G] [Fintype G] [Field R]
    (f : G → R) (χ : MulChar G R) : R :=
  ∑ x : G, f x * χ x

/-- Fourier inversion on a finite abelian group. -/
theorem fourier_inversion {G R : Type*} [CommGroup G] [Fintype G]
    [DecidableEq G] [Field R] [Fintype (MulChar G R)]
    [HasEnoughRootsOfUnity R (Monoid.exponent Gˣ)]
    (f : G → R) (a : G) :
    (∑ χ : MulChar G R, χ a⁻¹ * fourierCoeff f χ) =
      (Fintype.card (MulChar G R) : R) * f a := by
  classical
  unfold fourierCoeff
  calc
    (∑ χ : MulChar G R, χ a⁻¹ * ∑ x : G, f x * χ x)
        = ∑ χ : MulChar G R, ∑ x : G, f x * (χ a⁻¹ * χ x) := by
          refine Finset.sum_congr rfl ?_
          intro χ _
          rw [Finset.mul_sum]
          refine Finset.sum_congr rfl ?_
          intro x _
          ring
    _ = ∑ x : G, f x * ∑ χ : MulChar G R, χ a⁻¹ * χ x := by
          rw [Finset.sum_comm]
          refine Finset.sum_congr rfl ?_
          intro x _
          rw [Finset.mul_sum]
    _ = ∑ x : G, f x *
          (if a = x then (Fintype.card (MulChar G R) : R) else 0) := by
          refine Finset.sum_congr rfl ?_
          intro x _
          rw [mulChar_pair_orthogonality]
    _ = (Fintype.card (MulChar G R) : R) * f a := by
          rw [Finset.sum_eq_single a]
          · simp [mul_comm]
          · intro x _ hx
            have hxa : a ≠ x := fun h => hx h.symm
            simp [hxa]
          · intro ha
            exact (ha (Finset.mem_univ a)).elim

/-- Scalar-line reduction: sum over scalar multiples is the line sum
`B(R0)`. -/
def scalarLineSum {H G R : Type*} [Fintype H] [Field R]
    (a : G → R) (act : H → G → G) (R0 : G) : R :=
  ∑ s : H, a (act s R0)

theorem scalarLineSum_unfold {H G R : Type*} [Fintype H] [Field R]
    (a : G → R) (act : H → G → G) (R0 : G) :
    scalarLineSum a act R0 = ∑ s : H, a (act s R0) := rfl

end

end Goldbach
