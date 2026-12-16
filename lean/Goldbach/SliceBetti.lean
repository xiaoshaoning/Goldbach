module

import Mathlib.Data.Nat.Choose.Basic
import Mathlib.Tactic

namespace Goldbach

/-- Slice Betti number formula `b(d,D)=C(d-2,D)`. -/
def sliceBetti (d D : ℕ) : ℕ := Nat.choose (d - 2) D

/-- Recurrence step `C(n+1,k+1) - C(n,k) = C(n,k+1)`. -/
theorem slice_betti_step (n k : ℕ) :
    Nat.choose (n + 1) (k + 1) - Nat.choose n k =
      Nat.choose n (k + 1) := by
  rw [Nat.choose_succ_succ, Nat.add_sub_cancel_left]

/-- Top slice `D=d-1` has Betti number zero. -/
theorem slice_betti_top (d : ℕ) (hd : 2 ≤ d) :
    sliceBetti d (d - 1) = 0 := by
  unfold sliceBetti
  exact Nat.choose_eq_zero_of_lt (by omega)

/-- Near-top slice `D=d-2` has Betti number one. -/
theorem slice_betti_near_top (d : ℕ) :
    sliceBetti d (d - 2) = 1 := by
  unfold sliceBetti
  exact Nat.choose_self (d - 2)

end Goldbach
