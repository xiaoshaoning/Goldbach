module

import Mathlib.Basic.Real.Basic
import Mathlib.Basic.Complex.Basic
import Mathlib.Analysis.Complex.Basic
import Mathlib.Algebra.Order.Chebyshev
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Data.ZMod.Basic
import Mathlib.Tactic

namespace Goldbach

set_option linter.unusedSectionVars false

/-- Elementary Cauchy norm-square inequality for finite complex sums. -/
lemma complex_normSq_sum_le_card_mul_sum
    {α : Type*} (s : Finset α) (f : α → ℂ) :
    Complex.normSq (∑ i ∈ s, f i)
      ≤ (s.card : ℝ) * ∑ i ∈ s, Complex.normSq (f i) := by
  have h1 : ‖∑ i ∈ s, f i‖ ≤ ∑ i ∈ s, ‖f i‖ := norm_sum_le _ _
  have h1sq : ‖∑ i ∈ s, f i‖ * ‖∑ i ∈ s, f i‖
      ≤ (∑ i ∈ s, ‖f i‖) * (∑ i ∈ s, ‖f i‖) := by
    exact mul_self_le_mul_self (norm_nonneg _) h1
  have h2 : (∑ i ∈ s, ‖f i‖) ^ 2
      ≤ (s.card : ℝ) * ∑ i ∈ s, (‖f i‖) ^ 2 := by
    simpa [sq] using (_root_.sq_sum_le_card_mul_sum_sq (s := s)
      (f := fun i => ‖f i‖))
  have h3 : ∑ i ∈ s, (‖f i‖) ^ 2 = ∑ i ∈ s, Complex.normSq (f i) := by
    apply Finset.sum_congr rfl
    intro i _
    exact (Complex.normSq_eq_norm_sq (f i)).symm
  calc
    Complex.normSq (∑ i ∈ s, f i)
        = ‖∑ i ∈ s, f i‖ * ‖∑ i ∈ s, f i‖ := by
          rw [Complex.normSq_eq_norm_sq, sq]
    _ ≤ (∑ i ∈ s, ‖f i‖) * (∑ i ∈ s, ‖f i‖) := h1sq
    _ = (∑ i ∈ s, ‖f i‖) ^ 2 := by rw [sq]
    _ ≤ (s.card : ℝ) * ∑ i ∈ s, (‖f i‖) ^ 2 := h2
    _ = (s.card : ℝ) * ∑ i ∈ s, Complex.normSq (f i) := by rw [h3]

/-- Cyclic shift on `Fin N`. -/
def cycShift {N : ℕ} (s i : Fin N) : Fin N :=
  ⟨(i.val + s.val) % N, Nat.mod_lt _ (lt_of_le_of_lt (Nat.zero_le i.val) i.isLt)⟩

/-- The finite ratio-character Cauchy bound.

`K` is the matrix of zero-pair kernels indexed by characters mod `N`;
`A s = sum_i K i (cycShift s i)` is the ratio-character coefficient;
`z a s` are the unit-modulus character values.
The nonprincipal part of `F_a = sum_s z(a,s) A_s` satisfies
`normSq(F_a) <= N^2 * sum_{s != 0} sum_i normSq(K i (cycShift s i))`.
This is the formal version of `max_a |F_a| <= phi(q) * ||K_off||`. -/
theorem ac2_ratio_character_bound
    (N : ℕ)
    (K : Fin N → Fin N → ℂ)
    (z : Fin N → Fin N → ℂ)
    (hz : ∀ a s, ‖z a s‖ = 1)
    (a : Fin N) :
    let A : Fin N → ℂ := fun s => ∑ i : Fin N, K i (cycShift s i)
    let S : Finset (Fin N) := Finset.univ.filter (fun s : Fin N => s.val ≠ 0)
    let F : ℂ := ∑ s ∈ S, z a s * A s
    Complex.normSq F
      ≤ (N : ℝ) ^ 2 *
        ∑ s ∈ S, ∑ i : Fin N,
          Complex.normSq (K i (cycShift s i)) := by
  intro A S F
  classical
  have hcardN : S.card ≤ N := by
    have hcard : S.card ≤ Fintype.card (Fin N) := Finset.card_filter_le _ _
    simpa using hcard
  have hS_card : (S.card : ℝ) ≤ (N : ℝ) := by exact_mod_cast hcardN
  -- bound normSq F by card * sum normSq of terms
  have hF : Complex.normSq F
      ≤ (S.card : ℝ) * ∑ s ∈ S, Complex.normSq (z a s * A s) := by
    simpa [F] using complex_normSq_sum_le_card_mul_sum S (fun s => z a s * A s)
  -- unit modulus removes z
  have hz_unit : ∀ s, Complex.normSq (z a s * A s) = Complex.normSq (A s) := by
    intro s
    rw [Complex.normSq_mul, Complex.normSq_eq_norm_sq, hz a s]
    norm_num
  have hzsum : ∑ s ∈ S, Complex.normSq (z a s * A s)
      = ∑ s ∈ S, Complex.normSq (A s) := by
    apply Finset.sum_congr rfl
    intro s hs
    exact hz_unit s
  -- Cauchy over i for each s
  have hA_bound : ∀ s, Complex.normSq (A s)
      ≤ (N : ℝ) * ∑ i : Fin N, Complex.normSq (K i (cycShift s i)) := by
    intro s
    have h := complex_normSq_sum_le_card_mul_sum (s := Finset.univ)
      (f := fun i : Fin N => K i (cycShift s i))
    simpa [A] using h
  have hsumA : ∑ s ∈ S, Complex.normSq (A s)
      ≤ (N : ℝ) * ∑ s ∈ S, ∑ i : Fin N,
          Complex.normSq (K i (cycShift s i)) := by
    calc
      ∑ s ∈ S, Complex.normSq (A s)
          ≤ ∑ s ∈ S, (N : ℝ) *
              ∑ i : Fin N, Complex.normSq (K i (cycShift s i)) := by
            apply Finset.sum_le_sum
            intro s hs
            exact hA_bound s
      _ = (N : ℝ) * ∑ s ∈ S, ∑ i : Fin N,
              Complex.normSq (K i (cycShift s i)) := by
            rw [Finset.mul_sum]
  have hSN : (S.card : ℝ) * (N : ℝ) ≤ (N : ℝ) ^ 2 := by
    nlinarith [hS_card, (Nat.cast_nonneg N : (0 : ℝ) ≤ (N : ℝ))]
  calc
    Complex.normSq F
        ≤ (S.card : ℝ) * ∑ s ∈ S, Complex.normSq (z a s * A s) := hF
    _ = (S.card : ℝ) * ∑ s ∈ S, Complex.normSq (A s) := by rw [hzsum]
    _ ≤ (S.card : ℝ) * ((N : ℝ) * ∑ s ∈ S, ∑ i : Fin N,
          Complex.normSq (K i (cycShift s i))) := by
          exact mul_le_mul_of_nonneg_left hsumA (Nat.cast_nonneg _)
    _ = ((S.card : ℝ) * (N : ℝ)) *
          ∑ s ∈ S, ∑ i : Fin N,
            Complex.normSq (K i (cycShift s i)) := by ring
    _ ≤ (N : ℝ) ^ 2 * ∑ s ∈ S, ∑ i : Fin N,
            Complex.normSq (K i (cycShift s i)) := by
          exact mul_le_mul_of_nonneg_right hSN
            (Finset.sum_nonneg (fun _ _ => Finset.sum_nonneg
              (fun _ _ => Complex.normSq_nonneg _)))


/-- Deterministic second-moment-to-max bound for residue deviations.

If `F a` are the AC2 residue values and `A0` is their average, then for every
residue `a`, `normSq(F a - A0)` is at most the sum over all residues.  Hence
a bound `sum_a normSq(F a - A0) <= phi(q) * T^2 * log^C` implies
`max_a normSq(F a - A0) <= phi(q) * T^2 * log^C`; equivalently
`max_a |F a - A0| <= sqrt(phi(q)) * T * log^(C/2)` (the conditional
arithmetic input is the ratio-Fourier second-moment bound). -/
theorem ac2_deviation_normSq_le_sum
    (N : ℕ) (F : Fin N → ℂ) (A0 : ℂ) (a : Fin N) :
    Complex.normSq (F a - A0)
      ≤ ∑ b : Fin N, Complex.normSq (F b - A0) := by
  exact Finset.single_le_sum
    (fun b _ => Complex.normSq_nonneg (F b - A0))
    (Finset.mem_univ a)


/-- Fourier l1 triangle bound: if character values `z s` have unit norm, then
the nonprincipal ratio-character sum is bounded by the l1 norm of `A`.
This is the deterministic step behind `max_a |F_a| <= sum_s |A_s|`. -/
theorem ac2_ratio_l1_bound
    {N : ℕ} (A z : Fin N → ℂ)
    (hz : ∀ s, ‖z s‖ = 1) :
    ‖∑ s : Fin N, z s * A s‖
      ≤ ∑ s : Fin N, ‖A s‖ := by
  calc
    ‖∑ s : Fin N, z s * A s‖
        ≤ ∑ s : Fin N, ‖z s * A s‖ := norm_sum_le _ _
    _ = ∑ s : Fin N, ‖z s‖ * ‖A s‖ := by
          apply Finset.sum_congr rfl
          intro s _
          rw [norm_mul]
    _ = ∑ s : Fin N, ‖A s‖ := by
          apply Finset.sum_congr rfl
          intro s _
          rw [hz s, one_mul]


/-- Cauchy over moduli: if each per-modulus deviation satisfies
`m q ^ 2 <= S q`, then the sum over `N` moduli obeys
`(sum q, m q)^2 <= N * sum q, S q`.  This is the deterministic
averaged-over-moduli step from the autocorrelation bound `m q^2 <= S_q`. -/
theorem ac2_summed_maxdev_bound
    {N : ℕ} (S m : Fin N → ℝ)
    (h : ∀ q, m q ^ 2 ≤ S q) :
    (∑ q : Fin N, m q) ^ 2
      ≤ (N : ℝ) * ∑ q : Fin N, S q := by
  have h1 : (∑ q : Fin N, m q) ^ 2
      ≤ (Fintype.card (Fin N) : ℝ) * ∑ q : Fin N, m q ^ 2 := by
    simpa using (_root_.sq_sum_le_card_mul_sum_sq
      (s := (Finset.univ : Finset (Fin N))) (f := m))
  have h2 : ∑ q : Fin N, m q ^ 2 ≤ ∑ q : Fin N, S q := by
    apply Finset.sum_le_sum
    intro q _
    exact h q
  have hcard : (Fintype.card (Fin N) : ℝ) = (N : ℝ) := by simp
  calc
    (∑ q : Fin N, m q) ^ 2
        ≤ (Fintype.card (Fin N) : ℝ) * ∑ q : Fin N, m q ^ 2 := h1
    _ ≤ (Fintype.card (Fin N) : ℝ) * ∑ q : Fin N, S q := by
          exact mul_le_mul_of_nonneg_left h2 (Nat.cast_nonneg _)
    _ = (N : ℝ) * ∑ q : Fin N, S q := by rw [hcard]


/-- Markov/union-bound step: an exponential-moment bound
`sum_a exp(t z_a) <= N exp(C t^2)` implies every `z_a` is at most
`(log N + C t^2)/t` for `t > 0`.  This is the deterministic bridge from the
sub-Gaussian MGF target (SG) to the residue maximum bound. -/
theorem ac2_mgf_max_bound
    {N : ℕ} (z : Fin N → ℝ)
    (t C : ℝ) (ht : 0 < t)
    (hmgf : ∑ a : Fin N, Real.exp (t * z a)
              ≤ (N : ℝ) * Real.exp (C * t ^ 2))
    (a : Fin N) :
    z a ≤ (Real.log (N : ℝ) + C * t ^ 2) / t := by
  have hNpos : (0 : ℝ) < (N : ℝ) := by
    exact_mod_cast (Nat.lt_of_le_of_lt (Nat.zero_le a.val) a.isLt)
  have hsingle : Real.exp (t * z a)
      ≤ ∑ b : Fin N, Real.exp (t * z b) := by
    exact Finset.single_le_sum
      (fun b _ => Real.exp_nonneg (t * z b)) (Finset.mem_univ a)
  have hle : Real.exp (t * z a)
      ≤ (N : ℝ) * Real.exp (C * t ^ 2) := le_trans hsingle hmgf
  have hlog := Real.log_le_log (Real.exp_pos _) hle
  rw [Real.log_exp, Real.log_mul (ne_of_gt hNpos) (Real.exp_ne_zero _),
      Real.log_exp] at hlog
  have hmul : t * z a ≤ Real.log (N : ℝ) + C * t ^ 2 := by
    simpa [mul_comm] using hlog
  have hdiv := div_le_div_of_nonneg_right hmul (le_of_lt ht)
  rwa [mul_div_cancel_left₀ (z a) (ne_of_gt ht)] at hdiv


/-- Autocorrelation/DFT maximal bound.  For unit-modulus character values
`z` with `z(s+t)=z s * z t` and `star (z t)=z(-t)`, and
`R h = sum_s A(s+h) star(A s)`, the Fourier sum `F=sum_s z s * A s`
satisfies `normSq F <= sum_h ||R h||`. -/
theorem ac2_autocorrelation_bound
    (N : ℕ) [NeZero N] (A z : ZMod N → ℂ)
    (hz : ∀ s, ‖z s‖ = 1)
    (hchar : ∀ s t, z (s + t) = z s * z t)
    (hconj : ∀ t, star (z t) = z (-t)) :
    let F : ℂ := ∑ s : ZMod N, z s * A s
    let R : ZMod N → ℂ := fun h =>
      ∑ s : ZMod N, A (s + h) * star (A s)
    Complex.normSq F ≤ ∑ h : ZMod N, ‖R h‖ := by
  intro F R
  have hFnorm : Complex.normSq F = ‖F * star F‖ := by
    calc
      Complex.normSq F = ‖F‖ * ‖F‖ := by
        rw [Complex.normSq_eq_norm_sq, sq]
      _ = ‖F‖ * ‖star F‖ := by
        rw [norm_star]
      _ = ‖F * star F‖ := by
        rw [norm_mul]
  rw [hFnorm]
  have hexpand : F * star F =
      ∑ s : ZMod N, ∑ t : ZMod N,
        z (s - t) * (A s * star (A t)) := by
    change (∑ s : ZMod N, z s * A s) *
      star (∑ s : ZMod N, z s * A s) = _
    rw [star_sum]
    simp_rw [star_mul]
    rw [Finset.sum_mul]
    apply Finset.sum_congr rfl
    intro s hs
    rw [Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro t ht
    rw [hconj t]
    have hzst : z s * z (-t) = z (s + -t) := by
      rw [hchar s (-t)]
    calc
      z s * A s * (star (A t) * z (-t))
          = (z s * z (-t)) * (A s * star (A t)) := by ring
      _ = z (s + -t) * (A s * star (A t)) := by rw [hzst]
      _ = z (s - t) * (A s * star (A t)) := by rw [sub_eq_add_neg]
  rw [hexpand]
  have hreindex :
      (∑ s : ZMod N, ∑ t : ZMod N,
        z (s - t) * (A s * star (A t)))
      = ∑ h : ZMod N, z h * R h := by
    classical
    have hprod : (∑ s : ZMod N, ∑ t : ZMod N,
        z (s - t) * (A s * star (A t)))
      = ∑ p : ZMod N × ZMod N,
        z (p.1 - p.2) * (A p.1 * star (A p.2)) := by
      rw [← Finset.univ_product_univ, Finset.sum_product]
    have hbij : (∑ p : ZMod N × ZMod N,
        z (p.1 - p.2) * (A p.1 * star (A p.2)))
      = ∑ p : ZMod N × ZMod N,
        z p.1 * (A (p.2 + p.1) * star (A p.2)) := by
      apply Finset.sum_nbij
        (fun p : ZMod N × ZMod N => (p.1 - p.2, p.2))
      · intro p hp
        simp
      · intro p hp q hq hpq
        ext
        · have h1' : p.1 - p.2 = q.1 - q.2 := by
            simpa using congrArg Prod.fst hpq
          have h2 : p.2 = q.2 := by
            simpa using congrArg Prod.snd hpq
          calc
            p.1 = (p.1 - p.2) + p.2 := by abel
            _ = (q.1 - q.2) + q.2 := by rw [h1', h2]
            _ = q.1 := by abel
        · simpa using congrArg Prod.snd hpq
      · intro q hq
        refine ⟨(q.1 + q.2, q.2), ?_, ?_⟩
        · simp
        · ext <;> simp
      · intro p hp
        simp [sub_eq_add_neg]
    rw [hprod, hbij]
    rw [← Finset.univ_product_univ, Finset.sum_product]
    apply Finset.sum_congr rfl
    intro h _
    dsimp only [R]
    rw [Finset.mul_sum]
  rw [hreindex]
  calc
    ‖∑ h : ZMod N, z h * R h‖
        ≤ ∑ h : ZMod N, ‖z h * R h‖ := norm_sum_le _ _
    _ = ∑ h : ZMod N, ‖z h‖ * ‖R h‖ := by
          apply Finset.sum_congr rfl
          intro h _
          rw [norm_mul]
    _ = ∑ h : ZMod N, ‖R h‖ := by
          apply Finset.sum_congr rfl
          intro h _
          rw [hz h, one_mul]


/-- Final algebraic combination of the RMS and sub-Gaussian targets.

If `E` (mean-square deviation) satisfies `E <= N^2 * T * L`, the maximum
deviation satisfies `M^2 <= K * E` (where `K=4 C log N` from the MGF
bound), and `K * L <= T * X^2`, then `M <= N * T * X`.  This isolates the
final parameter inequality for `X=x^eps`. -/
theorem ac2_conditional_endpoint_bound
    (N : ℕ) (E M K T L X : ℝ)
    (hK : 0 ≤ K) (hT : 0 ≤ T) (hX : 0 ≤ X)
    (hE : E ≤ (N : ℝ) ^ 2 * T * L)
    (hM : M ^ 2 ≤ K * E)
    (hpar : K * L ≤ T * X ^ 2) :
    M ≤ (N : ℝ) * T * X := by
  have hE' : K * E ≤ K * ((N : ℝ) ^ 2 * T * L) :=
    mul_le_mul_of_nonneg_left hE hK
  have hKL : K * ((N : ℝ) ^ 2 * T * L)
      = (N : ℝ) ^ 2 * T * (K * L) := by ring
  have hpar' : (N : ℝ) ^ 2 * T * (K * L)
      ≤ (N : ℝ) ^ 2 * T * (T * X ^ 2) := by
    exact mul_le_mul_of_nonneg_left hpar
      (by positivity)
  have hM2 : M ^ 2 ≤ ((N : ℝ) * T * X) ^ 2 := by
    calc
      M ^ 2 ≤ K * E := hM
      _ ≤ K * ((N : ℝ) ^ 2 * T * L) := hE'
      _ = (N : ℝ) ^ 2 * T * (K * L) := hKL
      _ ≤ (N : ℝ) ^ 2 * T * (T * X ^ 2) := hpar'
      _ = ((N : ℝ) * T * X) ^ 2 := by ring
  have hNTX : 0 ≤ (N : ℝ) * T * X := by positivity
  by_contra hle
  have hgt : (N : ℝ) * T * X < M := lt_of_not_ge hle
  have hsq : ((N : ℝ) * T * X) ^ 2 < M ^ 2 := by
    nlinarith [hNTX, hgt]
  linarith


/-- Conditional AC2 pointwise bound combining the RMS sum bound, the
sub-Gaussian/MGF pointwise normalized bound, and the parameter inequality.

`sum_a normSq(F a - A0)` is `N * E_q`.  The hypotheses are:
- `sum <= N^3 T L`  (i.e. `E_q <= N^2 T L`);
- `N * normSq(F a - A0) <= K * sum`  (pointwise bound `maxdev^2 <= K * E_q`
  with `K=4C log N` from the MGF estimate);
- `K L <= T X^2` (parameter room `X=x^eps`).
Then every squared deviation is `<= (N*T*X)^2`, giving the per-`q` bound
with `X` absorbing `x^eps`. -/
theorem ac2_conditional_pointwise_bound
    {N : ℕ} [NeZero N] (F : Fin N → ℂ) (A0 : ℂ)
    (K T L X : ℝ) (hK : 0 ≤ K) (hT : 0 ≤ T)
    (hsum : ∑ a : Fin N, Complex.normSq (F a - A0)
              ≤ (N : ℝ) ^ 3 * T * L)
    (hdev : ∀ a : Fin N,
      (N : ℝ) * Complex.normSq (F a - A0)
        ≤ K * ∑ b : Fin N, Complex.normSq (F b - A0))
    (hpar : K * L ≤ T * X ^ 2)
    (a : Fin N) :
    Complex.normSq (F a - A0)
      ≤ ((N : ℝ) * T * X) ^ 2 := by
  have hNpos : (0 : ℝ) < (N : ℝ) := by
    exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne N)
  have hsum0 : 0 ≤ ∑ b : Fin N, Complex.normSq (F b - A0) := by
    exact Finset.sum_nonneg (fun b _ => Complex.normSq_nonneg _)
  have h1 : (N : ℝ) * Complex.normSq (F a - A0)
      ≤ K * ((N : ℝ) ^ 3 * T * L) := by
    exact le_trans (hdev a) (mul_le_mul_of_nonneg_left hsum hK)
  have h2 : K * ((N : ℝ) ^ 3 * T * L)
      ≤ (N : ℝ) * (((N : ℝ) * T * X) ^ 2) := by
    have hKL : (N : ℝ) ^ 3 * T * (K * L)
        ≤ (N : ℝ) ^ 3 * T * (T * X ^ 2) := by
      exact mul_le_mul_of_nonneg_left hpar (by positivity)
    calc
      K * ((N : ℝ) ^ 3 * T * L)
          = (N : ℝ) ^ 3 * T * (K * L) := by ring
      _ ≤ (N : ℝ) ^ 3 * T * (T * X ^ 2) := hKL
      _ = (N : ℝ) * (((N : ℝ) * T * X) ^ 2) := by ring
  have hNle : (N : ℝ) * Complex.normSq (F a - A0)
      ≤ (N : ℝ) * (((N : ℝ) * T * X) ^ 2) := le_trans h1 h2
  have hNle' : Complex.normSq (F a - A0) * (N : ℝ)
      ≤ (((N : ℝ) * T * X) ^ 2) * (N : ℝ) := by
    simpa [mul_comm] using hNle
  exact (mul_le_mul_iff_left₀ hNpos).mp hNle'

end Goldbach
