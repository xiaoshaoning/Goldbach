# Formalization status and plan (S2 off-diagonal / Lemma BC)

Updated status: the **deterministic skeleton is now formalized in Lean
4.36/Mathlib** at `lean/Goldbach/Deterministic.lean` (compiled with
`cd /d/Lean/verify && lake env lean D:/math/Goldbach/lean/Goldbach/Deterministic.lean`,
exit 0).  The analytic estimate `S2(F,e) <= n^C D(F,e)` remains open; what
is formalized is the abstract finite incidence model and its deterministic
implications.

## Deterministic statements already suitable for Lean

1. Incidence/Gram identity: for squarefree `k` of degree `e` and
   `w(x)=Lambda(x)mu(F-x)`, define `B_{k,x}=1_{k | F-x}`; then
   `S2 = sum_k |sum_x B_{k,x} w(x)|^2 = ||B w||^2 >= 0`.
2. Diagonal identity: `D = sum_x w(x)^2 # {k : k | F-x}` and
   `S2 = D + Off`.
3. Random-sign expectation: for independent signs `s_x in {+1,-1}`,
   `E[(sum_x s_x B_{k,x} w(x))^2] = sum_x B_{k,x}^2 w(x)^2 = sum_x
   w(x)^2 B_{k,x}`, hence `E[S2(signs)] = D`.
4. Divisor bound: `# {k monic degree e : k | y} <= tau(y) <= q^{o(deg y)}`
   (function-field divisor bound), giving `D << q^{n+o(n)}` from
   `sum_x Lambda(x)^2 << q^{n+o(n)}`.

These are finite/algebraic and could be formalized once the project's
function-field `mu`/`Lambda` API is fixed.

## Missing prerequisites for the analytic theorem

- Mathlib currently has no ready-made API for monic-polynomial von Mangoldt
  `Lambda` and Mobius `mu` over `F_q[t]`, nor the function-field divisor
  bound, nor the Sawin/Sawin--Shusterman squarefree-progression estimates.
- The core inequality `S2 <= n^C D` requires a new analytic two-point
  Chowla/incidence-matrix estimate; its proof is the missing input.
- Formalizing an unproved asymptotic statement is not useful; Lean/Coq can
  verify the deterministic lemmas above and the final deduction once the
  analytic estimate is supplied as a theorem/hypothesis.

## Target Lean statement (informal)

    theorem S2_le_nC_D (p : Nat) [Fact p.Prime] (hp : p ≠ 2)
        (F : Polynomial (ZMod p)) (hF : F.Monic) (e : Nat) :
        Exists C : Nat, S2 p F e <= (deg F)^C * D p F e

with `S2`, `D` defined from `mu`, `Lambda` over `Polynomial (ZMod p)`.
No such proof is currently claimed.

## Exact conditional Lean skeleton for (AB-star)

The following is a non-compiled skeleton using a conceptual API for
monic polynomials over `F_q` (replace `Poly`/`mu`/`Lambda` with a concrete
Mathlib development once available):

```lean
-- Hypotheses: p prime, q = p^r odd, theta' in (0,1/2), C : Nat.
-- F : Poly, F.Monic, n = F.natDegree, e <= theta' * n.
-- Mbelow n := monic polynomials of degree < n.
-- K F e := {k : Poly | k.Monic ∧ k.natDegree = e ∧
--            mu k ^ 2 = 1 ∧ IsCoprime k F}
-- W F k := ∑ x ∈ Mbelow n with x ≡ F [mod k], Lambda x * mu (F - x)
-- D F e := ∑ x ∈ Mbelow n, (Lambda x * mu (F-x))^2 *
--            (K F e).filter (fun k => k ∣ F - x) |>.card

def ABStar (C : Nat) : Prop :=
  ∀ (F : Poly), F.Monic → ∀ (e : Nat),
    1 ≤ e → 2 * e ≤ F.natDegree →  (* e ≤ theta' n, with theta'<1/2 *)
    (K F e).Nonempty →
    ∀ k ∈ K F e,
      ((K F e).card : Int) * W F k ^ 2
        ≤ (F.natDegree : Int) ^ C * D F e

theorem S2_le_of_ABStar {C : Nat} (h : ABStar C)
    (F : Poly) (hF : F.Monic) (e : Nat)
    (he1 : 1 ≤ e) (he2 : 2 * e ≤ F.natDegree)
    (hK : (K F e).Nonempty) :
    S2 F e ≤ (F.natDegree : Int) ^ C * D F e := by
  -- S2 F e := ∑ k ∈ K F e, W F k ^ 2
  -- Sum h F hF e he1 he2 hK over k ∈ K F e, then cancel (K F e).card > 0.
  sorry
```

The `sorry` marks the missing analytic input `h : ABStar C`; the
deterministic identities `S2=D+Off`, `D=E_random[S2]`, and the finite
summation implication above are formalizable independently of the open
analytic estimate.

## Compiled Lean skeleton (`lean/Goldbach/Deterministic.lean`)

Formalized over an abstract finite incidence model (`α` points, `κ` moduli,
`inc : κ → α → Bool`, weights `w : α → ℝ`):

- `W inc w k = ∑ x, if inc k x then w x else 0`;
- `D inc w = ∑ x, w x^2 * #{k : inc k x}`;
- `S2 inc w = ∑ k, (W inc w k)^2`;
- `Kpair inc x y = #{k : inc k x ∧ inc k y}`;
- `OffPair inc w = ∑ x ∑ y∈univ.erase x, w x w y Kpair x y`.

Proved without `sorry`:
1. `S2_eq_pair_sum : S2 inc w = ∑ x ∑ y, w x w y Kpair x y`;
2. `S2_eq_D_add_OffPair : S2 inc w = D inc w + OffPair inc w`;
3. `S2_le_of_pointwise`: if `0 < |κ|` and for every `k`,
   `|κ| * (W k)^2 ≤ C * D`, then `S2 ≤ C * D`.
4. `sum_sign_mul`: sign orthogonality over `α → Bool`,
   `∑ s, sgn(s x) * sgn(s y) = if x=y then |α→Bool| else 0`.
5. `sum_prod_fun`: finite product-sum factorization over `α → Bool`.
6. `sum_signed_S2_eq_card_mul_D`: random-sign expectation identity
   `∑ s, S2(signed w) = |α→Bool| * D`.

The theorem `S2_le_of_pointwise` is the exact deterministic `(AB-star) ⇒ S2 ≤ C D`
summation step.  Its hypothesis is the analytic input; no analytic
estimate is proved in Lean.  The random-sign expectation identity is now **also formalized**:
`sum_signed_S2_eq_card_mul_D :
  ∑ s : α → Bool, S2 inc (fun x => sgn (s x) * w x)
    = |α → Bool| * D inc w`.
The proof uses finite-group sign orthogonality (`sum_sign_mul` and
`sum_prod_fun`) in the abstract incidence model.
The polynomial-ring/reciprocal scalar-line identity and the explicit
`F_q[t]`/`μ`/`Λ` constructions remain documented/probed in Python but not
yet formalized (they require developing a polynomial-ring `μ`/`Λ` API or
a finite-group Dirichlet-character API in Mathlib).

Compile check:
```
cd /d/Lean/verify
lake env lean D:/math/Goldbach/lean/Goldbach/Deterministic.lean
```
(current output: no errors, exit 0).

