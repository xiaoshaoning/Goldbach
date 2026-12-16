# Lean 4 formalizations of the 2026 two-point correlation results

Checked 2026-12-15.  Local Lean 4.36.0 + Mathlib (/d/Lean/mathlib4; same dir
as /d/lean/mathlib4) is installed; the algebraic Basic.lean block has been
transferred to `lean/OAI/NumberTheory/TwoPoint/Basic.lean` (with
`noncomputable` added for Lean 4.30) and compiles:

    cd /d/Lean/mathlib4 && lake env lean \
       /d/math/Goldbach/lean/OAI/NumberTheory/TwoPoint/Basic.lean

The full OpenAI library is not built here (it pins Lean v4.34.1 and ~25 git
dependencies incl. Mathlib); only the algebraic identities and the
`LiouvilleLogSaving` statement are locally type-checked.

## OpenAI, Ordinary two-point correlations (family 007)

- Repository: github.com/openai/math, commit fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb,
  Lean toolchain leanprover/lean4:v4.34.1.
- Files: `lean/OAI/NumberTheory/TwoPoint/Statements.lean`,
  `Main.lean`, `QuantitativeAffineTransfer.lean`, `Basic.lean`,
  `PretentiousDistance.lean`, `PublishedInputs.lean`; docs `lean/docs/007.md`.
- Statements (verbatim defs):
  - `LiouvilleLogSaving :=
       ∃ c : ℝ, 0 < c ∧ ∀ a₁ a₂ b₁ b₂ : ℕ, 0 < a₁ → 0 < a₂ →
         a₁*b₂ ≠ a₂*b₁ → ∃ C : ℝ, 0 < C ∧ ∀ X : ℝ, 3 ≤ X →
           ‖affineSum liouville liouville a₁ a₂ b₁ b₂ ⌊X⌋₊‖
             ≤ C * X / (Real.log X)^c`.
  - `BinaryCorrectedElliott` and `AffineCorrectedElliott` as in the paper.
- `Main.lean` proves `liouvilleLogSaving`, `binaryCorrectedElliott`,
  `affineCorrectedElliott` from `mrtLiouvilleShortInput` / `mrtShortExponentialInput`
  (MRT short-interval inputs, imported from `ShortIntervals.MRTInputsTheorem`).
- Quantifier order matters for us: `∃ C` comes AFTER the fixed coefficients
  `a₁,a₂,b₁,b₂`, and `QuantitativeAffineTransfer.lean` has
  `∀ h l b, 0<h → 0<l → ∃ C ...` — i.e. the formalization explicitly has NO
  uniformity in the shift/coefficients/modulus, consistent with the paper's
  caveat.  So even the proved Lean theorem cannot be used at growing shift N
  or growing modulus k.
- Affine transfer identity proved in Lean:
  `liouville_affine_dilation` and `liouville_affine_sum_endpoints_all`
  implement λ(a1 n+b1)λ(a2 n+b2) = λ(l)λ(ln+c0)λ(ln+c0+h) and the endpoint
  identity (quantitative/08-affine.tex).

## Li--Liu spectral hypotheses (external Lean claims)

- Fu (github.com/RaymondVoldemortFu/li-liu-spectral-hypotheses-lean, commit
  56090686): local_GRH, not_R, criteria for S (`some_actual_S_iff` etc);
  machine-checked only per Shoal tracker.
- Meng (github.com/whenpoem/li-liu-spectral-hypotheses): 34 formalized core
  identities/inequalities plus interval-arithmetic certificates for
  ‖T_N‖>δ_N at N=2^15..2^18.
- Zhou (github.com/subfish-zhou/goldbach-lean): Lean formalization of the
  Li--Liu implications GRH+S/R => prime pairs (constant may depend on h).

## Transfer decision

For our Z-side gap analysis we need only the *quantified* statements of the
OpenAI theorem (fixed affine forms, fixed modulus, absolute c, no uniformity).
The Lean definitions confirm that reading; no local port of the Lean code is
needed.  If a uniform-in-growing-coefficients statement ever appears, it would
have to be a new theorem, not a re-reading of this formalization.

## Our full-paper deterministic arguments (2026-12-16)

- `lean/Goldbach/Deterministic.lean`: incidence model (S2 pair expansion,
  diagonal/off-diagonal split, random-sign expectation, pointwise Cauchy).
- `lean/Goldbach/PaperSkeleton.lean`: transfer positivity, QY fraction
  parameterization, determinant gcd split, exact-degree rational 112.
- `lean/Goldbach/Arguments.lean`: GoldbachRep/TwinRep, positive weighted sum
  -> representation, combined transfer -> existence chains,
  major-arc exponent saving 5/19, and machine-checked residual prime counts
  (4497+13+2+1+1+1=4515 via native_decide).

All deterministic arguments are Lean-verified; analytic conditions (GRH, AC2,
EH_Lambda, twisted EH_mu, Bagshaw/SS22 estimates) remain hypotheses.
