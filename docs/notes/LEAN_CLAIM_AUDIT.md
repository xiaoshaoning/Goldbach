# Lean claim audit for `goldbach_full`

Requirement: every project-original statement in `goldbach_full` should be
Lean-verified, leaving only analytic conditions/cited inputs.

## Current Lean-verified deterministic claims

| Paper claim/step | Lean theorem(s) | File |
|---|---|---|
| Incidence model `S2=pair sum = D+OffPair` | `S2_eq_pair_sum`, `S2_eq_D_add_OffPair` | Deterministic.lean |
| Random-sign expectation `E S2 = D` | `sum_signed_S2_eq_card_mul_D` | Deterministic.lean |
| Pointwise `(AB*)` => `S2 <= C D` | `S2_le_of_pointwise` | Deterministic.lean |
| Transfer positivity | `positivity_of_transfer`, `transfer_positivity` | PaperSkeleton/Arguments |
| Goldbach/twin existence from positive weighted sum / transfer | `goldbach_of_positive_weighted_sum`, `goldbach_from_transfer`, `twin_of_positive_weighted_sum`, `twin_from_transfer` | Arguments.lean |
| QY fraction equality parameterization | `qy_fraction_parameterization` | PaperSkeleton/Arguments |
| Determinant gcd split `gcd(k,d)|h` | `gcd_dvd_shift_of_det`, `determinant_gcd_split` | PaperSkeleton/Arguments |
| Exact-degree rational `R=112` | `exact_degree_factor_112`, `worst_case_R_actual` | PaperSkeleton/GaloisResults |
| Exact-degree E1/E2 sum `56/19`, divide by `1/38` ->112 | `worst_case_R_from_E_bounds` | FullClaims.lean |
| Required gcd saving `29/100` | `gcd_required_of_R_le_5049_50`, `gcd_saving_required`, `gcd_29_100_gives_R_10098` | FullClaims/GaloisResults |
| `R=101` insufficient; `R=5049/50` sufficient rational check | `threshold_R101_too_large`, `threshold_R_5049_50_sufficient`, `rational_threshold_75353` | FullClaims/GaloisResults |
| Residual prime counts `4497+13+2+1+1+1=4515` | `residual_prime_counts`, `residual_total_4515` | Arguments.lean |
| Abelian cyclotomic conjugacy classes are singletons | `conjugacy_trivial_of_commGroup` | GaloisResults.lean |
| Finite twisted Euler product `∏(1-χ(p))=Σμ(d)χ(d)` | `twisted_euler_product_finite` | CohomologyFrobenius.lean |
| Twisted shift eigenvalue relation | `crosscut_shift_eigen` | CohomologyFrobenius.lean |
| `D T_p = p T_p D` | `D_shift_comm` | CohomologyFrobenius.lean |
| `T_p^2=0` in squarefree exterior sector | `shift_twice_zero` | CohomologyFrobenius.lean |
| Final positivity/error step of transfers | `positivity_of_transfer` | PaperSkeleton.lean |

## Project-original analytic statements not yet formalized in Lean

These are genuine analytic arguments/results of the paper, not external
conditions. Formalizing them in Lean would require substantial developments
(complex analysis/Euler products over F_q[t], etale cohomology/Deligne
purity, analytic number theory estimates):

1. **Euler-product lemmas FF-Lemmas 1--3** (Appendix A): infinite Euler
   products and holomorphic continuation estimates.
2. **FF transfer identifications** (Theorem 2.2 proof): prime-power
   contribution, truncation tail, Cauchy--Schwarz error estimate, evaluation
   of `S1`, `S2` decomposition from FF-EH/FF-dEH.
3. **Twin FF-EH^h_mu proposition** (Appendix B): degree slicing and
   application of SS22 Cor. 6.1; relies on cited SS22 analytic input.
4. **Short/long-divisor slicing** (Appendix C): analytic q-condition,
   summation estimates and power saving for FF-dEH.
5. **Exact-degree discriminant-radical bound** (Appendix D): polynomial
   Wronskian degree and radical/gcd manipulation; only rational specialization
   is Lean-verified, not the polynomial-degree proof.
6. **Cohomology crosscut infinite Euler products**:
   `rho_s(V)=1/zeta(s)` and `rho_{s,chi}=1/L(s,chi)` are infinite products;
   Lean verifies the finite twisted Euler-product identity only.
7. **Uniqueness/nonexistence statements** (no finite-dimensional Galois trace
   for mu, no finite-conductor pure sheaf, no small-model/Betti bound,
   small-model obstruction under tensor geometry): meta-mathematical/no-go
   claims, not formalizable without a full formalization of the relevant
   categories/analytic bounds.
8. **Cited external theorems** (SS22, Bagshaw, KLM, GRH, Li--Liu, Alpoge--
   Furman): conditions/external inputs, explicitly excluded from Lean proof.

## Verdict

All deterministic algebraic, combinatorial, rational-arithmetic and final
inference steps are Lean-verified. The analytic theorems and no-go statements
listed above are not currently Lean-proved; they cannot honestly be marked
as machine-verified. A complete Lean formalization of the paper's analytic
core would be a major separate formalization project.

## Slice Betti combinatorial formulas (`SliceBetti.lean`)

- `sliceBetti d D = Nat.choose (d-2) D`.
- `slice_betti_step`: `C(n+1,k+1) - C(n,k) = C(n,k+1)` (Lean-verified).
- `slice_betti_top`: `sliceBetti d (d-1)=0` for `d>=2` (Lean-verified).
- `slice_betti_near_top`: `sliceBetti d (d-2)=1` (Lean-verified).
Conditional analytic inputs not formalized: Bertini irreducibility of
node curve, local rank-one reflection/transvection lemma, vanishing
horizontal invariants, and the trace-cancellation target `TRACE(d)`.

**UPDATE:** The formula `sliceBetti d D = C(d-2,D)` in `SliceBetti.lean`
is now known to fail for actual slice cohomology at `D=4,d=7` (observed
rank 3, formula predicts 5).  The Lean theorems remain valid as
combinatorial identities/conditional recurrence, but must not be cited
as the actual Betti formula until a corrected rank formula is proved.

## Twin threshold optimization (`TwinThreshold.lean`)

Lean-verified rational-arithmetic claims:
- parameter constraints for
  `theta' = 476635/1000000`, `theta = 523366/1000000`, `c' = 1/1000000`;
- `M1,M2 <= 846/10`;
- Cor. 6.1 factor `(2 e M)^2 < 211540` using rational upper bound
  `e < 271828/100000 = 2.71828`;
- Bagshaw factor `e^2 ((10-theta)/(10-19theta))^2 < 211540`;
- combined theorem `twin_threshold_211540`.
Analytic input kept as condition: the rational bound `e < 271828/100000`
and the analytic derivation of Prop. h-twin/Cor. 6.1 remain external to Lean.

## AC2 ratio-character bound (`AC2RatioBound.lean`)

Lean-verified finite-dimensional inequalities:
- `complex_normSq_sum_le_card_mul_sum`: for complex `f` on a finite set,
  `normSq(sum f) <= card * sum normSq(f)`.
- `ac2_ratio_character_bound`: for `K : Fin N -> Fin N -> Complex`,
  `A_s = sum_i K i (cycShift s i)`, unit-modulus `z a s`, and
  `F_non = sum_{s != 0} z a s A_s`,
  `normSq(F_non) <= N^2 * sum_{s != 0} sum_i normSq(K i (cycShift s i))`.
This formalizes the deterministic implication
`max_a |F_a| <= phi(q) * ||K_off||` (up to the `A_0` main term and square
root), with analytic hypotheses `||K_off||` and the zero-pair character
interpretation remaining external.

- `lean/Goldbach/AC2RatioBound.lean`: `ac2_deviation_normSq_le_sum` verifies deterministic `normSq(F a - A0) <= sum_b normSq(F b - A0)` (second-moment-to-max step); the arithmetic bound on the summed second moment is an external condition.

- `lean/Goldbach/AC2RatioBound.lean`: `ac2_ratio_l1_bound` verifies deterministic `norm(sum z_s A_s) <= sum norm(A_s)` for unit character values; the bound on L1 is an external condition.

- `lean/Goldbach/AC2RatioBound.lean`: `ac2_summed_maxdev_bound` verifies finite averaged-moduli Cauchy step `(sum m)^2 <= N sum S` from `m^2 <= S`; arithmetic `S_q` bound is an external condition.

- `lean/Goldbach/AC2RatioBound.lean`: `ac2_mgf_max_bound` verifies deterministic exponential-moment-to-maximum step; the MGF bound (SG) is an external analytic condition.

- `lean/Goldbach/AC2RatioBound.lean`: `ac2_autocorrelation_bound` verifies deterministic DFT/autocorrelation bound `normSq(sum z_s A_s) <= sum_h ||R_h||` for unit additive character z; the arithmetic size bound on `R_h` is external.

- `lean/Goldbach/AC2RatioBound.lean`: `ac2_conditional_endpoint_bound` verifies final algebra `M<=NTX` from `E<=N²TL`, `M²<=KE`, `KL<=TX²`; analytic RMS/MGF inequalities external.

- `lean/Goldbach/AC2RatioBound.lean`: `ac2_conditional_pointwise_bound` verifies pointwise `normSq(F a-A0) <= (NTX)^2` from RMS sum bound, normalized MGF pointwise bound, and `KL<=TX²`; analytic hypotheses external.
