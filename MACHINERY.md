# Machinery-first entry point

The central object of this repository is the **machinery**, not Goldbach or
twin primes themselves: Goldbach and twin primes are applications ("eggs")
of the cohomological/homological/tensor tools ("the hen").

## Core machinery

1. **Finite-field 'etale/Weil cohomology**
   - discriminant/Kummer sheaf, Frobenius purity, Stickelberger identity
     `mu(f) = chi_2(Disc f)`, linear-forms estimates.

2. **Invented function-field Möbius incidence cohomology**
   - divisor order complex `Delta(P_f)`, chain complex
     `C_j(Q)=direct sum_{h in M_D} C~_j(Delta(P_{Q-h}))`;
   - Stickelberger/crosscut map to the discriminant sheaf;
   - divisor-switching and affine-fibration recursions;
   - `t`-adic/reciprocal reduction to `G=(F_q[t]/t^L)^x=H x U` and the
     Witt-vector/Artin--Schreier--Witt character layer (`B(R)`,
     `c_d(Lambda)=[z^d]1/L(z,Lambda)`);
   - **new coprime-restricted local complex** `C(f;k)` modelling
     `mu(f) 1_{(f,k)=1}`.

3. **Integer incidence/exterior homology and twisted cyclotomic model**
   - order complex Euler characteristic `mu(n)`, exterior algebra
     `Lambda^*(V)`, prime suspension `T_p`, grading `D=q d/dq`, crosscut
     `rho_s([m])=m^{-s}`;
   - twisted model `C_{Z,q}=Lambda^*(V) tensor Q[G_q]^∨`, character
     orthogonality, `1/L(s,chi)` crosscut and fixed-`q` Frobenius absorption.

4. **Tensor geometry and analytic/compression structures**
   - placed-tensor functionals `H,J,P`, adelic product formula, excess vs
     multiplicity square-root barrier;
   - explicit formula, Weil-form finite compression/Gabor/Farey methods,
     Dwork--Cartier structures.

## New mathematical targets (see `docs/notes/NEW_COHOMOLOGY_PRODUCTS.md` and `docs/notes/RESEARCH_TARGETS_AND_COUNTEREXAMPLES.md`)

- Coprime-UABS and relative-vanishing estimate for the local complex
  `C(f;k)` (repairs/extends Lemma BC);
- Uniform slice Betti/small-model conjecture for the fixed-high-coefficient
  discriminant slice;
- Uniform Witt-character `L^infinity`/growing-conductor average
  (proved for bounded conductor `L<=L0`, in particular `L<=p`; growing `L`
  open -- see `docs/notes/WITT_BOUNDED_CONDUCTOR_THEOREM.md`);
- Glued cross-`h` family complex for the slice;
- Extensions to higher-genus function fields, Dedekind domains,
  multivariate polynomial rings, and multiple linear forms.

## Verification

- Python probes: `scripts/ff_local_complex_probe.py` (1926 pairs in
  `F_3[t], F_5[t]`, chain homology/Euler, 0 mismatches),
  `scripts/ff_family_complex_probe.py` (slice chain/homology/Euler
  compression ratios and coprime local complex tables),
  `scripts/ff_glued_complex_probe.py` (naive glued-family poset tests),
  `scripts/ff_cech_mv_probe.py` (exact Čech resolution expansion factors),
  `scripts/ff_two_fiber_mv_probe.py` (two-fiber MV common-divisor probe),
  `scripts/ff_cross_differential_probe.py` (toy non-topological cross-fiber
  chain map),
  `scripts/ff_coeff_fourier_probe.py` (coefficient-space translation/Fourier
  obstruction probe),
  `scripts/ff_fiber_matching_probe.py` (fiber-homology arithmetic matching
  probe),
  `scripts/ff_discriminant_degree_probe.py` (low-D discriminant degree
  checks), `scripts/ff_slice_projection_probe.py` (slice projection
  degree checks), `scripts/ff_braid_sign_betti_probe.py` (full braid
  space sign-isotypic Betti probe),
  `scripts/ff_witt_conductor_probe.py` (conductor stratification of the
  Witt-character layer),
  `scripts/ff_witt_fourth_probe.py` (fourth-moment/kurtosis probe),
  `scripts/general_ufd_local_complex_probe.py` (multivariate F_3[x,y]
  extension of the local complex),
  `scripts/elliptic_curve_machinery_probe.py` (elliptic-curve Frobenius /
  Hasse checks),
  `scripts/elliptic_affine_ideal_probe.py` (affine elliptic-curve ideal
  zeta/Mobius and class-group checks),
  `scripts/elliptic_class_character_probe.py` (class-group character
  twisted Hecke/Mobius and Fourier inversion probe),
  `scripts/ff_coprime_uabs_probe.py` (finite Coprime-UABS scaling probe).
  `scripts/ff_aoki_check.py`, `scripts/ff_universality.py`,
  `scripts/tadic_character_probe.py`, etc. (see `ENFORCERS.md`).
- Lean 4 files in `lean/Goldbach/`:
  - `FFLocalComplex.lean` — Euler characteristic of `C(f;k)`;
  - `FFInventedCohomology.lean` — finite-character orthogonality/Fourier
    inversion and scalar-line identities;
  - `CohomologyFrobenius.lean` — twisted Euler product, `D T_p=pT_pD`,
    `T_p^2=0`;
  - `Deterministic.lean` — incidence `S2=D+OffPair`, random signs, Cauchy;
  - `Arguments.lean`, `PaperSkeleton.lean`, `GaloisResults.lean`,
    `FullClaims.lean` — transfer/positivity, QY/gcd, thresholds and
    rational arithmetic.

## Further analysis notes

- `docs/notes/ELLIPTIC_CURVE_MACHINERY.md` — elliptic-curve Frobenius,
  affine ideal zeta/Möbius, class-group characters, BSD analysis.
- `docs/notes/BSD_COHOMOLOGY_ANALYSIS.md` — why BSD needs rank-2
  Selmer/regulator/period/Sha data beyond this model.
- `docs/notes/NUMBER_FIELD_GOLDBACH_EVIDENCE.md` — number-field local
  obstructions and finite evidence.
- `docs/notes/WITT_BOUNDED_CONDUCTOR_THEOREM.md` — proved bounded-conductor
  T2 theorem.
- `docs/notes/RESEARCH_TARGETS_AND_COUNTEREXAMPLES.md` — targets T1–T3 and
  counterexamples C1–C4.
- `docs/notes/GALOIS_GROUP_ACTION_INVESTIGATION.md`,
  `FF_GALOIS_IMPROVEMENTS.md`, `TENSOR_FROBENIUS_CANDIDATES.md`,
  `Z_COHOMOLOGY_FROBENIUS_ABSORPTION.md` — Galois/Frobenius/cohomology
  analyses.

## Papers

- `docs/paper/cohomology_theories.pdf` — survey of all models;
- `docs/paper/goldbach_full.pdf` — self-contained full paper including
  detailed cohomology chapters and appendices;
- `docs/paper/ff_goldbach_note.pdf` — function-field Goldbach/twin note;
- `docs/paper/z_progress.pdf` — Z-side status report.

Goldbach/twin applications are documented as consequences/obstructions of
the machinery in `docs/notes/NEW_COHOMOLOGY_PRODUCTS.md` and the papers.
