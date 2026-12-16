# AC2 notes index

## Current target and reductions
- `AC2_PROOF_ARCHITECTURE.md` — consolidated proof architecture, R1-R3
  remaining inputs, deterministic reductions and finite evidence.
- `AC2_RMS_TARGET.md` — correct RMS scaling `E_q<<phi^2 T log^C` and
  Gaussian-extreme `max_a|F-A0|<<sqrt(log phi) RMS x^eps`; short-height
  verification.
- `AC2_SUBGAUSSIAN_TARGET.md` — explicit exponential-moment (SG) target and
  empirical MGF proxy.
- `AC2_TYPE_III_QUANTITATIVE.md` — explicit-formula reduction, quantitative
  TIII-RMS target, and tool-loss analysis.
- `AC2_ALMOST_PERIODIC_RESONANCE.md`, `AC2_DIOPHANTINE_INPUT.md` — coherent
  almost-periodic ceiling and the needed zero-ordinate Diophantine input.
- `AC2_SHELL_MAXIMIZE.md` — numerical optimization of shell energies over L.
- `AC2_AUTOCORR_TARGET.md`, `AC2_AVG_AUTOCORR.md`,
  `AC2_A_NORM_TARGET.md`, `AC2_L1_TARGET.md`,
  `AC2_SHIFT_MAX_TARGET.md`, `AC2_SHIFT_GAUSSIAN.md` — earlier sufficient
  targets, their finite scaling, and why Cauchy/l1/pointwise routes are too
  lossy in short-height `q>>T^2`.

## Structural diagnostics (cached zeros)
- `AC2_PRIMITIVE_Q20_T200.md`, `AC2_UNIFORM_Q12_T100.md` — primitive
  conductor caching, all-character scans, window diagnostics.
- `AC2_QGROWTH_CUE_BASELINE.md`, `AC2_MOMENTS_Q43_LOGX.md`,
  `AC2_MOMENT_TAIL.md`, `AC2_PHASE_ENVELOPE.md`, `AC2_OUTLIER_PROBE.md`,
  `AC2_DFT_STRUCTURE.md` — q-growth vs CUE/Poisson, moments, outliers, DFT
  structure, dense logx behavior.
- `AC2_GRAM_PSD_STRUCTURE.md` — K is Hermitian PSD via positive Lorentzian
  kernel; effective rank full; trace bound loses phi.
- `AC2_FOURIER_FACTOR.md`, `AC2_FOURIER_TRUNCATION.md`,
  `AC2_FOURIER_AUTOCORR.md` — exact Fourier factorization, low-frequency
  truncation, fixed-xi character autocorrelation.
- `AC2_D_ENERGY_DIAG.md`, `AC2_DYADIC_SHELL.md`, `AC2_DISTANCE_DECOMP.md`,
  `AC2_C_INTERFERENCE_DECOMP.md`, `AC2_SHIFT_PROFILE.md`,
  `AC2_SHIFT_WINDOW.md` — D_q/Ddiag structure, dyadic shells, C_q offset
  decomposition, shift profile/window behavior.
- `AC2_SHORT_HEIGHT_SCALING.md`, `AC2_SHORT_HEIGHT_GAUSSIAN.md`,
  `AC2_SUFFICIENT_TARGET_LIMITS.md` — short-height q>>T behavior and
  asymptotic scaling obstructions.
- `AC2_LARGE_SIEVE_ATTEMPT.md` — attempts and obstructions for the maximal/
  local equidistribution input; absolute additive-energy loss 41-156.
- `AC2_BERNSTEIN_SHELL.md`, `AC2_LOCAL_AVG_PROOF_ATTEMPT.md`,
  `AC2_LOCAL_BERNSTEIN_LONG_L.md`, `AC2_FREQUENCY_COINCIDENCE.md` — local
  Bernstein test, long-L averaging, frequency coincidences.
- `AC2_LOGX_RESONANCE.md`, `AC2_RANDOM_LARGE_LOGX.md`,
  `AC2_SUP_T_PROBE.md` — wide/random large-logx and sup_T checks.
- `AC2_ADDITIVE_ENERGY_PROBE.md` (absolute additive-energy loss 41-156);
  zero-density check content is in `AC2_D_ENERGY_DIAG.md`; E/D ratio content
  is in `AC2_RMS_TARGET.md`.

## Earlier attempts / negative results
- `AC2_COMPLEX_AND_OFFDIAG.md`, `AC2_COHOMOLOGY_ADDITIONS.md`,
  `AC2_DECOMPOSITION_ATTEMPT.md`, `AC2_FOURIER_IBP.md`,
  `AC2_FOURIER_L2_BOUND.md`, `AC2_KOSZUL_OPERATIONS_ATTEMPT.md`,
  `AC2_MOBIUS_EXTERIOR_ATTEMPT.md`, `AC2_CROSS_FIBER_DIFFERENTIAL_ATTEMPT.md`,
  `AC2_BOUNDARY_1_3_ATTEMPTS.md`, `AC2_RH_TENSOR_ASSESSMENT.md`.
- External-method attempts: `AC2_LARGE_SIEVE_ATTEMPT.md`,
  `TYPE_III_WEAPONS_AC2.md`, `IMITATE_AC2_ANALOGS.md`,
  `RMT_HYBRID_METHODS_AC2.md`, `NONABELIAN_TOEPLITZ_AC2_ATTEMPT.md`,
  `MATH_PHYSICS_IMITATION_AC2.md`, `MATROID_THEORY_AC2_ATTEMPT.md`,
  `LANGLANDS_COUNTERPART_AC2.md`, `LANGLANDS_METHODS_AC2_TRIED.md`,
  `MAZUR_THEORY_AC2_ATTEMPT.md`, `CSY_METHODS_AC2_ATTEMPT.md`,
  `KAKEYA_DECOUPLING_AC2_ATTEMPT.md`, `FAREY_LARGESIEVE_AC2.md`,
  `LEVENT_GRH_ABSORPTION_AC2.md`, `LOGARITHM_LINEARIZATION_AC2.md`,
  `TWO_INSERTION_THETA_RS_AC2_ATTEMPT.md`.

## Current status
- Deterministic reductions Lean-verified in `lean/Goldbach/AC2RatioBound.lean`.
- Best finite-supported target: (RMS) `E_q<<phi^2 T log^C` plus (SG)
  exponential moment / residue maximum.
- Remaining analytic gaps: (i) Type III / RMS second-moment bound
  `sum_{q<=Q}E_q << Q^3 T log^C`; (ii) maximal/local equidistribution of
  dense zero-pair frequency sums plus a Diophantine/equidistribution input
  for almost-periodic zero-ordinate linear combinations.  No proof yet.
