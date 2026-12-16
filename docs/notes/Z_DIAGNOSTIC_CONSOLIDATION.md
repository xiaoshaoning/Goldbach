# Z-side diagnostic consolidation and fresh-target decision

## What was tried and ruled down

1. **Twin Type II weighted LWW/QY finite model**
   - `qy_r_cauchy_probe`: `Qr_signed/Qr_abs≈0.03–0.07`;
     `T3W²/(R·Qr)≤0.146` (sign-preserving cancellation works).
   - `qy_matrix_operator_probe` / `qy_rank1_mode_probe`: `M=GGᵀ` is
     PSD and nearly rank 1; top two modes carry ~99.8% of `Qr` for
     N=5000, but the top mode is an arithmetic band-divisor subset
     (`a=77,91,119=7*11,7*13,7*17`), not smooth.
   - Scaling to `N=20000,K≤320` and `qy_split_subspace_probe`: fixed
     subspace `S={77,91,119,1001,1309,1547,17017}` carries ~97–99% of
     `Qr` and essentially all `T3W`; residual signed/abs remains
     `<5e-5`.
   - `qy_smooth_k_probe` (tent cutoff) and `qy_large_scaling_probe`:
     main/N oscillates with `K` and changes sign at N=160k; simplified
     fixed-band model not asymptotically stable.
   - Type I/divisor-switching attempt for fixed `a` gives congruences
     modulo `lcm(d,k)≤N·K`, i.e. the growing-modulus Kloosterman gap.

2. **Farey-averaged twisted-mu / average Chowla route**
   - `twisted_mu_farey_moment_probe`: `A(Q)/(Q²Y)≈0.182–0.186`,
     matching diagonal `18/π⁴=0.18478`; off-diagonal error small.
   - `twisted_mu_farey_error_probe`: `|Err|/(Q²Y)` ≤0.011 for
     Y=10k–40k, sign varies; exact expansion
     `Err=Σ_h C(h) w_Q(h)` with `C(h)=Σ_n μ(n)μ(n+h)`.
   - `farey_ramanujan_weight_probe`: `max|w_Q|≈419≈2.6Q`,
     rms≈0.50Q, mean≈0.35Q for Y=20k,Q=161.
   - Classical Farey large sieve gives only constant `O(Q²Y)`, not
     diagonal constant/log saving; averaged absolute Chowla gives
     `Q Y²/L^C`, short of target `Q²Y/L^A` by `Y/Q≈Y^{0.52}`;
     Cauchy needs four-point μ correlation (not available).

3. **AC2 / C2^strong**
   - Existing finite character probes (`ac2_*`) show normalized
     second moments small at log x≥2, but sharp-`T` boundary smoothing
     obstruction `φ(q)²H` and off-diagonal short-window `Λ×Λ` pair
     correlation remain unproved.

4. **Growing-denominator twisted μ**
   - FFT probe Y=20k primes q≤997:
     max|S|/√Y≤2.64, RMS/√Y≤0.89; `max/√(qY)` decreases.
     Consistent with square-root cancellation, not Davenport `Y/L^A`;
     pointwise uniform proof absent.

## Fresh target decision

Choose **AC2/C2^strong sharp-`T` maximal estimate** as the next active
Z-side target.  Finite data already support small normalized moments;
the concrete missing step is a maximal/dyadic-block estimate that
bypasses the `φ(q)²H` boundary loss.  First concrete work:
- test dyadic/Gabor multi-scale averaging on the existing character
  data and formulate a blockwise `C2^strong` inequality;
- if no maximal mechanism appears, stop finite AC2 tuning and pivot to a
  different independent problem.

Deterministic/combinatorial already Lean-verified remains in
`lean/Goldbach/*.lean`; analytic conditions stay in
`LEAN_CLAIM_AUDIT.md`.
