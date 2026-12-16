# Programme to attack the Twin Type II analytic gap

Target:
    T3W = sum_{k<=K,m} mu(m)log m A(km-h)W(km-h) <<_A N/L^A
    (K=N^{theta'}, fixed h, any fixed A>0 or any negative log saving),
equivalently the sign-preserving determinant/QY term
    sum_{km-d*ell=h,k<=K} mu(m)log m mu(d)c_V(ell)W(d*ell).

We initiate two complementary analytic tracks plus finite diagnostics.

## Track A: Circle method / spectral Kloosterman on the determinant

Start from the exact equation km-d*ell=h and write the indicator via
additive characters mod q/continuous θ:
    T3W = int e(-h theta)
       [sum_{k<=K,m} mu(m)log m e(theta k m)]
       [sum_{d,ell} mu(d)c_V(ell)W(d*ell) e(-theta d*ell)] dtheta.
Both brackets are bilinear product exponential sums with Mobius weights.

Tasks:
1. **Major arcs theta=a/q, q small polylog:**
   - Reduce e(a k m/q) modulo q; use
     m≡m_0 mod q/gcd(k,q) and character/AP decomposition.
   - Apply GRH/pointwise twisted-Mobius AP bounds (we have
     |sum mu(m)psi(m) in AP mod q| << sqrt(x)log^3, uniform q<=x^{O(1)})
     or BV for mu to evaluate/save on major arcs.
2. **Minor arcs:**
   - Need new bilinear cancellation for sum_{k,m} mu(m)logm e(theta k m)
     and sum_{d,ell} mu(d)cV(ell)W(d*ell)e(-theta d*ell).
   - Classical tools: Vaughan identity/Type I-II, van der Corput, Weil
     bounds for complete rational sums, large sieve in k/m.
   - At rational theta=h_f/k_f with large k_f, the phase is additive in
     product km; after fixing k, a linear exponential sum in m with
     Mobius weight at frequency theta*k/Q. Diophantine approximation and
     a bound for Mobius exponential sums at rational frequencies with
     growing denominator are required; this is the main new analytic
     input (Mobius in exponential sums beyond fixed/small denominators).
3. **Boundary/cutoff k<=K:**
   - Dyadic split K0<=k<=2K0; include cutoff in coefficient.
   - Avoid termwise summing K pairs: keep k as variable in the
     bilinear/Kloosterman estimate.

## Track B: Weighted LWW QY/operator adaptation

Use LWW Prop4.2 structure with:
- LWW product variables mn ↔ our product D=d*ell or km,
- LWW band denominators a,b ↔ our summed denominators k,k'<=K,
- shift 2 ↔ fixed h.

Tasks:
1. State and attempt weighted operator moment estimate (Prop4.6 analogue)
   for the coefficient ranges k,k'<=K with bounded coefficients 1_{k<=K}.
2. Replace LWW prime-tuple/primitive-vector congruence structure by:
   - dyadic k blocks,
   - large-sieve/moment operator in k,k',
   - the Mobius signs on factor variables d,m.
3. First test: Prop4.6 analogue for dyadic denominator blocks; see whether
   row-sum/position estimates can tolerate a coefficient block of size K
   or whether they require polynomial-loss factors.

## Track C: Modular-symbol/Eisenstein boundary + tensor local bookkeeping

- Modular-symbol/Eisenstein cohomology models the determinant-preserving
  SL2 moves and the large truncation boundary (finite graph probes:
  43% boundary in unconstrained box; constrained rough box disconnected).
- Tensor/adelic local labels handle primes dividing k,k',h,d,ell and
  roughness/gcd with major-arc modulus k_f (gcd splitting already solved).
- Need a boundary estimate for the sharp cutoff k<=K, and a signed/bilinear
  functional to couple the Mobius parity; currently missing.

## Track D: Finite diagnostics (already started)

- t3w_signed_truncation_probe / scaling: strong mu cancellation
  (Signed/Abs down to ~5e-5 at N=8000,theta=.48).
- qy_r_cauchy_probe: QrSigned/QrAbs ~0.03-0.07, sign preservation works.
- qy_matrix_operator_probe: M=GG^T PSD large norm, so simple matrix norm
  insufficient.
- t3w_perk_cancellation_probe: cancellation occurs both within and across k.
- sl2 determinant graphs: unconstrained cycles/boundary; constrained graph
  disconnected.
Next diagnostics: finite Fourier/Kloosterman sums for the circle-method
brackets at small q and dyadic k; measure major/minor arc contributions
and test diophantine-frequency decay.

## Immediate feasibility checks

1. Does GRH/BV for mu in AP give enough control on major arcs q polylog to
   leave a genuine minor-arc cancellation problem? Estimate exponent.
2. Does the minor-arc exponential sum over mu at frequency theta k (with k
   variable up to K) have any known bound beyond trivial? Check
   classical estimates for Σ mu(n)e(α n) (rational/irrational α, GRH).
3. Can the LWW operator moment bound be extended to arbitrary bounded
   coefficient sequence on k<=K by a large-sieve/Cauchy argument, or does
   it inherently lose K?

This programme initiates the needed analytic directions; no proof yet.

## Finite operator-moment recheck (steps 1-3)

### Step 1: sign-preserving r-Cauchy and matrix moment
Ran `qy_r_cauchy_probe.py` (N=10000) and `qy_matrix_operator_probe.py`
(N=5000):
- `Qr_signed/Qr_abs` = `0.044, 0.061, 0.072, 0.060, 0.026` for
  K=10,20,40,80,160: sign-preserving Cauchy cancellation holds at
  ~3-7%.
- `T3W^2/(R*Qr)` = `0.061..0.146` in this range, so the `r`-Cauchy
  route loses only a moderate factor, not the full polynomial loss.
- However the operator matrix `M=GG^T` is positive semidefinite with
  nearly rank-one spectrum (`spectral_radius ~ 0.97 ||M||_F`,
  eigenvalues essentially one positive mode and zeros); naive
  operator-norm/row-sum bounds cannot capture the signed cancellation.
  Need a signed/oscillatory estimate or an explicit decomposition of
  the dominant mode, not a spectral-norm bound.

### Step 2: minor-arc/Kloosterman target
The minor-arc requirement remains a bilinear exponential-sum bound for
`km-dℓ=h` with Möbius weights at rational frequencies of growing
denominator `q~N^{θ'}`.  Classical Kloosterman/Weil bounds apply to
complete sums in the modulus; after fixing `k` the `m`-sum is a
Möbius-twisted linear exponential sum at frequency `θ k`, for which only
Davenport `N/L^A` or GRH-with-`q^{1/2}`-loss bounds are available (see
`TWISTED_MU_LITERATURE.md`).  No exponent closes the minor-arc gap; the
required range `q<=N^{θ'}` with square-root cancellation is not covered.

### Step 3: AC2/OFF-CHAR alternative
Existing finite diagnostics (`ac2_dirichlet_family_probe`,
`ac2_complex_char_probe`, `ac2_complex_logx_scan`) show the normalized
character second moment is small at `log x>=2` (`max_a/φT ~1.2-1.8`),
but no proof of `C2^strong` exists.  The boundary smoothing obstruction
`φ(q)^2 H` and off-diagonal short-window `Λ×Λ` pair correlation remain;
no new finite test changes the target.  Historical large-sieve/spectral
input with sharp `T` is still missing.

### Status
Twin Type II/AC2 finite diagnostics remain encouraging
(sign-preserving QY cancellation, small normalized AC2 moments), but the
required analytic operator/Kloosterman bound and `C2^strong` are still
open.  No FF/Z-side theorem improved in this pass.

## Step 1: dominant rank-one mode analysis of QY matrix

Added `qy_rank1_mode_probe.py` (N=5000, K=40, m=21 entries).
Results:
- `Qr=4.663e7`, `T3W=-2.126e4`, `T3W^2/Qr=9.69` (bounded by
  `R=maxr=90`).
- Eigenmode decomposition of `Qr`:
  - mode 0: eigenvalue `1.419e7`, `91.45%` of `Qr`,
    `cos(v,c_a)=0.391`, `cos(v,1)=0.378`;
  - mode 1: eigenvalue `1.298e6`, `8.33%` of `Qr`,
    `cos(v,c_a)=0.390`, `cos(v,1)=0.377`;
  - top two modes carry **99.78%** of `Qr`; remaining modes have
    negligible `Qr` fraction.
- The top eigenvector is **not** proportional to `c_a` or the all-ones
  vector; it is supported predominantly on the entries
  `a=77,91,119` (products containing prime 7 from P1 with P2 primes),
  while other entries have near-zero components.  Thus the dominant
  mode is an arithmetic/subset main term, not a simple smooth weight.
- The dominant mode also gives `T3W_projection≈-2.30e4`, close to the
  full `T3W=-2.13e4`, while mode 1 gives `+1.97e3`; the cancellation in
  `T3W` is partly between the two large modes.

Interpretation: in this finite model the QY operator is nearly rank 2,
but the dominant subspace is arithmetic (specific band divisors) rather
than a universal smooth mode.  A norm bound cannot work; one must either
isolate this arithmetic subspace/main term or take larger N/K to see
whether its rank grows.  The next test should run the eigen-decomposition
for larger N/K and check the support pattern/rank scaling.

## Dominant-mode scaling: N=10000,20000; K=40..320 (step 1 follow-up)

`qy_rank_scaling_probe.py` shows the dominant mode persists with growing
N and K:
- N=10000:
  - K=40: `lam1/2/3=(2.37e7,2.39e6,2.23e6)`,
    `frac1/2/3=(0.923,0.053,0.021)`, support1=(77,91,119);
  - K=80: `frac1=0.963`, support1=(77,91,119);
  - K=160: `frac1=0.916`, support1=(77,91,119);
  - K=320: `frac1=0.914`, support1=(77,91,119).
- N=20000:
  - K=40: `frac=(0.860,0.115,0.006)`, support1=(77,91,1001,119);
  - K=80: `frac=(0.859,0.057,0.047)`, support1=(77,91,119);
  - K=160: `frac=(0.902,0.073,0.000)`, support1=(77,91,119);
  - K=320: `frac=(0.852,0.122,0.007)`, support1=(77,91,119).

The top eigenvector is consistently supported on the same arithmetic
subset of entries led by `a=77,91,119` (=7*11, 7*13, 7*17), with
occasional presence of `1001,1309,1547,17017` (products with P2).
The top mode projects close to (and sometimes slightly larger than)
`T3W`, with mode 2 providing cancellation (`top_proj` pairs).  Thus
the near-rank-one structure is not a small-N artifact: it is an
arithmetic band-divisor mode that persists for N up to 20000 and
K up to 320.

This means any operator-norm/row-sum estimate is blocked by a persistent
small arithmetic subspace.  The next step is to isolate this subspace
(spanned by divisors involving prime 7 with P2 primes), compute its
contribution explicitly, and test whether the orthogonal residual has
smaller rank/operator norm and preserves signed cancellation.

## Split main arithmetic subspace S from residual (step 1 follow-up)

`qy_split_subspace_probe.py` takes
`S={77,91,119,1001,1309,1547,17017}` (the persistent top-mode support)
and splits `G=G_main+G_rem`, `Qr=Qr_main+Qr_rem+2 cross`.
Results:
- N=10000:
  - K=40: `T3W=-3.723e4`, main `-3.727e4`, rem `+38.5`;
    `Qr=8.159e7`, main `8.123e7`, rem `2.30e5`, cross `6.21e4`;
  - K=80: main T3W `-4.44e4` vs total `-4.55e4`, rem `-1.11e3`;
    Qr main `9.43e7`/total `9.53e7`;
  - K=160: main T3W `-3.57e4`/total `-3.81e4`, rem `-2.32e3`;
    Qr main `5.31e7`/total `5.49e7`.
- N=20000:
  - K=40: main `-5.30e4` vs total `-5.21e4`, rem `+9.41e2`;
    Qr main `3.269e8`/total `3.284e8`, rem `1.13e6`;
  - K=80: main `-6.02e4`/total `-6.23e4`, rem `-2.15e3`;
    Qr main `1.904e8`/total `1.929e8`, rem `1.82e6`;
  - K=160: main `-6.12e4`/total `-6.56e4`, rem `-4.47e3`;
    Qr main `1.113e8`/total `1.143e8`, rem `2.82e6`.

The residual `Qr` is only ~0.2-2.5% of total, and `T3W_rem` is much
smaller than `T3W_main`, though residual top eigen-fraction is still
0.60-0.78 of its own small matrix.  The main subspace is explicit and
fixed (`S`), so the next step is an analytic Type I evaluation of
`T3W_main` plus a residual bound (or test whether residual signed/abs
ratio is favorable).

## Residual signed/absolute ratio and Type I main-term attempt (steps 1-2)

Extending `qy_split_subspace_probe.py`:
- residual `Qr_rem_signed/Qr_rem_abs` = `0.029..0.100` across
  `N=10k/20k, K=40..160`: sign cancellation is as strong as in the
  full QY probe (~3-10%).
- Residual top-one/top-two eigenmode fractions:
  - N=10000,K=40: `frac1=0.638, frac2=0.827`;
  - N=10000,K=160: `0.714,0.921`;
  - N=20000,K=40: `0.595,0.821`;
  - N=20000,K=160: `0.776,0.925`.
  The residual block is still low-rank (two modes carry 82-93% of its
  own small energy), but its total `Qr` is only ~0.2-2.5% of the full
  matrix and its signed cancellation is strong.

**Type I main-term attempt.**  For fixed `a∈S`,
\[
  T_a=\sum_r c_a A(a r) U_K(a r+h),
\]
where `A(n)=sum_{d|n,d>U,ell>V} mu(d)c_V(ell)` and
`U_K(n)=sum_{k|n,k<=K}mu(n/k)log(n/k)`.  Expanding `d|a r` and
`k|(a r+h)` gives congruences on `r` modulo `lcm(d,k)`.  Counting
solutions yields a main term plus an error involving shifted
correlations at growing modulus `lcm(d,k)`; the shift `h` prevents a
direct multiplicative convolution/Type I evaluation.  A precise bound
still needs either divisor switching with a shift (same deterministic
gap) or a large-sieve/Kloosterman estimate in the modulus.  No analytic
Type I bound obtained; only the explicit finite subspace decomposition
and the favorable residual signed/abs ratio remain.

## Entry-by-entry main-term analysis (steps 1-2)

`qy_main_entry_probe.py` decomposes the fixed S contributions:
- N=10000,K=80: `T_a=-9.36e3 (a=77), -1.97e4 (91), -1.74e4 (119)`,
  together ~102% of total T3W; smaller entries `1001,1309,1547` have
  positive `T_a` ~+7e2 each (about -1.5% each of `T3W`).
- N=20000,K=160: `T_a=-2.25e4 (77), -2.16e4 (91), -2.18e4 (119)`,
  each ~33% of `T3W`; smaller entries `1001,1309,1547` are positive
  ~1-2e3 (about -2% each), `17017` negligible.
- The three dominant entries `77=7*11, 91=7*13, 119=7*17` have the
  same sign (negative) and large constructive cross terms
  (`crossQ ~4.5e7` each); there is no pairwise cancellation among them.
  The smaller entries have opposite signs but are order 2-5% of T3W.

Thus the main term is essentially the sum of three explicit fixed-a
shifted divisor sums, all same sign; `T3W_main/N` decreases only slowly
(N=10000,K=160: -3.8N; N=20000,K=160: -3.3N) in this finite model and
does not show a clear `o(N)` decay.

## Shifted divisor switching attempt (step 2)

Expanding `A(ar)` and `U_K(ar+h)` and solving `d|ar`, `k|(ar+h)`
imposes congruence conditions on `r` modulo `lcm(d,k)` (or a divisor
thereof).  The modulus `lcm(d,k)` can be as large as `N*K=N^{1+θ'}`,
and the shift `h` prevents a pure multiplicative convolution.  The
resulting error is a shifted exponential/Kloosterman sum with growing
modulus; no Type I bound from divisor bounds alone.  This matches the
existing minor-arc/Kloosterman obstruction.

## Large-N scaling of main/residual (step 1 follow-up)

`qy_large_scaling_probe.py` at N=40000,80000, K=80,160,320:
- N=40000:
  - K=80: `T3W/N=-1.929`, `main/N=-1.851`, `Qr/N=1.815e4`,
    `QrRem/N=2.69e2`, residual signed/abs `<5e-5`,
    top-mode fractions `(0.461,0.683)`;
  - K=160: `T3W/N=-1.730`, `main/N=-1.546`, `Qr/N=5.087e3`,
    `QrRem/N=4.11e2`, frac `(0.475,0.681)`;
  - K=320: `T3W/N=-3.953`, `main/N=-3.771`, `Qr/N=9.915e3`,
    `QrRem/N=1.56e2`, frac `(0.612,0.739)`.
- N=80000:
  - K=80: `T3W/N=-0.411`, `main/N=-0.359`, `Qr/N=3.384e4`;
  - K=160: `T3W/N=-0.216`, `main/N=-0.059`, `Qr/N=8.754e3`,
    `QrRem/N=5.06e2`, frac `(0.519,0.747)`;
  - K=320: `T3W/N=-2.331`, `main/N=-2.197`, `Qr/N=6.516e3`,
    `QrRem/N=2.17e2`, frac `(0.552,0.723)`;

The normalized `T3W/N` and `main/N` decrease substantially from N=20k
to N=80k for fixed K (e.g. K=160: main/N -3.3 -> -0.059), while residual
signed/abs stays extremely small.  The trend depends on K and is finite,
but it no longer shows an obvious persistent O(N) main term; this is
consistent with the actual smoothed sum having `o(N)` main cancellation
not captured by the simple finite model.  Residual `Qr/N` also decreases
in several cases.

## N=160000 scaling check (step 1 update)

Extending `qy_large_scaling_probe.py` to N=160000:
- K=80: `T3W/N=1.056`, `main/N=1.077`, `Qr/N=4.651e4`;
- K=160: `T3W/N=1.363`, `main/N=1.466`, `Qr/N=1.763e4`;
- K=320: `T3W/N=-0.930`, `main/N=-0.852`, `Qr/N=7.593e3`;
- K=640: `T3W/N=-2.753`, `main/N=-2.688`, `Qr/N=8.714e3`.
Residual signed/abs remains `<5e-5`, residual `Qr/N` ~80-580.

The normalized main term is **not monotonically decaying**: it changes
sign with `K` (positive for K=80,160; negative for K=320,640) and is
O(1) with no clear `o(1)` trend.  The earlier decrease from N=20k to 80k
was therefore not a stable asymptotic decay; it reflects truncation/
boundary fluctuations of the simplified finite model.  The true smoothed
`W` normalization is essential before drawing conclusions about the QY
main term.  Residual signed cancellation remains very strong, however.

## W-model equivalence check (step 1 clarification)

The QY probes already use the actual finite-prime band weight
`W(N)=sum_{a|N} c_a` (`P1={5,7}, P2={11,13,17}, rho=0.5`): entries
`(a,c_a)` are exactly the divisor expansion of `W(ar)`.  Running
`lww_qy_weight_probe.py` (N=5000,K=30) gives the same entries/ratios
(max Cauchy ratio 0.850) and confirms the `H_a(r)`/`F_a(r)` identity.
Thus the N=160k oscillation with K is not caused by using a "simplified"
instead of actual W; it is caused by the sharp `K` cutoff and finite
band truncation.

Therefore the needed next refinement is a **smoothed/dyadic K cutoff**
(LWW Prop 4.6 style) rather than a different W model.  The W expansion
itself is already exact for the chosen bands.

## Smoothed/tent K cutoff test (steps 1-4)

`qy_smooth_k_probe.py` replaces the sharp `K` cutoff by
`w(x)=1 (x<=1/2), 2(1-x) (1/2<x<1), 0 (x>=1)` at `x=k/K`:
- N=40000:
  - K=80: `T3W/N=-2.279`, `main/N=-2.278`, `QrRem/N=139.8`;
  - K=160: `-1.501`, `-1.350`, `401.1`;
  - K=320: `-2.940`, `-2.747`, `227.1`.
- N=80000:
  - K=80: `-0.839`, `-0.862`, `122.0`;
  - K=160: `-0.004`, `0.119`, `447.3`;
  - K=320: `-1.423`, `-1.268`, `318.0`.
- N=160000:
  - K=80: `+0.549`, `+0.507`, `128.3`;
  - K=160: `+1.538`, `+1.618`, `480.3`;
  - K=320: `+0.062`, `+0.159`, `414.5`.

Residual signed/abs remains `<5e-5` throughout.  Smoothing damped the
sign oscillation at N=40-80k for some K, but at N=160k the main/N values
turn positive again; the K-dependence and N-oscillation persist.  Thus
the oscillation is not solely a sharp-cutoff artifact; it also reflects
the fixed finite-band W/P1-P2 model and its truncation as N grows.
A true analytic/operator test must either use the full band weight
(all primes in the relevant ranges) or work at the level of the
analytic LWW inequality rather than this finite spectral model.

## Steps 2-4 status

- Step 2 (dyadic block LWW Prop 4.6): the smoothed test does not yet
  give a stable block inequality; the residual signed cancellation is
  strong, but its low-rank block still needs an analytic row-sum/operator
  estimate or a Kloosterman input.
- Step 3 (residual analytic bound): unchanged; shifted congruence modulus
  `lcm(d,k)` up to `N K` remains the obstruction.
- Step 4 (pivot): if this finite model is not refined to full bands or
  replaced by a direct analytic inequality, pivot back to minor-arc
  twisted-`mu` exponential sums / AC2 `C2^strong`.

## Growing-q twisted-mu probe and AC2 check (steps 1-2)

**Step 1 (`twisted_mu_exp_growing_q_probe.py`).**  Using FFT over
residue sums for `Y=20000`, primes `5<=q<=997`:
- representative `max|S(a/q)|/sqrt(Y)`:
  `q=5:0.212, 11:0.821, 37:1.211, 97:1.897, 199:1.726,
   499:2.138, 997:2.316`;
- global max `max|S|/sqrt(Y)=2.639` at `q=881`;
- RMS `rms|S|/sqrt(Y)` max `0.891`;
- `max|S|/sqrt(qY)` decreases from `0.248` (q=11) to `0.073` (q=997).
These data are consistent with random square-root behavior
(`sqrt(Y)`) and show no `q^{1/2}` blow-up in practice; Davenport
`Y/L^A` is far weaker.  Finite diagnostic only.

**Step 2 (AC2 sharp-T / Gabor check).**  Re-ran
`ac2_complex_logx_scan.py`: worst `max/avg=8.95` at `log x=0`; for
`log x>=12`, max/avg stays `~1.2-1.8` and `max/(phi*T)~1.0-1.6`.
Dyadic/multi-scale averaging of the sampled `max_a F` does not remove
the boundary obstruction `phi(q)^2 H`; no new mechanism for `C2^strong`
obtained.  Finite data continue to support square-root-like cancellation
but the sharp-`T` proof remains open.
