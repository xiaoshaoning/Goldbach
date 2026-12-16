# Step 1 (complex-character finite probe) and Step 2 (off-diagonal hypothesis)

## Step 1: complex characters at prime moduli

`scripts/ac2_complex_char_probe.py` constructs all characters mod
q=5,7,11, locates zeros on the critical line in |Im s|<=30 (2D Newton
from local minima of |L(1/2+it)|), and computes
    F_{q,a}(x,T) = sum_{chi1,chi2 mod q} conj(chi1(a)) chi2(a)
      sum_{|g1|,|g2|<=T} 4/(4+(g1-g2)^2) x^{i(g1-g2)}.

Finite results (T=30):
- log x = 0:
  q=5: maxF=519.0, avg=157.9, max/avg=3.29, max/(phi T)=4.33
  q=7: maxF=1595.4, avg=306.8, max/avg=5.20, max/(phi T)=8.86
  q=11: maxF=6170.0, avg=689.4, max/avg=8.95, max/(phi T)=20.57
  (max/avg grows roughly like phi(q)=q-1; x=1 positive cross terms).
- log x = 10:
  q=5: max/avg=1.40, max/(phi T)=0.79
  q=7: max/avg=1.34, max/(phi T)=1.07
  q=11: max/avg=1.48, max/(phi T)=1.31
- log x = 100:
  q=5: max/avg=1.23, max/(phi T)=0.64
  q=7: max/avg=1.57, max/(phi T)=1.19
  q=11: max/avg=1.79, max/(phi T)=1.40

Thus the real-character observation persists for full prime character
groups: large-x phases suppress the off-diagonal character cross terms so
max_a/avg_a drops from ~phi(q) to O(1), while max/(phi T) is ~1 and grows
slowly with T (log-like, absorbable by x^eps for large x).  Finite
diagnostic only: T<=30, zeros restricted to critical line, scan counts
approximate; no proof.

## Step 2: precise off-diagonal hypothesis and large-sieve obstruction

Write
    F_q(x,T;a) = sum_chi |g_chi|_pair^2 (diagonal)
               + sum_{chi1!=chi2} conj(chi1(a))chi2(a) K(chi1,chi2,x,T).
Diagonal character average:
    (1/phi(q)) sum_{a mod q} F_q(x,T;a)
      = sum_chi K(chi,chi) =: D_q
    ~ phi(q) T log(qT) (trivial zero count; <=phi(q)T x^eps for large x).
This is exactly what large-sieve/Montgomery-Vaughan diagonal averaging can
bound.

The finite data says the off-diagonal part O_q(a) is not phi(q) larger
than D_q under large-x phases.  The needed analytic input is therefore:
    (OFF-CHAR) max_a |O_q(x,T;a)| << phi(q) T x^eps
uniformly 1<=q<=Q<=x^{1-eps}, x^eps<=T<x, all a mod q, sharp T.

Can Montgomery-Vaughan/large sieve prove OFF-CHAR?
- Expanding K through the explicit formula dualizes F_q(a) to a prime-side
  quadratic form in primes n,m == a mod q with |log(n/m)| <= 2/T.
  Averaging over a kills off-diagonal characters and gives only the
  diagonal/residue-summed second moment (Montgomery-Vaughan/large sieve).
  Recovering max_a from the average loses phi(q) (or sqrt(phi(q))).
- Equivalently, the off-diagonal at fixed a is controlled by two-point
  correlations of Lambda in the progression a mod q at logarithmic
  separation <=2/T.  KLM's analysis (KLM_AVERAGED §6.2) shows the failure
  of the T>=x/phi(q) threshold is precisely this off-diagonal pair sum:
  when L=delta x>x/q one needs cancellation in
      sum Lambda(n)Lambda(m), n,m==a(q), 0<|log(n/m)|<2/T,
  for which no bound is known.
- Large sieve orthogonality in characters controls
  sum_a |F_q(a)| (or sum_a |O_q(a)|^2) in terms of diagonal terms, but
  max_a is a maximal inequality over residues; no deterministic bound
  beats phi(q) without the missing cancellation.
- Montgomery-Vaughan works for smooth/compact test windows; sharp T adds
  the Fejer boundary term already analyzed, equivalent to a ~1/T log
  window in the dual prime side.

Status: OFF-CHAR is a clean reformulation of the missing AC2 input; it is
equivalent at fixed a to short logarithmic-window Lambda-Lambda pair
correlation in arithmetic progressions.  No proof via diagonal large
sieve/Montgomery-Vaughan; the finite data supports its plausibility but
does not supply the uniform off-diagonal cancellation.

Conclusion: step 1 confirms the large-x phase suppression across complex
characters at prime moduli; step 2 identifies the exact remaining
hypothesis OFF-CHAR, which is beyond current Montgomery-Vaughan/large-sieve
methods and essentially a two-point Lambda correlation in AP.

## Dyadic/Gabor window probe (`ac2_multiscale_probe.py`)

For q=11, characters mod q, zeros up to Tmax=30, windows in gamma:
sharp `|g|<=T`; Fejer `max(0,1-|g|/T)`; Gauss `exp(-(g/T)^2)`.
Results (logx=10; logx=100 similar):
```
window   T=4 max/(phi T)   T=8     T=16    T=30   max/avg range
sharp      0.755            1.768   1.219   1.312   1.48-2.95
fejer      0.067            0.266   0.439   0.444   1.81-2.61
gauss      0.336            0.789   0.877   0.794   1.60-2.67
```
- Smoothing strongly reduces the absolute `max/(phi T)` (Fejer by a
  factor ~3-4), while `max/avg` stays ~1.5-2.9.
- The cumulative maximal over `T'<=T` on this grid is dominated by the
  largest `T'=T` for every window (no larger intermediate spike at this
  small sample).
- This supports using a smoothed/windowed version of `C2^strong`:
  `max_a F_{q,a}^{window}(x,T) << phi(q) T x^eps` with Fejer/Gabor
  windows, which reduces the boundary constant.  No proof of a uniform
  maximal/windowed estimate exists; zero repulsion/maximal large sieve
  still missing.

## Historical tools tried one by one (steps 1-4)

### 1. Montgomery--Vaughan / Gallagher maximal large sieve
For a dyadic block `T' in [T,2T]`, `F_{q,a}(x,T')` is a finite
exponential polynomial in `log x` with frequencies `g1-g2` from zeros
`|g_i|<=T'`.  The maximal inequality
`sup_{T'<=T} |P(T')|` can be reduced to block maxima using Gallagher's
lemma, provided one controls
`int |P|^2` by `(length + delta^{-1}) sum |coeff|^2`, where `delta` is
the minimal separation of the frequencies.  Without an unconditional
lower bound on zero gaps `delta`, the dual large-sieve term `delta^{-1}`
is not controlled; and the inequality gives only `O(phi(q)T)`-type
bounds with constant losses, not the required `max_a` log-saving.
Conclusion: MV/Gallagher supplies the maximal-`T'` framework, but the
unconditional zero-separation input is missing.

### 2. Guth--Maynard large-value estimates
Guth--Maynard improves large-value counts for ordinary Dirichlet
polynomials `sum_{n<=N} a_n n^{-it}`.  Our `F_{q,a}(x,T)` is a
second-moment/explicit-formula trigonometric polynomial in `log x`
with frequencies coming from zero pairs, not a Dirichlet polynomial of
bounded coefficient length; applying large-value estimates would require
first converting it into a Dirichlet polynomial of length `e^{O(T)}`
and loses the required uniformity.  No direct improvement; relevant
only if a Dirichlet-polynomial representation of the zero-pair kernel
is found.

### 3. Zero repulsion / pair correlation
`ac2_zero_repulsion_probe.py` finds zeros of Dirichlet L-functions mod
`q=5,7,11` in `|Im|<=30` and reports minimum gaps:
- q=5: min gaps ~1.17-1.25 vs `2pi/log(qT)=1.25`;
- q=7: ~1.07-1.26 vs 1.18;
- q=11: ~0.84-1.14 vs 1.08.
The sampled zeros are separated at the expected scale, confirming
repulsion numerically, but this is finite/computational; unconditional
pair-correlation/zero-repulsion for Dirichlet L-functions at this
microscopic scale is not proved (Montgomery conditional on RH/GRH;
zero-density only controls larger boxes).

### 4. Averaged formulation avoiding max_a / microscopic pairs
Averaging `F_{q,a}` over `a mod q` by character orthogonality removes
cross-character terms but still leaves same-character zero-pair kernels
`K_{ii}`; it does not remove the pair correlation at `g1-g2 ~ 1/T`.
Moreover the original AC2 target requires `max_a`, not an average over
`a`; replacing max by average changes the theorem and does not imply
`C2^strong`.  No alternative formulation eliminates both difficulties.

## Techniques tried one by one and mixed (BV/EH, Montgomery, Katz--Sarnak, MV)

### 1. Bombieri--Vinogradov / Elliott--Halberstam `max_a` mechanism
Write `F_{q,a}` as the character sum
`F_{q,a}=sum_{i,j} bar{chi_i}(a)chi_j(a) K_{ij}`.  Averaging over a
kills `i!=j`, giving `sum_i K_{ii}`; bounding `max_a` by Cauchy/large
sieve requires control of `sum_{a*}|F_{q,a}|^2`, whose off-diagonal
terms involve four-character products `chi_i bar chi_j bar chi_k chi_l`.
There is no bilinear/Type I--II variable to absorb the `max_a`; the
large-sieve bound only gives the all-character energy (`O(q^2` constant
times diagonal), not a log-saving.  This mirrors the parity barrier for
`mu x mu`: BV works because it has a bilinear prime variable; here the
character sum is already the final object.  No proof.

### 2. Montgomery pair correlation under GRH
Montgomery's pair-correlation theorem (under GRH) concerns smooth
weights whose Fourier transform has compact support.  Our kernel
`4/(4+(g1-g2)^2)` has Fourier transform `~ e^{-2|xi|}`, **not**
compactly supported; the theorem does not apply directly.  Truncating
the Fourier support changes the kernel at scale `1/T` and reintroduces
the sharp-boundary/`phi(q)^2 H` loss.  Even with the pair-correlation
asymptotic, it controls the total zero-pair energy per family, not the
`max_a` over characters.  No proof.

### 3. Katz--Sarnak / function-field random-matrix mechanism
Over `F_q[t]`, RH is proved and families of L-functions have monodromy
predicted by Katz--Sarnak; this can give averaged pair-correlation
statistics over a family.  However:
- it gives family averages, not a pointwise `max_a` or worst modulus;
- it does not transfer to fixed-modulus Dirichlet L-functions over Z;
- the finite `q=5,7,11` zero-gap data are only a numerical analogue.
No direct AC2 proof.

### 4. Mixed Montgomery--Vaughan/Gallagher + finite zero-gap heuristic
Using the finite minimal gap scale `delta ~ 1/log(qT)` from
`ac2_zero_repulsion_probe.py`, the dual large-sieve term in a
Montgomery--Vaughan/Gallagher maximal estimate is
`delta^{-1} ~ log(qT)`.  With `N ~ T log(qT)` zeros and pair coefficient
energy `sum |c|^2 ~ N^2`, the resulting maximal bound is
`~(T+log(qT)) N^2`, i.e. `~ T^3 log^2(qT)`, whereas the finite observed
max is `~phi(q)T ~ T log q`.  The bound is far larger and, for growing
`T,q`, loses more than the desired `T log q` with log saving; moreover
`delta ~ 1/log(qT)` is only numerical, not proved.  Mixed approach does
not close the maximal estimate.

## Outcome

All four attempts (BV/EH `max_a`, Montgomery pair correlation,
Katz--Sarnak family statistics, mixed MV+zero-gap) leave the same two
missing inputs: a bilinear/parity-breaking `max_a` mechanism and an
unconditional compact-support-compatible zero-repulsion estimate.
Finite AC2 tuning is therefore paused.

## Ratio-character Fourier decomposition (internal-structure attempt)

For prime q, index characters by k mod n=q-1.  With
`K_{ij}` the zero-pair kernel, write
\[
  F_{q,a}=\sum_{i,j}\bar\chi_i(a)\chi_j(a)K_{ij}
          =\sum_{s\bmod n}\chi_s(a)A_s,\qquad
  A_s=\sum_i K_{i,i+s}.
\]
`ac2_ratio_character_probe.py` computes `A_s`, `||A||2`, the Cauchy bound
`sqrt(phi)*||A||2`, the actual max/average and nonprincipal variation:
- q=5: max/avg 1.396 (logx=10), 1.226 (logx=100);
  `sqrtphi||A||2` 140/127 vs max 94/77;
  nonprincipal norm `18.8/8.9` and `sqrtphi*nonnorm` 37.5/17.7;
- q=7: max/avg 1.339/1.569; bound 358/356 vs max 192/215;
- q=11: max/avg 1.481/1.789; bound 896/796 vs max 394/419;
  nonnorm 98.3/92.4, bound_dev 310.8/292.3.

Internal structure exploited:
1. `A_0=avg` exactly (principal-ratio/diagonal `i=j` terms); all
   variation in `a` comes from nonprincipal `s!=0`.
2. Parseval reduces `max_a` to `||A||2` via
   `max_a |F_a| <= sqrt(phi(q)) ||A||2`.
3. `A_s` is a **family average over all characters i** of the pair
   kernel between `chi_i` and `chi_i chi_s`: it is a ratio-character
   shifted family correlation of Dirichlet L-zeros.

The finite-group bound `sqrt(phi)||A||2` is exact but loose by factor
~2-3 in tested cases and loses `q^{1/2}`.  To improve it one needs a
uniform bound on `A_s` using the family over `i`.  Candidate tools:
- character orthogonality/large sieve over the family
  `i -> (chi_i, chi_i chi_s)` (complete family mod prime q);
- explicit formula/product L-functions: summing over `i` converts
  character factors to congruence/Ramanujan conditions;
- conductor/parity decomposition: s=0 principal, s of order 2 real
  quadratic, etc.
No new proof yet, but this reduces the `max_a` problem to bounding the
ratio-character family coefficients `A_s`, with the exact finite Fourier
inequality `max <= sqrt(phi)||A||2` as a structural starting point.

## Ratio-coefficient profile and a sharper target

`ac2_ratio_s_profile_probe.py` prints `|A_s|` by character order:
- q=5: A0=67.6/63.1; nonprincipal |A_s|<=14.1/5.8;
- q=7: A0=143.6/136.9; nonprincipal |A_s|<=32.9/32.9;
- q=11: A0=265.7/234.1; nonprincipal |A_s|<=60.5/49.5.
The principal `A_0 = avg_a F_{q,a}` scales like `~phi(q)T`, whereas
the nonprincipal `|A_s|` are much smaller, of order `T` (times a
log/poly factor; here <=2T for q=11,T=30).  If one could prove
\[
  |A_s| \ll T \log^C(qT) \qquad(s\ne0),
\]
then Parseval/Cauchy would give
\[
  \max_a |F_{q,a}|
  \le \sqrt{\phi(q)}\,\|A\|_2
  \ll \sqrt{\phi}\,\sqrt{\phi}\,T\log^C
  = \phi(q)T\log^C(qT),
\]
which is exactly the `C2^strong` scale (polynomial log losses are
absorbed in `x^\epsilon`).  Thus a **uniform bound on ratio-character
family coefficients** `A_s` of size `O(T log^C(qT))` would close the
AC2 maximal estimate!

How could `A_s` be bounded?  By character orthogonality, summing over
`i` in `A_s` converts products `chi_i(m)chi_i psi(n)` into a congruence
condition `mn==1 mod q` weighted by `psi(n)`; using explicit formula for
each `L(s,chi_i)` turns `A_s` into a twisted prime-pair/short-window
sum over congruence classes mod q.  This is again parity-sensitive, but
the target is now an **average over all characters/entire ratio family**,
not an individual `max_a`, and the finite data suggest the required
`O(T log^C)` scale is plausible.

## T-scaling of ratio coefficients and analytic reduction

`ac2_ratio_T_scaling_probe.py` computes `max_{s!=0}|A_s|` for
`q=5,7,11` at `T=10,20,30` (logx=10):
- q=5: max_non `2.15, 3.95, 14.13`; max_non/T `0.22, 0.20, 0.47`;
- q=7: `4.98, 17.99, 15.27`; ratios `0.50, 0.90, 0.51`;
- q=11: `17.53, 47.12, 60.55`; ratios `1.75, 2.36, 2.02`.
The ratio `max_non/(T log(qT))` is `0.04-0.44` across these cases, so
finite scaling is consistent with `max_{s!=0}|A_s| = O(T log^C(qT))`
with a small C (even C=1 in this range).

**Analytic reduction of `A_s`.**  `A_s=sum_i K_{i,i+s}` sums over a
complete family of character pairs `(chi_i, chi_i chi_s)`.  Inserting
the explicit formula for each `L(s,chi_i)` and using character
orthogonality over `i` converts the double zero-pair sum into a sum
over prime powers `m,n` satisfying the congruence
`mn == 1 mod q` (with the twist `chi_s(n)` and smooth weights in
`log(m/n)`).  In other words, `A_s` is a **complete-character-family
averaged short-window prime-pair correlation in a fixed congruence
class**; the target `|A_s| << T log^C(qT)` is a parity-sensitive
prime-pair statement in AP, but now averaged over the full character
family rather than controlled for a single `a`.

No proof of the `A_s` bound was obtained; the finite T-scaling supports
the size, and the exact family reduction identifies the analytic target.

## L2 norm of `A_s` and `K` Frobenius bound (steps 1-4)

`ac2_ratio_l2_probe.py` computes `||A_non||_2` and the Frobenius
energies of `K`:
- q=5,T=30,logx=10: `||A_non||2=18.8`,
  `||A_non||2/(sqrt(phi)T)=0.313`,
  `/(sqrt(phi)T log(qT))=0.062`;
  `||K||_F^2=1.552e3`, diag2 `1.309e3`, off2 `242`;
- q=7,T=30,logx=10: `28.3`, ratios `0.385/0.072`;
  `||K||_F^2=4.879e3`, diag2 `3.855e3`, off2 `1.024e3`;
- q=11,T=30,logx=10: `98.3`, ratios `1.036/0.179`;
  `||K||_F^2=1.266e4`, diag2 `7.759e3`, off2 `4.904e3`.
Across q=5,7,11 and T=10..30, `||A_non||2/(sqrt(phi)T log(qT))`
is `0.02-0.31`; `||K||_F^2/(T^2 log^2(qT))` is `0.07-0.42`.
Thus finite data support the stronger-looking sufficient norm bound
\[
  ||K||_F^2 \ll T^2 \log^C(qT)
\]
(for C~2 in the tested range).

**Consequence.** Since
`A_s=sum_i K_{i,i+s}`, Cauchy gives
`sum_s |A_s|^2 <= phi(q) sum_{i,j}|K_{ij}|^2 = phi(q)||K||_F^2`.
Hence
\[
  \max_a |F_{q,a}|\le \sqrt{\phi(q)}||A||_2
  \le \phi(q)||K||_F
  \ll \phi(q) T \log^{C/2}(qT),
\]
which is exactly the `C2^strong` scale up to logs!  So a bound on the
Frobenius norm `||K||_F` suffices for AC2; it may be easier than
pointwise `A_s`.

**Analytic status.** `||K||_F^2` is an energy of zero-pair kernels across
all character pairs; diagonal part is same-character zero-pair energy,
off-diagonal part cross-character energy.  Bounding it requires
zero-pair repulsion/energy estimates (Montgomery-type/Gallagher), still
not available unconditionally.  The exact family explicit-formula moment
route is the same parity-sensitive target; no proof obtained.

**Decision.** Record `||K||_F^2<<T^2 log^C(qT)` as the current clean
sufficient AC2 target.  Pause finite AC2 tuning; pivot if no new
zero-pair energy theorem appears.

## Correction: off-diagonal `K` energy is the right target (step 1)

The nonprincipal `A_s` (`s!=0`) involves only **off-diagonal** entries
`K_{i,i+s}` (`i+s != i mod phi`).  Therefore the Cauchy bound should use
`||K_off||_F^2=sum_{i!=j}|K_{ij}|^2`, not the full Frobenius norm:
\[
  \sum_{s\ne0}|A_s|^2
  =\sum_{s\ne0}\Bigl|\sum_i K_{i,i+s}\Bigr|^2
  \le \phi(q)\sum_{s\ne0}\sum_i |K_{i,i+s}|^2
  =\phi(q)\,||K_{\rm off}||_F^2 .
\]
Hence the corrected sufficient target is
\[
  ||K_{\rm off}||_F^2 \ll T^2\log^C(qT),
\]
which avoids the diagonal `K_{ii}` whose energy grows like `phi(q)T^2`
and would violate the bound for large `q`.

Finite values from `ac2_ratio_l2_probe.py`:
- q=5,T=30,logx=10: off2=242; `off2/(T²log²(qT))=0.011`;
- q=7: off2=1024; ratio `0.040`;
- q=11: off2=4904; ratio `0.162`.
Thus the corrected off-diagonal target is supported even better by the
data than the full Frobenius norm.

**Fourth-moment expansion.**  With the zero-sum vectors
`F_i(t)=sum_{gamma in Z_i} e^{it gamma}`, the kernel representation gives
\[
  K_{ij}=\int \hat w(\xi)\,F_i(\log x+\xi)\overline{F_j(\log x+\xi)}\,d\xi .
\]
Then `||K_off||_F^2` is an off-diagonal fourth moment over distinct
character pairs `i!=j`.  Expanding `F_i` and summing over `i!=j` uses
character orthogonality to select congruence conditions on the associated
prime powers; the `i=j` diagonal is removed.  This is the precise
complete-family fourth-moment object to bound.  No proof yet.

## Explicit expansion of off-diagonal fourth moment (step 1)

Let `Z_i` be the zeros of `L(s,chi_i)` and
`F_i(t)=sum_{gamma in Z_i} e^{it gamma}` (truncated/smoothed).
Using `w(u)=4/(4+u^2)=int e^{-2|xi|} e^{i xi u} dxi`, we have
\[
  K_{ij}=\int e^{-2|\xi|}
    F_i(L+\xi)\overline{F_j(L+\xi)}\,d\xi,\qquad L=\log x.
\]
Therefore
\[
  \|K_{\rm off}\|_F^2
  =\sum_{i\ne j}|K_{ij}|^2
  =\int\!\!\int e^{-2|\xi|-2|\eta|}
    \Bigl[\Bigl|\sum_i F_i(L+\xi)\overline{F_i(L+\eta)}\Bigr|^2
      -\sum_i |F_i(L+\xi)|^2|F_i(L+\eta)|^2\Bigr]
    d\xi d\eta .
\]
The bracket is the **off-diagonal fourth moment** over distinct
characters.

Inserting the explicit formula for each `L(s,chi_i)` replaces `F_i(t)` by
a sum over prime powers `n` with coefficients `Lambda(n)chi_i(n)n^{-1/2}`
and archimedean/trivial terms.  Summing over `i` and using character
orthogonality:
- `sum_i chi_i(n)\bar chi_i(m)` selects `n==m mod q` (for units);
- the squared expression selects two independent congruences;
- subtracting the `i=j` term removes the contribution where both pairs
  use the same character, leaving a sum over pairs of character ratios
  with congruence constraints among the four prime-power variables.

Thus `||K_off||_F^2` is a complete-family fourth moment of Dirichlet
L-functions/prime powers with off-diagonal character pairs removed.
Elementary divisor/congruence bounds would need to control the remaining
four-prime congruence correlation; no proof of the target
`||K_off||_F^2 << T^2 log^C(qT)` is obtained.  The expansion identifies
the exact object: a fourth moment over a full character family, not a
fixed-shift Chowla correlation.

## Exact residue-class expansion of the off-diagonal fourth moment (step 1)

Write the explicit-formula representation of the zero-sum for character
`chi` as
\[
  F_\chi(t)=\sum_{n\ge1} a_n(t)\chi(n)+\text{(archimedean/trivial)},
\]
where `a_n(t)` are independent of `chi` (for minor arc; principal terms
handled separately).  Define for residues `r` mod q
\[
  P_r(t)=\sum_{n\equiv r\ (q)} a_n(t).
\]
Character orthogonality over the complete family `i` gives
\[
  \sum_i F_i(s)\overline{F_i(t)}
  =\varphi(q)\sum_{r\in(\mathbb Z/q)^\times}P_r(s)\overline{P_r(t)} .
\]
Consequently the total fourth moment is
\[
  \sum_{i,j}|F_i(s)|^2|F_j(t)|^2
  =\varphi(q)^2
   \Bigl|\sum_r P_r(s)\overline{P_r(t)}\Bigr|^2 .
\]
The same-character diagonal is, by orthogonality,
\[
  \sum_i |F_i(s)|^2|F_i(t)|^2
  =\varphi(q)\sum_{m r\equiv n s\ (q)}
     a_m(s)\overline{a_n(s)}\,a_r(t)\overline{a_s(t)} ,
\]
(with units `m,n,r,s`; nonunits separated).
Therefore the off-diagonal fourth moment is exactly the difference
\[
  \sum_{i\ne j}|F_i(s)|^2|F_j(t)|^2
  =\varphi(q)^2\Bigl|\sum_r P_r(s)\overline{P_r(t)}\Bigr|^2
   -\varphi(q)\sum_{m r\equiv n s\ (q)}
     a_m(s)\overline{a_n(s)}a_r(t)\overline{a_s(t)} .
\]
This is an **average over all character pairs and all residue classes**
(no `max_a`), involving four prime-power coefficients with:
- two independent congruence constraints in the first term;
- one product congruence `mr==ns mod q` in the diagonal term.

The archimedean/trivial terms are lower-order averages and do not affect
the main fourth-moment structure.  No bound of this difference by
`T^2 log^C(qT)` is proved; the next analytic step is to insert the
explicit-formula coefficients `a_n(t)` and apply averaged BDHT/
fourth-moment/divisor-sum estimates to the two residue-class sums.

## Explicit-formula coefficients and averaged bounds attempt

For a zero-test function `h(γ)` the explicit formula gives
\[
  \sum_{\rho\in Z_\chi}h(\gamma)
  =-\frac1{2\pi}\sum_{n\ge1}
     \Lambda(n)\chi(n)n^{-1/2}\,\widehat h(\log n)
   +\text{archimedean/trivial}.
\]
For `h(γ)=e^{i t γ}` (with a smooth cutoff at scale `T`, e.g.
`h_T(γ)=e^{i tγ}e^{-(γ/T)^2}`), `\widehat h_T(log n)` is supported near
`log n≈t` with width `1/T`, so
\[
  F_\chi(t)\approx \sum_n a_n(t)\chi(n),\qquad
  a_n(t)\sim \frac{T}{2\pi}\Lambda(n)n^{-1/2}
     e^{-T^2(t-\log n)^2/4},
\]
plus archimedean/trivial terms.  Thus `P_r(t)=sum_{n≡r(q)}a_n(t)` is a
prime-power sum in a residue class localized near `n≈e^t`, width
`|t-log n|≲1/T`.

Inserting this into the off-diagonal fourth moment gives a difference of
two averaged congruence sums:
- total term: `phi(q)^2 |sum_r P_r(s)conj P_r(t)|^2`, which expands into
  two independent prime-power residue conditions;
- diagonal term: `phi(q) sum_{mr≡ns (q)} a_m(s)\bar a_n(s)
  a_r(t)\bar a_s(t)`, a product-congruence fourth moment of prime-power
  blocks near `e^s` and `e^t`.
Both are averages over **all** residues, not `max_a`.

Standard tools considered:
1. **Fourth moment of Dirichlet L-functions over complete character
   families** (orthogonality/approximate functional equation) controls
   `sum_i |L(s,chi_i)|^4`-type objects, but our object is a fourth moment
   of zero sums/prime-power blocks with a short log window, not directly a
   standard L-value moment.
2. **Barban--Davenport--Halberstam/large-sieve** controls second moments
   of prime sums in AP; applied to `P_r` it bounds
   `sum_r |P_r|^2` by diagonal+large sieve, but not the difference of the
   two congruence products above (four prime variables with `mr≡ns`).
3. **Divisor-sum/Type I estimates** handle `m r≡n s` after splitting with
   `gcd(m,n)`; the remaining coprimality/prime-power correlation is again
   parity-sensitive and not controlled by elementary divisor bounds.
No proof of `||K_off||_F^2<<T^2 log^C(qT)` obtained; the exact prime-side
target is now the difference of the two averaged fourth moments above.

## Moduli-averaged off-diagonal energy and AC2 summation (steps 1-3)

`ac2_offdiag_q_average_probe.py` computes `||K_off(q)||_F^2` for
q=5,7,11,13 at T=30:
- logx=10:
  `q=5: 242 (ratio 0.0107), 7:1024 (0.0398), 11:4904 (0.1620),
   13:4619 (0.1442)`;
- logx=100:
  `q=5:94.9 (0.0042), 7:792 (0.0308), 11:2997 (0.0990),
   13:5001 (0.1561)`.
Cumulative `sum_{q<=13} off2/(#q T^2 log^2(qT))` is `0.084`
(logx=10) and `0.069` (logx=100).  The per-`q` ratios stay bounded
by ~0.16.

**AC2 summation check.**  From the ratio-character bound
\[
  \max_a |F_{q,a}|
  \le |A_0(q)|+\sqrt{\phi(q)}\,\|A_{\rm non}\|_2
  \le |A_0(q)|+\phi(q)\|K_{\rm off}(q)\|_F .
\]
Since `sum_{q<=Q} φ(q) ~ Q^2`, a uniform bound
`||K_off(q)||_F <= T log^C(qT)` gives
\[
  \sum_{q\le Q}\max_a |F_{q,a}|
  \ll Q^2 T\log^C(QT),
\]
which matches the AC2 target `Q^2 T x^ε` (logs absorb into `x^ε`).
Thus the pointwise-in-q `K_off` bound already suffices; moduli averaging
is not necessary, though a weaker averaged version could also work.

**Averaged BDHT/divisor route (step 2).**  Summing `mr==ns mod q` over
primes `q<=Q` converts the congruence to divisor weights of `mr-ns`;
standard large-sieve/BDHT/divisor estimates can control averaged second
moments of prime sums in AP, but the product congruence of four
prime-power variables remains parity-sensitive.  No proof obtained.

**Next decision.**  `||K_off(q)||_F^2 << T^2 log^C(qT)` (pointwise or
averaged) is the final clean AC2 sufficient target.  If no new
four-prime/fourth-moment estimate appears, pause AC2 and pivot.

## Three closing routes tried one by one

### Route 1: complete-family fourth-moment difference
Starting from
\[
  \|K_{\rm off}\|_F^2
  =\varphi(q)^2\Bigl|\sum_r P_r(s)\overline{P_r(t)}\Bigr|^2
   -\varphi(q)\sum_{mr\equiv ns(q)}
     a_m(s)\overline{a_n(s)}a_r(t)\overline{a_s(t)},
\]
the diagonal/main terms (same residue / same character contributions) are
algebraically identical and cancel in the difference only after expanding
the smoother `a_n(t)`.  The remaining terms are four-prime products with
the off-diagonal congruence pattern; standard fourth-moment bounds for
complete families of Dirichlet L-functions control the total fourth moment
of the family but do not isolate this difference (they include the
same-character/diagonal piece that must be subtracted).  Applying the
family fourth moment to both terms separately gives only
`O(phi(q)^2 T^4 log^C)` before cancellation, losing both the required
`T^2` and polynomial `phi` factors.  No proof of the difference bound was
obtained; the exact missing estimate is a **subtracted** fourth moment
with the same-character part removed.

### Route 2: genuine `max_a` / dispersion with bilinear structure
The dispersion method would require a bilinear identity for the
prime-power residue sums `P_r(t)` so that `max_a` can be converted via a
Cauchy/dispersion inequality into a double sum over shifts with a main
diagonal.  The explicit-formula coefficients `a_n(t)` are localized near
`log n≈t` and carry `Lambda(n)`, but the character twist/ratio produces
a product congruence `mr==ns mod q`; no bilinear/Type I–II variable
with independent summation lengths exists to apply dispersion.  This is
the same parity barrier as before; no proof obtained.

### Route 3: unconditional zero-pair repulsion at Lorentzian kernel
Using only unconditionally known zero-counting in unit intervals
(`N_chi(t+1)-N_chi(t) = O(log(qT))`):
- each character has at most `O(log(qT))` zeros in a unit interval;
- splitting `|gamma|,|gamma'|<=T` into unit boxes and using
  `w(u)<=1/(1+u^2)`, the box convolution gives
  \[
    |K_{ij}| \lesssim T\,(\log(qT))^2
  \]
  for every pair `i,j` (including `i!=j`);
- summing squares over `phi(q)^2` character pairs gives
  \[
    \|K_{\rm off}\|_F^2 \lesssim \varphi(q)^2 T^2 \log^4(qT),
  \]
  missing the target `T^2 log^C(qT)` by a factor `phi(q)^2`.
This crude zero-counting/repulsion bound cannot close the target.  Stronger
repulsion (Montgomery-type pair correlation, compact-support kernel, or
family orthogonality) is essential; no unconditional proof exists.

**Outcome.** All three closing routes fail quantitatively at the same
places: subtracted complete-family fourth moments lose `T`/`phi` factors,
dispersion lacks a bilinear variable, and zero-pair repulsion is far too
crude by `phi(q)^2`.  The AC2 target remains open and is paused.

## Historical methods tried one by one (spectral fourth moment, dispersion, Montgomery)

### 1. Spectral/Kuznetsov fourth moment of Dirichlet L-functions
Using the approximate functional equation for the complete family
`{L(s,chi): chi mod q}` gives asymptotic total fourth moments of size
`~phi(q)^2 log^C q` (for large q) with power-saving errors (Conrey,
Soundararajan, Young).  But:
- our object is a **short log-window zero-pair fourth moment** with
  `T`-dependence, not the standard central L-value fourth moment;
- subtracting the same-character diagonal requires shifted/mixed moments
  (Ratios-conjecture type);
- the known asymptotic constants/errors are for q large and t fixed or
  averaged; they do not give a uniform bound in `q<=Q<=x^{1-eps}` and
  `T<=x`.
No proof of the subtracted bound obtained.

### 2. Dispersion / Kloosterman for `mr==ns mod q`
Writing the congruence indicator via additive characters/Kloosterman sums
gives a four-variable sum with `Lambda(m)Lambda(n)Lambda(r)Lambda(s)`.
Dispersion (Linnik/BFI/Fouvry--Iwaniec) needs an independent bilinear
separation of variables and a smooth coefficient on one side; here both
pairs are short-window prime-power sums, and the multiplicative
congruence couples all four variables.  A Kloosterman expansion produces
moduli up to `q` but the resulting sum is again a four-prime correlation;
standard Kuznetsov/DFI bounds do not control it.  No proof.

### 3. Montgomery/random-matrix zero repulsion
Montgomery's form factor theorem (under GRH) applies to a compactly
supported Fourier test function.  Our kernel has Fourier transform
`e^{-2|xi|}`.  Truncating to `|xi|<=K` gives a compact-support kernel
with approximation error
`|w(u)-w_K(u)| = O(e^{-2K})`, so to make the error `<=x^{-A}` one needs
`K>=A log x/2`.  Montgomery's theorem's error terms depend on `K` (and on
`T`, `q`), and no uniform form-factor estimate at such growing `K` for all
`q<=x^{1-eps}` is known.  Random-matrix/GUE predictions and
Katz--Sarnak function-field families give heuristics/exact family
analogues but not the fixed-modulus integer theorem.  No proof.

**Outcome.** All three historical methods fail at the same quantitative
points: total fourth moments do not isolate the subtracted window,
dispersion lacks a bilinear variable, and Montgomery's compact-support
theorem cannot be made uniform with the exponentially small Fourier tail
required by the Lorentzian kernel.

## Internal-structure methods tried one by one

### 1. Averaging over moduli q
`ac2_offdiag_q_average_probe.py` already sums `||K_off||^2` over
q=5,7,11,13; range `off2/(T^2log^2(qT))<=0.16`, cumulative <=0.084.
Analytically, summing `mr==ns mod q` over q converts the congruence to
divisor weights of `mr-ns`.  Standard large-sieve/BDHT controls second
moments of prime sums in AP but not this four-prime product congruence;
no proof.

### 2. Principal/induced/primitive/real character splitting
`ac2_principal_real_probe.py` (q=5,7,11,T=30):
- `|K_{0,0}|` principal-principal contribution ~`5.8` (logx=10) or
  `5.1` (logx=100), nearly independent q;
- `max|F-K_{0,0}|` almost equals `maxF` (e.g. q=11: 393.6 total vs
  `K_{0,0}=5.8`, remainder 387.8);
- contribution involving the real character (index n/2) is significant
  but not dominant: max ~32.7 (q5), 84.2 (q7), 132.3 (q11) at logx=10.
Thus principal term is tiny/constant; real/order-2 characters are not
the sole source of the max—the complex complex terms dominate.  No
reduction to a smaller character class.

### 3. Conductor strata
For prime q, every nonprincipal character is primitive; only the
principal character is imprimitive (conductor 1).  Thus conductor
splitting cannot reduce the main nonprincipal terms for prime q;
composite q would require a separate family/conductor analysis, which
does not remove the primitive primitive complex cross terms.  No proof.

### 4. Functional-equation/conjugation symmetry
Zeros of `chi` and `bar chi` are conjugate; `K_{ij}` obeys conjugate
symmetry and `K` is PSD.  This reduces storage/turnover but does not
cancel the off-diagonal Gram energy: the finite ratios above are
computed after using the symmetry, and the `q`-dependent growth remains.
No new bound.

### 5. Prime-power residue / short-window decomposition
Explicit formula turns `P_r(t)` into prime-power sums localized in
`|log n -t|<=1/T`.  Splitting prime powers into primes/squares/higher
powers and using the short ratio window does not remove the product
congruence `mr==ns`; the prime-prime four-variable part is still
parity-sensitive.  No proof.

### 6. q,T regime splitting
For q small vs T, zero counts `N~T log(qT)` are large; for q large vs T,
fewer zeros but `q^2` character pairs still enter.  Splitting does not
yield a regime where trivial zero-counting suffices: unit-interval
zero-counting gives `||K_off||^2<=phi(q)^2 T^2 log^4(qT)`, missing the
target by `phi(q)^2`.  No regime closes.

### 7. Mean values / moments over q
Summing complete-family fourth moments over `q<=Q` might average errors,
but standard fourth-moment theorems are for central L-values/fixed t,
not the short-window zero kernel; and the subtracted diagonal is still
needed.  No proof.

**Outcome.** All seven internal-structure ideas leave the same core
unproved quantity: the subtracted complete-family short-window
off-diagonal fourth moment / four-prime product-congruence estimate.
Principal/real/conductor splitting is quantitatively insufficient;
moduli averaging and q,T splitting do not remove the parity-sensitive
product term.  AC2 remains paused.

## Automorphic/Kuznetsov relative-trace-formula attempt

Trying to identify `||K_off||_F^2` with a GL2 Kuznetsov/Petersson formula:
the product congruence in the residue expansion
\[
  \sum_{m r\equiv n s\ (q)} a_m(s)\bar a_n(s)a_r(t)\bar a_s(t)
\]
can be expanded by additive characters:
\[
  1_{mr\equiv ns(q)}=\frac1q\sum_{h\bmod q}
     e\bigl(h(mr-ns)/q\bigr).
\]
This produces four-variable prime-power sums of the shape
\[
  \sum_{m,r}\Lambda(m)\Lambda(r)\,e(h m r/q)\cdots,
\]
i.e. **product-phase bilinear sums**.  A Kuznetsov/Petersson formula is
normally built from Kloosterman sums
`sum_{a mod q*} e((m a+n a^{-1})/q)`, which contain an inverse `a^{-1}`;
the product phase `e(h m r/q)` has no `a^{-1}` and does not match a
Kloosterman sum directly.  Converting it would require a Poisson/modular
reciprocity step (Weil representation), which transforms the prime sums
into dual sums with changed variables and still leaves an averaged
product congruence; no clean relative trace formula results.

If one insisted on a GL2 relative trace formula (e.g. torus periods,
Waldspurger/Gross--Zagier type), the test function would need to encode
the short log window and arithmetic `Lambda` weights, and the spectral
side would involve automorphic forms of level `~q`.  Uniform spectral
bounds in the level aspect `q<=x^{1-eps}` with the required short-window
test function are not available (Petersson/Kuznetsov level-aspect losses
are the same BDHT/q-power obstructions encountered earlier).
Thus the automorphic representation route does not currently give the
`T^2 log^C(qT)` bound; it identifies the missing object as a level-aspect
relative trace formula/spectral moment theorem.

## Historical product-phase / trace-formula methods tried one by one

### 1. Bilinear product-phase sums (Vinogradov/Heath-Brown/Bombieri--Iwaniec)
Expanding the product congruence gives
\[
  \sum_{m,r}\Lambda(m)\Lambda(r)e(hmr/q).
\]
For fixed `m`, the inner sum over `r` is a linear von Mangoldt
exponential sum `sum_r Lambda(r)e((hm/q)r)`.  Classical Vaughan/Type
I--II bounds for prime exponential sums at rational frequency `hm/q`
give power savings in `q`, but the bound is uniform in `m` and depends
on `q`; summing over `m` with `Lambda(m)` loses the saving.  A double
large-sieve/Vaughan decomposition is needed to exploit variation of
`hm/q` with `m`; this returns a bilinear prime-pair correlation and does
not remove the product coupling.  Bombieri--Iwaniec's Kloosterman-fraction
method requires a phase with an inverse `a^{-1}`; Poisson/modular
reciprocity would be needed to reach it and changes the prime variables.
No proof.

### 2. Spectral fourth moments / additive divisor problem
Motohashi/Deshouillers--Iwaniec/Conrey--Iwaniec spectral methods handle
sums of divisor functions or fourth moments by converting to Kloosterman
sums and using Kuznetsov.  Our product-phase fourth moment is not a
divisor-function correlation and has no Kloosterman spectral kernel; the
known diagonal subtraction is for total L-value moments, not the
short-window zero-pair difference.  No proof.

### 3. Torus relative trace formula
The determinant congruence `mr==ns` is a torus-orbit condition, matching
Waldspurger/Gross--Zagier/Jacquet--Rallis relative trace formulas in
principle.  But those formulas require automorphic test functions/CM
periods; encoding the short log window and `Lambda(m)Lambda(n)Lambda(r)
Lambda(s)` weights is not a standard test function, and uniformity in
`q<=x^{1-eps}` is absent.  No proof.

### 4. Level-aspect Petersson/Kuznetsov
Petersson/Kuznetsov in the level-aspect (`q` large) has known losses
`q^{theta}` (Iwaniec--Luo--Sarnak, Blomer--Harcos--Milićević, Michel--
Venkatesh).  Even the strongest level-aspect bounds do not give the
uniform short-window fourth-moment estimate `T^2 log^C(qT)`; applying
them to the off-diagonal term loses at least a positive power of `q` or
requires fixed test functions.  No proof.

### 5. Finite-field / Weil representation / Katz--Laumon
Over `F_q[t]`, the Weil representation/Katz--Laumon Fourier transform
and Deligne/Laumon stationary phase handle product/Kloosterman phases
geometrically (as in Sawin--Shusterman).  But over `Z`, the arithmetic
`Lambda` weights break the finite-group Fourier symmetry; one can model
the congruence algebraically but cannot transfer the finite-field
abelian Fourier/Weil bounds to integer prime coefficients uniformly.
No proof for AC2; the function-field analogue is the only place where
this structural method is fully available.

## Selberg sieve / parity-barrier attempt

The Selberg parity problem concerns **lower bounds and asymptotics** for
prime tuples; AC2 `K_off` is an **upper bound** on an off-diagonal
fourth moment, so the upper-bound Selberg sieve is not immediately
excluded.  Try applying a dimension-4 Selberg upper-bound sieve to the
four-prime product-congruence sum
\[
  \sum_{m r\equiv n s(q)}
     |a_m(s)a_n(s)a_r(t)a_s(t)|.
\]
The explicit-formula coefficients `a_n(t)` are Gaussian-localized in
`|log n-t|<=1/T` (prime powers in intervals of relative width `1/T`).
Selberg weights `lambda_d` would replace the four prime indicators by
nonnegative sums over divisors and yield a main term proportional to a
singular series times the number of quadruples in the short windows;
error terms from the sieve weights require level of distribution up to
roughly the window lengths (`X/T`).

Obstructions:
1. **No oscillation/phase cancellation.**  Taking absolute values
   before Selberg turns the complex fourth-moment difference into a
   positive four-prime congruence count; the sieve gives only the
   singular-series/expected-count size, which is much larger than the
   required `T^2 log^C(qT)` bound (it loses the kernel/zero-pair
   cancellation).
2. **Level/modulus.**  The congruence modulus `q` can be as large as
   `x^{1-eps}` while the prime windows have length `~x/T`; a sieve level
   sufficient for four primes in these short windows is unavailable
   uniformly in `T,q`.
3. **Parity-breaking weights.**  GPY/Maynard multidimensional weights or
   Chen-type almost-prime weights break parity only for lower-bound/
   bounded-gap purposes; they do not produce the subtracted fourth-moment
   cancellation or the `q`-uniform level needed here.
4. **Function-field contrast.**  Over `F_q[t]`, Selberg/sieve can be
   combined with Frobenius/Weil cohomology to get square-root cancellation
   (Sawin--Shusterman); over `Z` no analogous finite-field trace controls
   the Λ-weighted product phase.

No proof obtained; Selberg upper-bound sieve cannot by itself isolate the
off-diagonal fourth moment at the required scale.

## Large-sieve upper-bound calculation with explicit prime-power coefficients

Insert the explicit-formula coefficients `a_n(t)` (Gaussian localized near
`log n≈t`, width `1/T`) into the residue sums `P_r(t)`.  The coefficient
L2 norm is
\[
  \sum_n |a_n(t)|^2
  \lesssim T^2 \sum_{n\approx e^t}\frac{\Lambda(n)^2}{n}
  \lesssim T\log x
\]
(using the average `Lambda(n)^2≈log n` and window length `~e^t/T`).

The additive-character large-sieve inequality for one modulus `q`, with
`N≈x/T` integers in the support window, gives
\[
  \sum_{r\bmod q}|P_r(t)|^2
  =\frac1q\sum_{h\bmod q}
      \Bigl|\sum_n a_n(t)e(hn/q)\Bigr|^2
  \le \Bigl(\frac{N}{q}+1\Bigr)\sum_n|a_n(t)|^2
  \lesssim \Bigl(\frac{x}{qT}+1\Bigr)T\log x.
\]
However, the total fourth-moment term carries a factor
`phi(q)^2 |sum_r P_r(s)\bar P_r(t)|^2`; Cauchy gives
`phi(q)^2` times a product of `sum_r|P_r|^2`, yielding at best
\[
  \phi(q)^2 \Bigl(\frac{x}{qT}+1\Bigr)^2 T^2\log^2 x,
\]
whose large-`q` part is `~ phi(q)^2 T^2 log^2 x` and whose small-`q`
part has `(x/(qT))^2`; neither matches the target `T^2 log^C(qT)`
without cancelling the `phi(q)^2`-term against the same-character
diagonal.  Large sieve by itself bounds the **total** fourth moment,
not the subtracted off-diagonal difference.

Regime splitting:
- q very small (`q≤x^{2eps}`): the crude zero-counting bound
  `phi(q)^2 T^2 log^4(qT)` is `x^{4eps}T^2...`, absorbable into `x^eps`;
- q very large (`q≥x^{1-2eps}`): the large-sieve factor `x/q` is at most
  `x^{2eps}`, but the `phi(q)^2` prefactor still needs diagonal
  cancellation;
- middle `q` (`x^{2eps}<q<x^{1-2eps}`): both losses persist.
No proof; the missing step is a **subtracted** large-sieve inequality for
the fourth moment.

## Seven upper-bound methods tried one by one

### 1. BDHT/Bombieri--Vinogradov second-moment method
For fixed `q`, BDHT/BV are statements averaged over moduli `q<=Q`, not over
residues for one fixed `q`.  Applying Cauchy to the fourth moment via
second moments of prime sums in residue classes gives the total bound
`phi(q)^2 sum_r|P_r|^2 sum_r|P_r|^2`; BDHT controls the averaged
second moment over `q`, but after summing over `q` the `phi(q)^2` factor
still requires the subtracted diagonal cancellation.  No proof.

### 2. Conrey--Iwaniec / Young fourth-moment template
Their proofs start from an approximate functional equation and expand
`|L(s,chi)|^4`; diagonal/main terms are evaluated and off-diagonal terms
are controlled by character orthogonality/large sieve.  Our object is a
short-log-window zero-pair fourth moment, with no approximate functional
equation of fixed Dirichlet-polynomial length; converting it back gives
the product-phase prime-power sum.  No proof.

### 3. Motohashi / Deshouillers--Iwaniec spectral method
These diagonalize additive divisor/fourth-moment off-diagonal sums by
expanding into Kloosterman sums and applying Kuznetsov.  Our product phase
`e(hmr/q)` lacks the inverse `a^{-1}` needed for a Kloosterman sum;
Poisson/Weil reciprocity changes prime variables without yielding a
Kuznetsov kernel.  No proof.

### 4. Shifted-convolution/spectral large sieve
Blomer--Harcos--Milićević/Michel--Venkatesh-type spectral bounds require
automorphic Fourier expansions/Kloosterman kernels; our four-prime
product congruence with `Lambda` weights has no automorphic spectral
expansion at level `q<=x^{1-eps}`.  No proof.

### 5. Selberg / GPY / Maynard upper-bound sieve
Upper-bound sieve (tried earlier) gives positive quadruple-count bounds
after absolute values, losing the complex zero-pair oscillation, and
GPY/Chen parity-breaking weights do not provide the subtracted fourth
moment or the required four-prime short-window level.  No proof.

### 6. Frame-potential / Welch linear algebra bound
Since `K` is PSD, the trivial upper bound is
`||K_off||_F^2 = ||K||_F^2 - sum_i |K_ii|^2 <= (tr K)^2`
(and rank/coherence bounds give upper bounds in terms of rank/trace).
In finite data `tr K=A_0~phi(q)T`, so `(tr K)^2~phi(q)^2T^2`, missing
the target `T^2log^C(qT)` by `phi(q)^2`.  Welch/frame-potential bounds
are mostly **lower** bounds on max coherence; they give no arithmetic
upper bound at the required scale.  No proof.

### 7. Function-field/geometric fourth moment
Over `F_q[t]`, Katz--Laumon/Deligne cohomology computes the subtracted
fourth moment for polynomial linear forms and gives square-root/Weil
bounds (Sawin--Shusterman); the diagonal subtraction corresponds to
removing trivial/principal cohomology and bounding primitive cohomology
via Bézout/Weil.  This is a genuine proven analogue, but the geometric
Frobenius trace has no integer analogue for `Lambda`-weighted product
congruences.  No transfer to AC2 over `Z`.

**Outcome.** All seven upper-bound methods fail at the same place: none
isolates the subtracted short-window four-prime product-congruence energy
at scale `T^2log^C(qT)`.  AC2 `K_off` remains an open target.

## Eight historical families for the four-prime product-congruence energy tried one by one

### 1. Circle method / Hardy--Littlewood / Vinogradov mean value
Major arcs give the singular series.  Minor arcs for the product phase
`e(hmr/q)` have a bilinear phase with nonzero mixed Hessian, so the
standard circle-method minor-arc treatment reduces to bilinear
prime-pair sums.  Vinogradov mean-value/decoupling bounds apply to
one-variable polynomial phases, not to the product phase with two
independent prime variables; no decoupling gain.  Major/minor split does
not close the term.

### 2. Shifted convolution of divisor functions (binary/higher d_k)
Binary additive divisor `sum d(n)d(n+h)` is known via Estermann/Ingham/
Deshouillers--Iwaniec/Motohashi spectral methods.  Higher `d_4` shifted
correlations and prime/Λ-weighted analogues are mostly open; their known
methods require Kloosterman/spectral expansions absent from the product
congruence.  No proof.

### 3. Dispersion / bilinear Kloosterman (BFI, Fouvry--Iwaniec, Zhang)
BFI-type dispersion needs either an independent bilinear variable or a
Kloosterman phase `a+a^{-1}`; the product phase `e(hmr/q)` lacks the
inverse and the prime-power variables are coupled symmetrically.  No
proof.

### 4. Selberg sieve / GPY / Maynard / Chen
Selberg upper-bound sieve loses the oscillatory zero-pair cancellation;
GPY/Maynard multidimensional weights and Chen almost-prime weights break
parity only for lower-bound/bounded-gap problems, not this subtracted
fourth-moment energy.  No proof.

### 5. Averaged multiplicative correlations / Chowla
Tao/MRT/Frantzikinakis--Host give averaged/logarithmic two-point Chowla
and related higher correlations.  For our Farey/product-congruence
version, averaged absolute Chowla is short by `Y/Q~Y^{0.52}`; the
short-window four-prime energy needs weighted/four-point cancellation,
not available.  No proof.

### 6. Spectral/automorphic fourth moments
Conrey--Iwaniec/Young fourth moments use AFE and character orthogonality;
Motohashi/Deshouillers--Iwaniec use Kloosterman/Kuznetsov.  Neither
applies to the short-window zero-pair kernel/product phase; level-aspect
Kuznetsov loses positive powers of `q`.  No proof.

### 7. Function-field geometric fourth moment
Over `F_q[t]`, Deligne/Katz--Laumon/Sawin--Shusterman compute the
subtracted fourth moment via étale cohomology/Weil bounds (primitive
cohomology bounded by Bezout/Weil).  This is a true proven analogue, but
there is no finite-field Frobenius trace for integer `Lambda`/`Mu`
weights, so it does not transfer.  No Z-side proof.

### 8. Random-matrix / GUE / CFKRS predictions
Montgomery/GUE/Keating--Snaith/CFKRS predict the size and repulsion
constants of fourth-moment/off-diagonal correlations.  They give
heuristics and exact moment conjectures, not unconditional arithmetic
upper bounds for fixed-modulus Λ-weighted product congruences.  No proof.

**Outcome.** All eight families fail at the same four-prime
product-congruence/parity term; the only proven geometric analogue is
function-field cohomology, unavailable for integer Λ/μ.
