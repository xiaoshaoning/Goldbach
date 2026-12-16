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
