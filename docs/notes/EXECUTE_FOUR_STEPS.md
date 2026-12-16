# Carrying out steps 1-4 on the single-residue / signed Z targets

## Step 1: Signed mu(k) sum for twin transfer

Start from the twin divisor expansion of Lambda(f+h) at cutoff N^theta:
    Lambda(f+h) = - sum_{d|f+h} mu(d) log d.
The large-divisor part (d>N^theta) is
    S2 = - sum_{f<N} Lambda(f) mu^2(f+h)
             sum_{d|f+h, d>N^theta} mu(d) log d.
Set d=(f+h)/k, so k<N^{1-theta}=N^{theta'}.  On squarefree f+h,
mu((f+h)/k)=mu(f+h) mu(k), hence mu^2(f+h) mu(d)=mu(f+h) mu(k).  Therefore
    S2 = - sum_{k<=N^{theta'}} mu(k)
           sum_{f<N, f+h==0 (k)} Lambda(f) mu(f+h)
             (log(f+h)-log k).
Write T_h(N)=sum_{n<N} Lambda(n) mu(n+h).  Subtracting the expected
(1/phi(k))T_h in each progression gives the **signed discrepancy**
    D_signed = sum_{k<=N^{theta'}} mu(k) [
        sum_{f+h==0(k)} Lambda(f)mu(f+h)(log(f+h)-log k)
        - (1/phi(k)) sum_n Lambda(n)mu(n+h)(log(n+h)-log k)
    ].
There is no max over residues a: the residue is fixed a=-h mod k, and the
k-sum carries the weight mu(k) (and log(f+h)-log k).

Consequences for bounding:
- Absolute/max_a formulation is unnecessary for twin.
- One can hope to exploit cancellation of mu(k) across k (or divisor-switch
  again to complementary divisors) instead of bounding each k term.
- However direct termwise bounds still need a uniform growing-k estimate;
  the signed sum itself is equivalent to the original large-divisor part S2,
  so a new signed large-sieve/dispersion input is required.  We have not
  proved cancellation of this signed sum; the exact new target is the
  display above.

## Step 2: AP substitution with single fixed residue (no max_a)

For twin and fixed modulus k:
    f = a+km, a=-h mod k; or f=km-h, f+h=km.
Forms in m:
    a1=k, b1=-h;  a2=k, b2=0;  determinant k^2 h != 0.
After gcd e0=k: a1'=a2'=1, Delta=-h (fixed); the residue a cancels as
before.  For fixed k and fixed h the Hughes/LWW fixed-form theorem gives
    sum_{m<=N/k} Lambda(km-h) mu(km) << (N/k)(log N)^{-c}
(for fixed forms; constants depend on k).
Because only one residue class occurs, no uniformity over a mod k is needed;
only uniformity in k remains.

For Goldbach diagonal:
    n=N-km, forms m and N-km; a=N mod k is fixed for each k, but the shift
    N and constant N grow; even k=1 gives growing-shift correlation
    sum_n Lambda(n)mu(N-n), outside the sub-polynomial shift cap of
    Hughes/OpenAI.  Thus Goldbach is harder than twin.

## Step 3: Small/large modulus split for fixed residue

Small moduli k<=exp(cL^kappa) (kappa<1/10 from the Type I band hierarchy):
- the direct AP Type I estimate (3.1) can in principle handle the
  congruence density 1/k;
- summing over k with 1/k weight:
      sum_{k<=K0} (N/k) L^{-c} ~ N L^{-c} log K0 ~ N L^{-c+kappa},
  and L^kappa is absorbed into a log power; the small range contributes
  N L^{-c+kappa} with c fixed by Hughes/OpenAI (not arbitrary A).
Large moduli K0<k<=N^{theta'}:
- trivial sum gives N log(N^{theta'}/K0) ~ N log N, too large;
- need a large-sieve/Farey/AF compression estimate for the fixed-residue
  (or signed mu(k) twin) AP deviations on large moduli;
- Alpoge-Furman Remark 7.2 weighted Farey large sieve covers character
  averages in the low-modulus range X<=Q^2 but not the fixed-residue/max_a
  sharp-T target; applying it to the signed twin sum is a possible next
  test but not proved.
Thus the small-modulus route is blocked only by fixed log exponent + large
tail; the large tail has no current analytic bound.

## Step 4: Goldbach diagonal and AC2

Goldbach diagonal:
- fixed residue a=N; no max_a, but forms after substitution n=N-km are
  m and N-km, with growing constant/shift N and coefficient k;
- even k=1 is outside the fixed-form/sub-polynomial shift regime of
  Hughes/OpenAI (log shift=log N).
- Some possible structure: N-n=km gives mu(N-n)=mu(k)mu(m) on coprime
  support; signed/divisor switching could reduce to fixed-shift correlations
  at complementary divisors, but no growing-shift theorem exists.

AC2 (EH_Lambda):
- here max_a is genuinely present in KLM's formulation
  sum_{q<=Q} max_a sup_{T'<=T} F_q(x,T';a) << Q^2 T x^eps;
- Alpoge-Furman finite compression / Gabor / rank-trace gives diagonal
  character averages and proportions of zeros; rank-trace is a lower bound
  on positive rank, not an upper bound on the pair-correlation form;
- weighted Farey large sieve (Remark 7.2) gives character averages with
  smooth modulus weights (1-q/Q)^2, not max_a/sharp T;
- thus AC2 remains open and the max_a obstacle cannot be dropped here.

## Summary of four-step outcome

1. Twin target reduced to a **signed mu(k)** discrepancy (no max_a); weaker
   than earlier absolute target, but still requires cancellation/uniformity
   across growing k.
2. AP substitution works with single residue (a=-h twin; a=N Goldbach) and
   removes residue-uniformity/max_a; twin still needs growth in k, Goldbach
   additionally growing shift N.
3. Small moduli up to exp(cL^kappa) are plausible via Type I AP density
   (sum 1/k only L^kappa), but large moduli up to N^{theta'} lack bounds;
   fixed log exponent also remains.
4. Goldbach diagonal stuck at growing shift; AC2 genuinely needs max_a and
   upper pair-correlation bound, still open.
