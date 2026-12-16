# Attempting the five modifications for tensor geometry + AC2

We try items 1-5 proposed for making tensor geometry/compression usable for
AC2 / EH_Lambda.  Summary: item 4 (sharp cutoff smoothing) is partly
feasible; items 1,2,3,5 are structurally blocked.

## 1. Two-point/bilinear signed tensor functional

Idea: represent the pair-correlation quadratic form via a tensor product
or Hermitian pairing:
    F_q = <psi_q, psi_q>   (zero-side quadratic form),
with psi_q = sum_{chi,rho} chi(a) x^{i rho}.
Could define a tensor functional H(T x T*) or J_2(T,U) and use an adelic
pairing.

Obstruction:
- Tensor geometry's H,P,J measure archimedean size and local p-adic
  divisibility of an integral polynomial tensor.  The zero-side vector
  psi_q involves complex phases e^{i rho log x}/rho whose Hermitian
  pairing is a phase correlation of zeros; this is not an integral
  algebraic tensor or local valuation.
- There is no local-global product formula for the phase pairing
  <psi_q,psi_q>; F_q is already positive/quadratic and finite compression
  G=sum m vv^T is Hermitian but its entries are transcendental explicit
  formula kernels, not integer tensors to which J≤H applies.
- An exterior/signed pairing of [d]x[m] gives parity signs but no complex
  phase correlation between distinct zeros/characters.
Status: no construction; one-sided valuations cannot encode the complex
phase pairing/off-diagonal chi1!=chi2.

## 2. Improve multiplicity budget m^{1+o(1)}<=X or aggregate moduli

(a) Improve m^2<=X to m^{1+o}<=X:
- The exponent 2 comes from the tensor/moment construction (Part IV/V
  frequency budget sum over n m^{2+50}=o(X)) and from quadratic tensor
  products.  Making it linear would require replacing the quadratic
  multiplicity/frequency cost by a linear-cost construction (e.g.
  exterior/antisymmetric or sparse tensor), which changes the central
  analytic lemma and is not present in the ERH paper.
(b) Aggregate moduli first:
- EH failure total N/L^A over ~N^{theta} moduli gives some q with excess
  N^{1-theta}/L^A, which is below sqrt N for theta>1/2; individual
  tensor resolution remains X^{-1/2+eps}.
- Combining all q congruence/Frobenius conditions requires
  K=Q(zeta_M), M=lcm_{q<=N^theta}q, degree d>=phi(M)>=exp(cN^theta);
  the tensor theorem's threshold X_0(d) depends on d and exceeds X=N.
- A union of conjugacy classes cannot be fed to the single-class tag test;
  band locations/environment ~N^theta cannot fit in m^B components.
Status: structural; no construction.

## 3. Family-uniform tensor inequality over q<=Q with max_a

Idea: form placed tensors T_{q,a} with residue labels a mod q, and sum
over q<=Q; use adelic product formula locally for each q.

Obstruction:
- For each fixed q the adelic inequality applies, but summing over Q
  moduli requires a uniform/aggregated inequality over ~Q structures.
  Direct sum of tensors costs sum H(T_q) (linear in Q), losing q-sum;
  the product formula has no convexity/averaging over families of
  different number fields/Galois groups.
- max_a requires keeping residue labels for all a mod q; copying labels
  increases rank/height by phi(q); no compression.
- The Frobenius conditions mod q live in different cyclotomic fields;
  forming a family tensor needs a common tensor/ring and uniform local
  bounds, not available.
Status: no family-uniform tensor theorem.

## 4. Sharp height cutoff T vs smooth/Gabor windows

This is partly feasible:
- Dyadically split |gamma|<=T into O(log T) blocks [T/2,T], use smooth
  Gabor/window compression on each block.
- Approximate sharp indicator by smooth cutoffs with transition width
  1/log T; error controlled by zero-counting N(T,q)~T log(qT) and
  bounded coefficients, giving O(log T) or O(T log(qT)/log T) losses.
- Since AC2 target has Q^2 T x^eps (any eps>0), logarithmic/dyadic losses
  can be absorbed into x^eps with eps adjusted, and derivative losses in
  the convolution kernel are bounded by zero-counting.
Obstruction:
- The smoothing error near the cutoff requires a bound on zero density in
  short vertical intervals; standard Riemann-von Mangoldt/Jensen gives
  O(log T) average but pointwise max over T' and q may need upper
  bounds on N(t+h,q)-N(t,q). Under GRH, zero density estimates/local
  counting are available with log factors, likely absorbable.
Status: sharp cutoff is not the primary obstruction; can be handled by
dyadic smoothing if a smooth-compression HS upper bound exists.

## 5. Upper HS bound replacing rank-trace lower bound

Rechecking the rank-trace algebra:
    rank P >= 2 tr P + 4 tr Q - 4b - ||P+Q||_HS^2
is equivalent to
    ||P+Q||_HS^2 >= 2 tr P + 4 tr Q - 4b - rank P,
i.e. it gives a LOWER bound on the HS norm, not an upper bound.
Even a lower bound on rank P (e.g. simple/on-line zero proportions from
Alpoge-Furman) only weakens this lower bound; it cannot upper-bound the
HS norm/pair-correlation form F_q.
To get an upper HS bound one needs the prime-side second moment itself
(Montgomery-Vaughan/BDHT), which is the desired AC2 estimate; or an
additional upper eigenvalue bound/different inequality not present.
Status: direction is fundamentally wrong; item 5 cannot work.

## Overall

None of items 1-5 yields a proof of AC2; item 4 is feasible smoothing
bookkeeping, items 1,2,3,5 face structural obstructions.  AC2 remains
open; the closest viable route is still a direct prime-side second-moment/
weighted Farey large-sieve upper bound or a new two-point spectral/tensor
functional.


## 6. Refining item 4: smoothing error and the φ(q) obstruction

Let us make the dyadic smoothing argument more quantitative.

For a height range of length H (transition region near a cutoff), the
trivial bound on the pair-correlation functional restricted to zeros in
that height range is (by Cauchy/trivial KLM (8) with T replaced by H)
    F_q(E_H) << H * (φ(q) log(qT))^2
(up to constants), because the number of zeros in the height interval is
O(φ(q) H log(qT)) and the pair kernel 4/(4+(γ1-γ2)^2) is bounded by1.

The AC2 target is φ(q) T x^eps.  Thus the smoothing error is acceptable
only if
    H φ(q)^2 log^2(qT) <= φ(q) T x^eps
  <=>  H <= T x^eps / (φ(q) log^2(qT)).
For q up to x^{1-4eps} and T as small as x^eps (the AC2 lower endpoint),
this forces
    H <= x^{2eps} / (φ(q) log^2) ~ x^{2eps - (1-4eps)} / log^2
      = x^{-1 + 6eps} / log^2,
which is exponentially small in log x, not a fixed log/dyadic width.
Any smooth cutoff with such an exponentially narrow transition has
derivative bounds blowing like H^{-C}=x^{C(1-6eps)}, which destroys
the smooth window/Gabor compression estimates (which require derivative
costs polynomial in log x).

At large T~x, H=O(1) would suffice for q<=x^{1-4eps} because
H φ(q)^2 ~q² versus φ T ~q x; ratio q/x<=x^{-4eps}.  So smoothing is
fine at the high-T end, but fails at the low-T end T~x^{eps} where
q can be much larger than T.

Alternative: sharp max over T' can be approached at a zero cluster; even
if the dyadic smooth cutoff controls average T, controlling sup_{T'<=T}
requires an upper envelope/majorant over the boundary, which has the same
φ(q) H issue or needs a separate zero-density/repulsion bound for clusters
uniform in q.

Conclusion for item 4:
- dyadic/smooth conversion is harmless in the large-T regime;
- in the short-T range x^{eps}<=T<<q (which is exactly part of the open
  AC2 range), smoothing requires exponentially narrow transitions or a
  uniform zero-cluster bound, neither available.
Thus sharp-T is not fully solved; the φ(q) factor in the trivial boundary
bound blocks a simple log-width smooth approximation.

## 7. Can using two boundaries/further smoothing fix low-T?

We test whether using two smooth cutoff boundaries (upper/lower or two
sides of a dyadic window) can cancel the boundary error.

Let psi_T be the sharp zero sum |gamma|<=T, and let E_+ be zeros in
(T,T+H], E_- zeros in (T-H,T]. Two smooth approximations:
  upper: includes all <=T plus E_+ (smoothed),
  lower: includes all <=T minus E_- (smoothed).
Averaging them gives the sharp sum plus (E_+ - E_-)/2.
- The **linear cross term** with psi_T is
      <psi_T, E_+ - E_->,
  which can be made to cancel only if the boundary density/weights above
  and below T match exactly; zeros are discrete, so there is no exact
  cancellation, and a trivial bound still has one boundary/interior pair:
  O(phi(q)^2 H T log^2) in the worst case (or H phi^2 log^2 using local
  pair estimates).
- Even in the best symmetric-average case where the linear cross term is
  removed, the remaining quadratic boundary term is
      ||E_+ - E_-||^2_pair ~ H (phi(q) log(qT))^2,
  the same H phi(q)^2 factor as before.
- More boundaries (multi-level smooth partition, Richardson cancellation)
  cannot beat the quadratic term unless the local zero mass in the
  boundary strip is much smaller than phi(q)Hlog(qT), i.e. unless one has
  a uniform zero-repulsion/cluster bound or an averaged-over-T result.

Required width remains
    H <= T x^eps / (phi(q) log^2(qT)).
For T~x^eps, q~x^{1-4eps}, this is H<=x^{-1+6eps}, impossible for smooth
windows whose derivative costs are polynomial in log x.
Thus two boundaries only trade linear vs quadratic boundary errors; they
do not remove the phi(q)^2 H obstruction.

What would help instead:
1. a bound on boundary zero mass of size O(H phi(q) log) times interior
   with cancellation (dispersion/large sieve), not absolute phi^2;
2. averaging the cutoff position over an interval so rare clusters are
   controlled by a second moment (but max over T'<=T still needs a
   maximal inequality);
3. avoid height smoothing entirely: use the direct explicit formula for
   F_q with sharp cutoff and control via spectral/summed character
   estimates (the original AC2 problem).
