# Attempts to resolve the four Goldbach-Z obstacles

We take the four blockers recorded in GOLDBACH_Z_ASSEMBLY_ATTEMPT.md and try
to resolve or sharply reformulate each using Grothendieck six functors,
Alpoge's D, AF finite compression, and exterior homology.

## Obstacle 1: finite-dimensional pure cohomology with trace = integer mu

Claim: in the strict finite-conductor geometric sense this is impossible
with uniform Betti bounds independent of the interval length N.

Reason:
- A pure l-adic sheaf/trace function on an algebraic family over Z[1/S]
  (or over a fixed finite field F_p) evaluated at an integer variable n
  depends on n only through its residue class modulo p (or modulo a fixed
  conductor).  Its trace is a finite-conductor function: the conductor
  (and Betti numbers of cohomology) is bounded independently of N.
- Integer mu(n) depends on the parity of the number of prime factors of n,
  involving primes up to n.  On an interval of length N it has unbounded
  prime-factor complexity (linear/automatic complexity grows with N); no
  fixed finite-conductor/periodic trace function can equal mu(n) for all
  n<=N with uniform Betti numbers.
- The exact integer incidence/exterior homology has the correct trace
  (chi~ Delta(P_n)=mu(n)) but its rank is ~#squarefree integers in the
  interval, i.e. grows linearly in N; this is why "uniform Betti bounds"
  cannot hold in a strictly finite cohomology.
- A finite-dimensional matrix representation with the desired trace does
  exist (e.g. diagonal matrix diag(mu(n)) on the interval or the Redheffer
  incidence matrix whose determinant is the Mertens sum), but its dimension
  is >=N and there is no prime-side formula for its cohomology/traces.

Reformulation (what can be true):
- Use a finite compression whose size grows with N (as in Alpoge--Furman:
  d~N(T,2T), not small) and whose trace/HS norm are computable from the
  prime side; or
- require an absolute/arithmetic cohomology (M1) with Frobenius operator
  whose conductor/Betti naturally encode unbounded prime factors.  No such
  theory exists in current geometry.
Thus obstacle 1 cannot be resolved by finite-dimensional pure cohomology
with uniform Betti bounds; the requirement itself must be replaced by a
growing-compression or absolute-cohomology framework.

## Obstacle 2: additive convolution coupling n+(N-n)=N

This obstacle CAN be formally resolved by Grothendieck's six-functor
formalism once finite-conductor sheaves for the two arithmetic factors
exist.

Let G_a be the additive group (over a finite field or over Z[1/S] with a
suitable coefficient category).  Suppose F_Lambda and F_mu are sheaves
whose trace functions t_Lambda(n), t_mu(m) encode the two arithmetic
factors.  Define the additive convolution sheaf
    F_conv := R add_! (F_Lambda boxtimes F_mu),
where add: G_a x G_a -> G_a, (n,m) |-> n+m.
Its trace at N is (by the Grothendieck trace formula / proper base change)
    t_conv(N) = sum_{n+m=N} t_Lambda(n) t_mu(m),
exactly the Goldbach/twin correlation (for twin use add composed with
translation m -> m-h).
Thus the multiplicative prime-factor structure (in F_mu) and additive
relation n+m=N are coupled by the six functors, not by a Hopf algebra on
the exterior incidence complex.

Betti/conductor bounds:
- Deligne/Laumon Fourier transform turns additive convolution into tensor
  product of Fourier sheaves; trace functions form a ring under additive
  convolution;
- Beyl's bound gives Betti numbers/codimension of the convolution in terms
  of ranks and Swan conductors of the inputs;
- in the FF proof this is the sheaf-theoretic content of summing mu over
  linear forms/affine boxes, but over Z the required F_mu does not exist.

So obstacle 2 is resolved conceptually/conditionally: no additive Hopf
differential on the exterior algebra is needed if one has trace sheaves.
The remaining missing object is exactly F_mu (and F_Lambda) with growing
conductor, i.e. obstacle 1/3.

## Obstacle 3: sub-polynomial shift/modulus caps in Hughes/LWW/OpenAI

These caps come from the finite-residue comparison/block determinant method:
  log h < 3(log X)^{1/A},  log l <= O((log X)^{15/A}),  A>=1000 (or >22).
In the six-functor/sheaf formulation, uniformity in shift h and modulus k
is a **uniform conductor/geometric monodromy** question for the convolution
sheaf:
  conductor(F_conv along parameter k,h) <= poly(log N) uniformly?
If one had trace sheaves F_Lambda,F_mu of conductor polynomial in the
parameters, Fourier transform of G_a and Deligne's purity would give
uniform bounds without the LWW block cap (the cap is an artifact of the
bounded-independence residue comparison and cannot be removed inside that
proof).

However no finite-conductor sheaf F_mu exists (obstacle 1); thus the
geometric uniformity is unavailable.  The AF finite compression/Gabor frame
also has parameters growing with T/log and does not supply a uniform family
over moduli k.

Status: no proof; the required replacement is a uniform-conductor sheaf
realization of mu (or of the incidence homology) with conductor controlled
in h,k.

## Obstacle 4: 1/k normalization and large-sieve N^{theta'/2} loss under max_a

In the sheaf setting:
- character orthogonality writes AP deviation as (1/phi(k)) sum_chi D_chi;
  with Deligne/Weil bounds each D_chi has a square-root/conductor bound,
  and the 1/phi(k) normalization is retained exactly (no triangle loss
  beyond sqrt(phi(k)) if one uses Cauchy over characters).
- The ordinary large sieve loses N^{theta'/2} because it bounds the
  L^2 norm of the coefficient sequence only, ignoring arithmetic
  cancellation.  A sheaf large sieve / Deligne bound applied to the twisted
  character sums would instead give Frobenius trace bounds:
      |D_chi| <= C q^{1/2} * conductor,
  and summing over k<=N^{theta'} with Cauchy/weights can absorb the moduli
  count if the saving in q is polynomial (not merely log).
- For the desired log-saving target, per-k cancellation must beat N^{theta'}
  in aggregate; this is exactly the "large sieve for trace functions /
  bilinear Kloosterman sums" in the FF proof (Bagshaw/Sawin).  Over Z no
  such trace-function large sieve exists for mu because F_mu is missing;
  the ordinary large sieve is insufficient by N^{theta'/2}.

Could one avoid max_a using character summation? For a fixed k, max_a
requires off-diagonal chi1!=chi2 or direct Deligne bounds on each D_chi;
Cauchy over characters gives
  max_a |S_{k,a}| <= (1/sqrt(phi(k))) (sum_chi |D_chi|^2)^{1/2}.
Even if each |D_chi| <= C N^{1/2}, this gives N/√k? Wait N^{1/2}/???:
(1/√phi)*(√phi * N^{1/2})=N^{1/2}, not 1/k saving; Deligne-type bound
for twisted Lambda*mu would need to be uniform and much smaller than
N^{1/2} to beat trivial N/k.  This is the same gap.

Status: obstacle 4 is formally tied to obstacle 1/3; no resolution without
a trace-function/Deligne bound for integer mu.

## Summary

- Obstacle 1: impossible in the strict finite-dimensional pure/uniform-Betti
  formulation; must replace by growing compression/absolute cohomology.
- Obstacle 2: conditionally resolved by Grothendieck six functors additive
  convolution R add_! (F_Lambda boxtimes F_mu) / Fourier transform; no
  ad-hoc Hopf differential needed.  Missing inputs: F_mu,F_Lambda.
- Obstacle 3: would be resolved by a uniform-conductor geometric family;
  LWW cap is method-specific and not removable inside that method.
- Obstacle 4: would be handled by sheaf/Deligne large sieve retaining the
  1/phi(k) normalization; ordinary large sieve remains short by
  N^{theta'/2}, and no integer trace-function analogue exists.
The four obstacles collapse to the same missing geometric object: a pure
trace sheaf/absolute cohomology for integer mu with conductor controlled
in growing shift and modulus (M1').
