# Tensor geometry applied to the two remaining Z inputs: AC2/EH_Lambda and twisted EH_mu

Re-reading the tensor-geometry work (ERH proof; BIG_THEOREM_TENSOR.md,
TENSOR_IMITATION.md, PLAN_Z_TENSOR.md) specifically against the two actual
gaps:
  (I) AC2 / EH_Lambda(theta>1/2)  (averaged zero pair-correlation),
  (II) twisted EH_mu with growing modulus k<=N^{theta'} and shift h (fixed h
       for twin, h=N diagonal for Goldbach).

## 1. Tensor-geometry resolution and the sqrt(X) barrier

The ERH/tensor machine runs on regular data:
- fixed Galois extension K/Q of degree d, Frobenius conjugacy class h^{-1},
- auxiliary prime q splitting completely, multiplicity m=q^u,
- band L of log-length log q, collection H of ~log m components,
- scale X with multiplicity budget
      m^{2+50} <= X  =>  m <= X^{1/2 - eps}.
- The arithmetic input (Thm 5.5) needs a **persistent prime excess**
      sum_{p in band, Frob=h^{-1}} (1/d)[K_v:Q_p]/d * (log p)/p-ish
         >= log q + m^{-1+eps}.
  The surplus m*delta must dominate the allowance O(log m) from the tensor
  construction, so the smallest detectable excess is
      delta >= m^{-1+eps} >= X^{-1/2 + O(eps)}.
- Geometric construction (Thm 5.6) gives a family with excess positive of
  size c0 A - o(A) for any regular data; contradiction as A=log m -> infinity.

Thus tensor geometry resolves (proves ERH) an excess at or above the
square-root threshold X^{-1/2+eps} from an **off-line zero** (persistent
prime excess over a band).  It is one-sided (valuations/divisibility) and
for one fixed Galois structure.

## 2. Target (I): AC2 / EH_Lambda

### (a) EH failure excess is below the sqrt barrier
If EH_Lambda(theta), theta>1/2, fails at scale N (summed over moduli),
pigeonhole gives q<=N^theta, y, a with
  |psi(y;q,a)-y/phi(q)| >= N^{1-theta}/log^A N.
Converting to log p/p weighted excess over the expected class:
  delta_EH ~ N^{-theta}/log^A N.
Trying the tensor machine with maximal multiplicity m<=N^{1/2-eps}:
  m * delta_EH <= N^{1/2-theta-eps}/log^A N -> 0.
So the tensor method cannot even see the excess; it would need either
theta<=1/2 or a multiplicity budget m~N^theta (currently m<=N^{1/2-eps}).

### (b) Multi-modulus averaging cannot be packed into one tensor
- EH sums over q<=N^theta and max_a.  A congruence p==a (mod q) is a
  Frobenius condition in Q(zeta_q); combining all q requires
  K=Q(zeta_M), M=lcm_{q<=N^theta}q, degree d>=phi(M)>=exp(c N^theta).
  The threshold X_0(d) in the tensor theorem depends on d (regularity
  constants), so d=exp(cN^theta) pushes X_0(d) beyond X=N.
- The tag test (Thm 5.5) applies to a single Frobenius class; a union of
  classes C_i (or max over a/q) has no single local datum whose Frobenius
  indicator is "exists q<=N^theta".
- The band E must be a union of at most m^B intervals, but EH failure
  locations y_q (one per modulus) are ~N^theta arbitrary points; packing
  them requires m^{2B} >= N^theta, incompatible with the m^2<=X budget.

### (c) AC2 is a second-order/on-line zero-pair condition, not an excess
AC2 bounds
  sum_{q<=Q} max_a sup_{T'<=T} F_q(x,T';a) << Q^2 T x^eps,
where F_q is quadratic in zero sums (an HS/second-moment object).
Tensor functionals H,P,J are additive/convex one-sided valuations on a single
tensor; there is no bilinear/two-point tensor functional (PLAN_Z_TENSOR §6).
Explicit formula maps pair-correlation deviations to second-order weighted
prime correlations, not a persistent first-order excess of positive weights
over a union of log-bands.  No way to linearize F_q into the tensor excess
(Thm 5.5) was found.

Conclusion for (I): tensor geometry as stated cannot prove AC2 or
EH_Lambda(theta>1/2).  Needed modifications:
  - increase multiplicity budget from m^2<=X to m^{1+o(1)}<=X (unknown, tied
    to Part IV/V frequency cost);
  - average tensor bounds uniformly over a family of moduli/Galois groups
    (absent);
  - add a two-point/signed tensor functional (absent).

## 3. Target (II): twisted EH_mu

### (a) Divisibility vs parity/two-point signs
Tensor geometry detects p | n via the product formula/Fermat/Vandermonde and
controls one-sided valuations.  Twisted EH_mu needs cancellation of
Lambda(n) mu(n+h): mu is parity of prime factors, not a divisibility
indicator, and the sum is signed.  A literal tensor transcription would
need a persistent excess for squarefree/parity correlations
  sum_{n in E} mu(n) Lambda(n+h)  vs expected,
which is a two-point Chowla-type statement, not a one-sided excess.

### (b) Squarefree linear forms is the same barrier
For a product of linear forms Q(g)=prod_i(a_i+gM_i), requiring p^2 | Q(g)
and comparing to expected |E|/p^2 is an averaged level-of-distribution
problem.  The tensor machine has no product formula for the parity of
valuations and no two-point tensor; converting to a squarefree second moment
over p^2 would require proving the sought after distribution first
(TENSOR_IMITATION Part C).

### (c) Growing modulus and shift
The regular data fixes K,Q,h,q; the implied thresholds/uniformity depend on
the fixed forms/coefficients.  Growing modulus k<=N^{theta'} and growing
shift h=N change the forms/height in every term:
- the multiplicity/height bound log H=m log q + A log q is tied to fixed q;
- Frobenius conditions for all k again require cyclotomic lcm of degree
  exp(cN^{theta'}) and fail uniformity;
- the band localization for shifted forms a_i+gM_i depends on g/h and
  cannot be represented by a fixed union of m^B log-intervals;
- OpenAI two-point/Hughes/LWW linear-forms work gives the separate
  sub-polynomial cap (A>=1000, log h<3(log X)^{1/A}, log k<O((log X)^{15/A})),
  same finite-residue-comparison obstruction.

Conclusion for (II): tensor geometry cannot directly supply twisted EH_mu;
the missing requirements are a signed two-point functional, parity/squarefree
encoding, and uniformity over growing shift/modulus families.

## 4. What would make tensor geometry applicable?

Minimal modifications, each currently unavailable:
(T-a) Multiplicity budget m^{1+o(1)}<=X instead of m^2<=X, making EH excess
      N^{-theta} detectable at m~N^theta.
(T-b) A family-uniform / averaged tensor inequality over many Galois
      extensions or moduli, replacing single-structure Thm 5.5.
(T-c) A bilinear/two-point tensor functional with signed weights, replacing
      one-sided placed-tensor valuations.
(T-d) A parity/squarefree encoding in the adelic product formula (product
      formula sees multiplicities, not mu(n)=(-1)^{Omega(n)}).
No such theorem is in the current ERH/tensor-geometry or two-point papers.

## 5. Status

Tensor geometry is sharp at the square-root barrier and for fixed
single-structure one-sided prime excess.  Both remaining Z inputs lie
outside its current scope:
- AC2/EH_Lambda needs averaged second-moment/pair-correlation control below
  or at sqrt scale across moduli;
- twisted EH_mu needs signed two-point parity cancellation uniform in growing
  modulus/shift.
No proof obtained from tensor geometry; the two inputs remain the exact gaps
for Goldbach/twin over Z.
