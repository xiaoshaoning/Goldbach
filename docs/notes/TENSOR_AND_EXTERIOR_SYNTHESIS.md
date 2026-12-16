# Tensor geometry for uniformity/family averaging + FF-parallel for signed cancellation

We split the remaining work as suggested:
(A) tensor geometry for uniform-in-growing-parameters in twin Type I/II;
(B) tensor geometry for family averaging in AC2;
(C) for the remaining two-point signed cancellation and arbitrary log
    saving, imitate the FF parallel (product sheaves/six functors, exterior
    incidence homology, tensor/amplifier powers).

## A. Tensor geometry for uniform growing parameters (Type I/II)

Goal: remove the U,K and tau(h) losses in the Type I/II estimates
    mu(d1 r+m0) R_Z(k1 r+c0) log(k1 r+c0),  d1<=U, k1<=K, c0~kd,
and the determinant sum km-d ell=h with k<=K.

Tensor-geometry blueprint:
- Build a placed tensor T whose labels record the local conditions at primes
  p dividing the coefficients d1,k1,c0,h and at primes in the roughness
  support Z:
    * local p-adic multiplicity/vanishing for p|k, p|d, p|h;
    * residue-class/Frobenius labels for congruence conditions mod p.
- The archimedean functional H(T) encodes the height/size of the parameter
  box (M~N/(kd) choices of r, or dyadic M,N for km-dell=h).
- The local functionals B_p(T) measure the p-adic divisibility/multiplicity
  of the tensor; the adelic product formula gives
      0 <= sum_p ( H(T) - B_p(U) ) <= log ||U||_2
  and can bound the product over primes dividing h or coefficients uniformly,
  without separately paying tau(h) or summing over primes.
- What this would buy: a bound of the form
      |S_I| << C^{omega(...)} ...  or  << N L^{-A}
  uniform in growing coefficients h,d,k, provided the local tensor allowable
  factors are bounded by a constant / polylog.

Caveats:
- Tensor geometry is designed for a **positive excess** of local
  multiplicities/prime contributions; for Type I/II we do not have a prime
  excess—only local compatibility conditions. The adelic inequality may
  yield only tautological/trivial bounds unless a genuine multiplicity
  excess is created (e.g. by amplification/tensor power) to beat the cost.
- Still, encoding local gcd conditions via tensor labels is the natural way
  to make uniformity in h,k independent of prime factorizations; this is a
  plausible first construction to test on small cases.

## B. Tensor geometry for AC2 family averaging

Goal: family average over moduli q<=Q and residue classes a mod q:
    sum_{q<=Q} max_a sup_{T'<=T} F_q(x,T';a) << Q^2 T x^eps.

- OpenAI ERH tensor geometry already uses residue labels mod q and one
  Frobenius conjugacy class; a family version would need one tensor for each
  q (or a combined tensor with labels q) plus an averaged adelic inequality.
- The copying of residue labels handles the q-dependence uniformly in
  principle; the product formula can sum over moduli q<=Q without a
  cyclotomic lcm of degree exp(cN^theta) if labels are kept local.
- Two essential missing modifications:
  (1) resolution: tensor budget m<=X^{1/2-eps} detects excess delta>=m^{-1+eps}
      >= X^{-1/2+eps}; EH/AC2 discrepancies are at or below N^{-1/2}; need
      m^{1+o(1)}<=X or aggregation over moduli;
  (2) two-point/phase information: AC2 needs a quadratic/HS pair-correlation
      bound, whereas tensor functionals are one-sided linear valuations; need
      a signed/bilinear tensor functional or replacement by AF finite
      compression/rank–trace (which gives lower rank bounds only).
Thus tensor geometry can plausibly organize family averaging, but two
structural modifications are required.

## C. FF parallel for the signed two-point core: exterior tensor complex

FF counterpart: product of two mu-forms uses the product of discriminant
sheaves/trace functions
    F_mu boxtimes F_mu,  trace via six functors / additive convolution;
for a bilinear/determinant relation, the corresponding trace sum is over
a variety of matrices.

Z parallel built from our incidence homology:
- Take two copies of the integer exterior algebra Lambda(V) (one for d,
  one for m).  The basis [d] tensor [m] has degree omega(d)+omega(m) and
  parity sign
    mu(d) mu(m) = (-1)^{omega(d)+omega(m)}
  (tensor product, not wedge, so shared primes do not kill the class).
- The Type II sum runs over matrices [[k,d],[ell,m]] with determinant
    det [[k,d],[ell,m]] = k m - d ell = h.
  Define the tensor/chain model
    C_*^{(h)} = direct sum_{k m - d ell = h, ranges}
                    ([d] tensor [m]) (with weights c_V(ell), R_Z, k<=K).
  Its alternating parity trace is the signed Type II sum:
    sum_{km-dell=h} (-1)^{deg([d] tensor [m])} mu? weights
      = sum mu(d)mu(m) weights.
  This is the Z analogue of the product trace sheaf pulled back to the
  determinant hypersurface det^{-1}(h).
- The geometry is the determinant hypersurface in A^4; the six-functor
  analogue is integration over the fibre of det: M_2 -> A^1.
- Obstruction: the homology rank is large (one class per squarefree d,m
  pair); no small-model/compression with purity/weight bound is known.
  The missing estimate is a uniform Frobenius/trace bound on this
  determinant hypersurface with Möbius coefficients, exactly the analytic
  Type II core (adapted LWW transfer).

## D. Arbitrary log saving: imitate FF exponential saving

FF uses q^{d(1-c)} (exponential in degree) which beats any n^A.
Z current fixed-form methods give only L^{-c} (fixed c), not N/L^A for
all A.
Ideas imitating FF:
- Tensor/amplifier powers: taking k-fold tensor/amplifier moments in
  Hughes/LWW/OpenAI raises the log-saving exponent with k (at cost in
  constants/thresholds); whether arbitrary A can be reached without
  breaking modulus uniformity is unresolved.
- Alternatively choose a single fixed A large enough in the transfer:
  inspect Huang-Li/Cantarini and Murty-Vatwani bookkeeping to see if the
  required A depends only on a fixed number of sieve/truncation losses
  (if finite fixed A0 suffices, fixed-exponent results might suffice once
  uniformity is handled).  This is a concrete bookkeeping task.

## Summary of division of labour

- Tensor geometry: uniform local conditions for growing k,h in Type I/II
  (caveat: needs genuine excess); family averaging of residue labels for
  AC2 (caveat: resolution and two-point functional).
- FF-parallel exterior tensor homology: exact chain model for the signed
  Type II determinant sum mu(d)mu(m); missing small-model/weight bound.
- FF-parallel tensor amplification or finite-A transfer reduction:
  arbitrary log saving.
The analytic core remains the same, but each piece now has an explicit
Z parallel matching the FF proof structure.
