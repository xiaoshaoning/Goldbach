# Imitating LWW SL2 primitive-vector + DI/BFI spectral + modular-symbol cohomology

Goal: attack the signed Twin Type II determinant sum
    T3W = sum_{km-dell=h, k<=K} mu(m)logm mu(d)c_V(ell) W(dell)
(equivalently QY fraction equality (D+h)/k=(D'+h)/k') by imitating:
1. LWW's SL2 primitive-vector operator framework,
2. Deshouillers--Iwaniec / BFI spectral shifted-convolution theory,
3. modular-symbol/Eisenstein cohomology for determinant-preserving
   moves and the truncation boundary,
4. tensor/adelic local bookkeeping for gcd/roughness/gcd(k,k_f).

## 1. SL2 parametrization of determinant matrices

Write M=[[k,d],[ell,m]], det M = h.  For fixed nonzero h, every integral
2x2 matrix of determinant h can be described via Smith normal form:
    M = gamma_1 diag(a,b) gamma_2,   gamma_i in SL_2(Z),  a*b=h,
with finitely many divisor types (a,b) of h.  For h=2: diag(1,2) or diag(2,1).
The positivity inequalities k,m,d,ell>0 and cutoffs k<=K, d>U, ell>V
cut out a region in the space SL2(Z)-orbit / upper half-plane fundamental
domain.  LWW's primitive-vector operators are the arithmetic version of
summing over these orbits: primitive vectors P=(u,v)^T, SL2 matrix
congruence reductions, and position integrals over Farey intervals.

Imitation goal: reduce T3W to a sum of matrix coefficients / Kloosterman
sums along SL2 orbits, with the cutoffs represented by smooth weights on
the modular curve.  Then apply Kuznetsov/Deshouillers--Iwaniec spectral
estimates.

## 2. Spectral shifted-convolution analogue

For fixed h and smooth/bounded factor weights, classically
    sum_{n<=X} alpha(n) beta(n+h)
is treated by circle method:
- delta/rho kernel to enforce km-dell=h;
- Voronoi/automorphic summation for divisor-type weights;
- Kuznetsov formula expresses sums of Kloosterman sums in terms of
  Maass/cusp/Eisenstein spectra;
- Weil bound on Kloosterman sums plus spectral gap/amplification gives
  power saving (Deshouillers--Iwaniec, BFI, Heath-Brown).
Map to our variables:
  alpha(N) = [mu*c_V](N) W(N) (divisor-like), beta_K(N+h)=U_K(N+h)
  (truncated mu log convolution).
The sharp cutoff k<=K corresponds to restricting factorizations of
N+h=km with k<=K; in spectral smoothing it becomes an incomplete/truncated
divisor weight, whose Fourier transform has a cutoff boundary term.
BFI well-factorable weights can absorb moduli built from divisors of
N+h, but the Möbius sign mu(m) is a coefficient of 1/zeta, not a standard
automorphic Hecke eigenvalue; this is the main mismatch with DI/BFI.

## 3. Modular-symbol / Eisenstein cohomology for the boundary

The box k<=K,d>U,ell>V is not SL2-invariant.  In the finite graph
probe (h=2, box B=12), 43% vertices and 59% edges touch the boundary
and cycle rank b_1=143.  In modular-curve language:
- interior classes correspond to cusp/automorphic cohomology (finite
  dimensional for fixed congruence group);
- truncation surfaces correspond to cusps/Eisenstein cohomology and
  boundary strata, whose contribution is often main-term/lower-order.
Imitation target: express the defect between the truncated determinant
sum and its SL2/automorphic main term as Eisenstein/boundary cohomology
plus a small cusp part; bound boundary terms uniformly in K.
Obstacle: arithmetic weights and the sharp box are not automorphic; the
boundary is large in the finite graph, so boundary terms must be estimated
at the same strength as the interior.

## 4. Tensor/adelic local bookkeeping

Tensor geometry can supply local labels for:
- primes dividing h,d,ell,m,k;
- roughness R_Z (all primes >Z);
- gcds with major-arc frequency k_f.
The adelic product formula gives uniform local-factor bounds independent
of prime factorizations (the same role as the SL2 congruence/local
conditions in LWW Props 4.3-4.6).
It does not supply the spectral/phase cancellation; it can only keep the
local congruence bookkeeping from losing polynomial factors.

## 5. What a successful imitation would need

A theorem of the following shape:
  For fixed h and any A>0, uniformly for K<=N^{1/2-eps},
  sum_{k<=K,m} mu(m)logm [mu*c_V](km-h) W(km-h)
    <<_A N L^{-A}  (or any fixed negative log saving),
proved by:
 (i) SL2/Smith-form parametrization of determinant tuples and Farey/
     modular-symbol decomposition into interior + boundary strata;
 (ii) spectral/Kuznetsov expansion of the interior shifted convolution
     using DI/BFI Kloosterman bounds, uniform in cutoff k<=K;
 (iii) Eisenstein/boundary cohomology estimates for the truncation
     boundary;
 (iv) local adelic bookkeeping for gcd/roughness factors;
 (v) handling the non-automorphic Mobius weight mu(m) (the main novel
     input beyond DI/BFI/LWW).

## 6. Status

This imitates the right historical structures: LWW primitive vectors,
DI/BFI spectral Kloosterman theory, modular-symbol/Eisenstein boundary
cohomology, and tensor local labels.  However, no theorem currently
transfers these to the signed, growing-cutoff Mobius determinant sum:
- DI/BFI are built for divisor/prime/automorphic weights, not arbitrary
  Möbius coefficients;
- the sharp box boundary is large, not an invariant congruence boundary;
- LWW's SL2 operators require sub-polynomial auxiliary coefficient sizes,
  whereas k ranges up to N^{theta'}.
The imitation identifies the precise new analytic input needed; no proof
yet.
