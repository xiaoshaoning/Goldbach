# Adapting LWW Props. 4.3-4.6 to summed denominators k,k'<=N^{theta'}

We identify the first structural failure when replacing LWW's sub-polynomial
band products a,b by our summed denominators k,k'<=K=N^{theta'}.

## Correspondence in the QY

LWW QY:
  b m n - a r s = 2(a-b)  <=>  (m n + 2)/a = (r s + 2)/b = h_LWW
with
  - a,b products of K band primes, size ~Y=x^{o(1)};
  - m,n,r,s factorization variables in dyadic M,N with MN~X;
  - kernel normalization scale Y; major arc frequency k_f<=L^{A0};
  - primitive-vector/SL2 operator T_{-2} etc.

Our QY:
  (D+h)/k = (D'+h)/k'  <=>  k'D - kD' = h(k-k')
with
  - denominators k,k'<=K=N^{theta'} (polynomial);
  - D=d*ell, D'=d'*ell' product variables of size ~X;
  - fixed shift h;
  - weights mu(d)c_V(ell), mu(d')c_V(ell') and band-expanded W.

## Where LWW Props 4.3-4.6 rely on small coefficient size Y

1. **Operator domains/sizes.
   LWW sets up operators on primitive integer vectors P=(P1,P2) with
   coordinates in product boxes Ω = d0 Y M, N etc; the coefficient products
   a,b enter the determinant kernel and the sum over prime tuples.  The
   bounds (Props 4.3-4.6) use:
     - the total number of band-product coefficients a,b (~exp(O(KR L^a)))
       is x^{o(1)};
     - the normalization/width ψ_{-2}((bmn-ars)/Y) has coefficient scale Y
       subpolynomial, and the major-arc kernel size depends on Y.
   Replacing a,b by all k,k'<=K introduces ~K²=N^{2theta'} coefficient pairs
   and coefficient phases of size k,k' rather than Y=x^{o}; the operator
   domain/box sizes and row-sum estimates lose factors of K (or K²).
2. **Major-arc phase normalization.
   On the exact QY, k'D-kD'=h(k-k'); the natural kernel scale is now
   determined by K (shift h(k-k') has size h K), not by a fixed subpoly Y.
   LWW's choice ψ_{-2}((bmn-ars)/Y) with Y the band-product scale has no
   direct counterpart unless one rescales by K; then the derivative/kernel
   parameter ranges in Prop5.3 change.
3. **Primitive-vector congruence/counting.
   Props 4.3-4.6 reduce sums over primitive vectors P and SL2 matrices
   g with determinant/congruence conditions modulo prime tuples.  Their
   moment estimates use the prime tuples/band sets; for arbitrary summed
   k,k'<=K there is no prime-tuple/Frobenius structure to feed the
   congruence counts, only a bounded coefficient 1_{k<=K}.
4. **Cauchy/operator-moment factor.
   LWW bounds QY^maj ~ X Y L^{-A} and then Cauchy over conjugate h (or
   equivalent) uses number of h ~ X/Y, giving X².  In our m/r Cauchy, the
   range of the common cofactor is ~N (not reduced by a small band divisor
   scale), so Qr target would need to be ~N not N*K; finite probes show
   Qr_signed/N ~ 2e3-1e4 at K<=160, leaving a K-dependent gap.

## First failing estimate

The first concrete LWW estimate that does not directly extend is the
**major-arc/operator moment bound for variable coefficient products of
size K** (Prop5.3/Prop4.6), specifically:
- the major-arc phase in S_chi contains coefficients k'D-kD' with
  k,k'<=K=N^{theta'}, not band products Y=x^{o};
- the six-character separation after choosing frequency h_f/k_f works
  (gcd split handled), but the resulting operator sums over k,k' have
  polynomial-size coefficient ranges;
- the SL2/primitive-vector moment estimates must now have a uniform
  bound in the coefficient cutoff K, which was never required for
  subpolynomial band products.

## What must be proved

Either:
(a) a weighted primitive-vector/operator moment inequality uniform for
    summed variables k,k'<=N^{theta'} with bounded coefficient 1_{k<=K},
    yielding QY << N L^{-2A} (or any N/L^2A) so the Cauchy over common
    cofactor gives T3W << N/L^A; or
(b) a determinant-surface spectral/Kloosterman estimate that directly
    sums over k,k' and avoids termwise K factors.

This note localizes the LWW adaptation gap to the large-coefficient
operator/moment bound (Prop4.6/5.3 analogue), not to the algebraic
fraction-equality structure.
