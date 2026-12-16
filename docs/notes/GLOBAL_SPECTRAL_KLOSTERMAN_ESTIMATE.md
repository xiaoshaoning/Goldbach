# Attempt at a global spectral/Kloosterman estimate for T3W

## 1. Exact spectral representation

Write
    F_K(n)=sum_{k m=n, k<=K} mu(m) log m,
    G(n)=A(n)W(n)  (A=rough large-divisor convolution),
so that
    T3W = sum_n G(n) F_K(n+h).
For any modulus/finite interval this is a correlation:
    T3W = (1/M) sum_{r mod M} Fhat_K(r) Ghat(r)^* e(rh/M),
or continuously on the torus:
    T3W = int_0^1 Fhat_K(theta) Ghat(-theta) e(-h theta) dtheta,
where
    Fhat_K(theta)=sum_{k<=K,m} mu(m)log m e(theta k m),
    Ghat(theta)=sum_{d ell} mu(d)c_V(ell)W(d ell)e(theta d ell).

This is exact DFT/Parseval (finite probe confirms direct T3W equals FFT
correlation).  A global spectral estimate means bounding the integral by
N/L^A using spectral/Kloosterman cancellation uniformly over theta.

## 2. Major arcs: theta = a/q + beta, q small polylog

For q<=L^B:
- e(a k m/q) is periodic modulo q in m (and k); split m modulo q/gcd(k,q)
  and use character/AP decomposition.
- Under GRH, the twisted Mobius AP bound gives pointwise bounds
  |sum_{m<=y, m==r (q)} mu(m)| << sqrt(y) log^3(qy) uniformly q<=x^{O(1)}.
  Summing over r mod q costs at most q (polylog), absorbed if q<=L^B and
  B fixed (at the cost of a finite log exponent in the positivity budget).
- Alternatively BV for mu at level 1/2 handles averaged moduli q; we only
  need small q/arcs here.
Thus major arcs with q<=L^B are in principle controllable by GRH/BV.

## 3. Minor arcs: q growing or theta away from small rationals

The critical object is the additive-twisted Mobius sum
    S_mu(alpha;Y) = sum_{n<=Y} mu(n) e(alpha n)
at rational alpha=a/q with q growing up to N^{theta'} (or irrational).
Key obstruction:
- mu(n)e(alpha n) is NOT a multiplicative function of n unless alpha=0;
  its Dirichlet series is not an Euler product/L-function, so GRH for
  Dirichlet L-functions gives no bound for it directly.
- Splitting modulo q into APs gives a factor q times a max/Grh bound:
      |S_mu(a/q;Y)| <= sum_{r mod q} |sum_{n==r(q)} mu(n)| 
                    << q sqrt(Y) log^3,
  losing q, unusable for q growing.
- Character orthogonality writes e(a n/q)= (1/q)sum? additive chars are
  not multiplicative characters; no finite L-function factorization.
- Thus no known global spectral/Kloosterman bound controls these minor-arc
  Mobius exponential sums at growing denominators.

## 4. Where standard DI/BFI spectral methods stop

Classical Deshouillers--Iwaniec/Kuznetsov/BFI spectral shifted-convolution
methods require the Fourier/Voronoi transforms of the factor sequences to
be controlled (divisor functions, primes, automorphic coefficients).  The
Fourier transform of the Mobius sequence against additive characters
(equivalently Kloosterman sums with Mobius weights) is precisely the
hard parity/Mobius-randomness input; BFI handles primes via Vaughan and
well-factorable moduli but not arbitrary Mobius weights at growing
cutoff k<=N^{theta'}.
Our Mobius sign cancellation is visible finite (T3W/spectral_abs~0.046),
but proving it requires a bound on the product spectrum Fhat_K(theta)
Ghat(-theta) across the minor arcs.

## 5. Conditional global spectral estimate

If one assumes a uniform spectral bound of the form
    sup_{theta in [0,1]} |Fhat_K(theta)|
      <<_A N^{1/2} L^{-A}
(or an averaged/mean-square version over major/minor arcs with the same
saving and uniform K<=N^{theta'}), together with known L^1 bounds for
Ghat, then Parseval/circle-method integration would give
    |T3W| <<_A N L^{-A}
and close the Twin Type II gap.
This assumed bound is a form of square-root Möbius exponential-sum
cancellation at growing rational frequencies; it is not available from
GRH or current spectral shifted-convolution theorems.

## 6. Conclusion

We have an exact global spectral/DFT representation and can handle
major arcs at polylog denominators under GRH/BV.  The missing analytic
input is a minor-arc/global spectral bound for additive-twisted Mobius
sums (or a spectral shifted-convolution estimate directly on the
determinant surface) uniform in growing cutoff K.  No proof obtained;
this note isolates the precise spectral obstruction.
