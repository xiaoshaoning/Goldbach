# Trying the doubling/theta-kernel form of the two-insertion period

We attempt to realize the two-insertion Rankin--Selberg theta lift using the
classical/Weil theta kernel and doubling method.

## 1. Classical theta kernel and two-insertion period

The classical theta function
\[
  \theta(\tau,z)=\sum_{n\in\mathbb Z}
     e^{\pi i n^2\tau+2\pi i n z}
\]
is a theta kernel for the Heisenberg/Weil representation.  Given two theta
lifts/vectors `theta_1(z), theta_2(z)`, the natural Hermitian period over
the compact torus `z in R/Z` is
\[
  \langle\theta_1,\theta_2\rangle
  =\int_0^1 \theta_1(z)\overline{\theta_2(z)}\,dz.
\]
For pure classical theta functions this integral gives an **additive
orthogonality relation**: terms survive when the lattice exponents satisfy
`n+m=0` (or a finite additive congruence in the period lattice).  It is
Hermitian and positive-definite, so it does provide signed/complex-
conjugation cancellation for the additive variable.

## 2. Multiplicative product congruence is not additive theta orthogonality

Our AC2 primitive core requires the multiplicative congruence
\[
  mr\equiv ns\pmod q
\]
with arithmetic weights `Lambda(m)Lambda(n)Lambda(r)Lambda(s)`.  The theta
kernel orthogonality above imposes an additive relation on lattice
vectors/exponents, not a multiplicative relation on prime residues.

To impose `mr==ns mod q` one must insert Dirichlet characters/torus
characters mod q:
\[
  \mathbf 1_{mr\equiv ns(q)}
   =\frac1{\phi(q)}\sum_{\chi\bmod q}\chi(mr)\overline{\chi(ns)} .
\]
This immediately returns to the abelian character Fourier expansion already
studied; the theta Hermitian positivity only handles the additive lattice
index, while the multiplicative character product and prime weights
`Lambda` are external.  The resulting object is again the character/
ratio-coefficient fourth moment with the same parity core.

## 3. Higher-rank/Siegel theta and two-variable Stepanov determinant

One could try a Siegel theta function of degree 2/Hermitian lattice over a
CM unitary group, whose Fourier coefficients are quadratic-form
representation numbers rather than single additive characters.  The
two-insertion Hermitian period would then produce a product/period of
theta lifts (Rankin--Selberg for the unitary group).

Problems:
- theta Fourier coefficients count representations by quadratic/Hermitian
  forms or finite-order CM characters, not `Lambda(m)Lambda(n)` or the
  parity sign `mu(m)mu(n)`;
- prime variables `m,n,r,s` would need to be encoded as norms/entries of
  lattice vectors; the product congruence modulo `q` becomes a matrix/
  torus period condition, but the prime-weight support/non-smoothness
  remains and no two-variable Stepanov determinant with sign-sensitive
  roots is available;
- Alpöge's one-sided determinant uses `D^a theta(0)/Omega^a` p-divisibility;
  a Hermitian two-insertion period is positive/indefinite, and no
  determinant/vanishing-order proof producing the required signed
  cancellation across all prime weights exists.

## 4. Family uniformity and zero-pair step

Even if a formal two-insertion theta period were written:
- uniform level-aspect `q<=x^{1-eps}` would require conductors/CM fields
  varying over `~x^theta` characters; no uniform theta-lift determinant;
- zeros/pair correlation of the resulting Rankin--Selberg L-function are
  analytic data; doubling gives special values/periods, not the Lorentzian
  zero-pair kernel at arbitrary heights;
- GRH/Alpöge zero-free input does not give microscopic zero repulsion.

## Verdict

The classical doubling/theta-kernel method supplies a Hermitian additive
period and positivity, but not multiplicative product congruence or
prime-`Lambda` parity.  Imposing `mr==ns mod q` forces Dirichlet character
insertion and returns to the existing abelian Fourier/ratio-character core.
Higher-rank theta/Siegel attempts replace prime weights by representation
numbers and still lack a sign-sensitive two-variable Stepanov determinant,
conductor-uniform level aspect, and zero-pair spectral control.

Thus this concrete doubling attempt does not close AC2; it explains why the
two-insertion theta period is naturally additive/Hermitian while the AC2
primitive core is multiplicative-prime-weighted and parity-sensitive.
