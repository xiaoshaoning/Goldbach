# Attempt to reduce AC2 to a Kakeya/decoupling/Fourier-extension problem

We tried to feed the AC2 product-phase four-prime energy into the
harmonic-analysis/Kakeya/decoupling machinery (Hong Wang–Zahl Kakeya,
Guth–Wang–Zhang restriction, Bourgain–Demeter decoupling).

## 1. Starting expression

After expanding the product congruence,
\[
  \sum_{m r\equiv n s(q)}
     a_m(s)\bar a_n(s)a_r(t)\bar a_s(t),
\]
additive character expansion gives four-prime sums with product phases:
\[
  \frac1q\sum_{h\bmod q}
  \Bigl(\sum_m a_m(s)\cdots e(h m r/q)\Bigr)\cdots
\]
or, after separating into pairs,
\[
  \sum_{m,r} A_{m} B_{r} e\!\left(\frac{h m r}{q}\right).
\]

## 2. Continuous relaxation and bilinear phase estimate

Replace the prime-power coefficients by smooth amplitudes on intervals
`m~X`, `r~X`.  The product phase `e(hmr/q)` has constant mixed Hessian
`∂²/∂m∂r (hmr/q)=h/q`; there is no varying curvature/hypersurface
geometry.  Dilating variables `u=m/X`, `v=r/X`, the phase becomes
`(h X^2/q)uv`.  A van der Corput/Poisson estimate for a smooth
bilinear integral gives (roughly)
\[
  \Bigl|\iint a(u)b(v)e(i\lambda uv)\,du\,dv\Bigr|
  \lesssim \lambda^{-1/2}\|a\|_2\|b\|_2,\qquad
  \lambda=\frac{hX^2}{q},
\]
which after summing residues yields the standard Gauss-sum/Weil-scale
bound.  It is a **flat bilinear** (hyperbolic-paraboloid) phase:
- no curved moment curve `(x,x^2,...,x^k)` for Vinogradov mean value;
- no nondegenerate hypersurface curvature variation for Kakeya/restriction;
- the exact Gauss sum already evaluates the complete phase algebraically,
  so geometric decoupling adds nothing beyond Weil/stationary phase.

## 3. Prime weights / parity

The actual coefficients are `Lambda(m)`/zero sums, not smooth densities.
Replacing them by smooth averages drops exactly the arithmetic fluctuations
that `K_off` measures; keeping them prevents Kakeya/decoupling, which is
designed for geometric measures/tubes, from controlling the irregular
prime-power support.  In particular:
- Kakeya/decoupling does not distinguish primes from almost primes (no
  parity breaking);
- it gives no zero-repulsion/pair-correlation bound for Dirichlet L-zeros;
- it does not handle the subtracted same-character diagonal.

## 4. Where Hong Wang's tools could enter

- If a **continuous** minor-arc oscillatory integral with genuinely curved
  phase arose (e.g. a nonlinear polynomial phase in several variables),
  Guth–Wang–Zhang decoupling/Hong Wang–Zahl Kakeya could improve geometric
  estimates.
- For our product phase the phase is bilinear/flat, and for the factorized
  linear Dirichlet sums the exact Gauss/Weil bounds already exhaust the
  geometry.
- For the **function-field/FF** side, curve/higher-dimensional exponential
  sums have actual algebraic curvature and Deligne/Weil/stationary-phase
  methods (the geometric analogue) apply directly; Kakeya is not needed.

## 5. Outcome

No reduction of AC2 `K_off` to a Kakeya/decoupling problem with nonzero
curvature was found.  The continuous relaxation gives only the same
Gauss/van der Corput bounds, while the discrete prime-power/parity
obstruction remains untouched.  Hong Wang's harmonic-analysis machinery
does not improve the AC2/FF/Z estimates without a new curved-phase
reduction that is not present.
