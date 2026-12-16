# Extending Alpöge's theta-lift to a two-insertion Rankin--Selberg period

We follow the proposed route: use Alpöge's CM theta functions, invariant
derivative `D`, theta lifts and Stepanov determinant/divisibility as the
engine, and try to build a two-insertion Rankin--Selberg/relative-trace
period carrying the AC2 zero-pair/Λ/μ kernel.

## 1. What the two-insertion theta object would look like

In Alpöge's proof one has:
- a CM field `K` and totally definite unitary group `U(V)`;
- theta functions/theta lifts `Theta(g,phi)` on `U`;
- invariant derivative `D=(1/2pi i)d/dz`; `D^a Theta(0)/Omega^a` has
  algebraic values with p-adic divisibility at inert primes;
- a determinant/Stepanov multiplicity argument, one-sided square-root
  bounds for single character/Lambda sums.

A two-insertion Rankin--Selberg/relative-trace version would start with two
theta lifts `Theta_1`, `Theta_2` (possibly twisted by characters
`chi_1,chi_2 mod q`) and form the Hermitian period
\[
  \mathcal P(\Theta_1,\Theta_2;s)
   =\int_{U(F)\backslash U(A)}
      \Theta_1(g,s)\overline{\Theta_2(g,s)}\,E(g,s)\,dg .
\]
Unfolding/doubling method expresses `P` in terms of a Rankin--Selberg
L-function/product:
\[
  \mathcal P \sim L(s,\Theta_1\times\Theta_2)
\]
with local Euler factors from pairs of theta coefficients.  The complex
conjugation/Hermitian inner product supplies **signed cancellation** in
the integrand (unlike Alpöge's one-sided determinant), and the CM
`D`-divisibility supplies p-adic weights/multiplicity.

## 2. How the four required inputs map

### (a) Signed/Hermitian cancellation
- Achievable formally by using `Theta_1 \overline{Theta_2}` and the
  Hermitian Rankin--Selberg inner product; positivity of the inner product
  and complex conjugation are natural.
- Problem: Alpöge's Stepanov determinant applies to the **one-sided**
  magnitude/divisibility of a single theta function.  To use a determinant
  on the product `Theta_1 \overline{Theta_2}`, one needs a two-variable
  determinant whose roots/zeros are not one-sided positive; recovering
  cancellation requires a Rankin--Selberg/relative trace formula with
  Kloosterman/geometric side.  That identity is not in Alpöge's proof.

### (b) Family-uniform level-aspect / max_a
- For each modulus `q/character` the theta lift/CM field depends on `q`;
  the determinant/family constants (multiplicity chain length `~sqrt(X)`,
  `D^a` divisibility) depend on the field/character.  AC2 needs uniform
  control over `q<=x^{1-eps}` and `max_a`, i.e. a family of CM
  fields/unitary groups of size `~x^{theta}`.
- Packing all `q` into one CM/cyclotomic field gives degree
  `exp(cQ)` and destroys the determinant's uniformity; averaging over
  the family is not supplied by any product formula in Alpöge's proof.
No known construction meets the family-uniform level aspect.

### (c) Integer `mu`/`Lambda` parity encoding
- In FF, `mu(r+s^p)` becomes a quadratic character in `s` via
  discriminant/Pellet and Frobenius `d(s^p)=0`.  Over Z no derivation
  makes `s^p` collapse; `mu(n)` is parity of total prime factorization,
  not a finite-order CM theta coefficient or character of a congruence
  class.
- `Lambda(n)` weights in the explicit formula come from logarithmic
  derivative/Later `D`/`Lambda`; theta coefficients count representations/
  finite-order characters, not `Lambda(p^k)` parity.
- A two-insertion theta period produces L-values/coefficients of
  automorphic forms, not the sign of `mu(n)` on intervals.  No `mu(n)`
  character identity in the CM theta/`D` framework is known.

### (d) Zero-pair repulsion
- The Rankin--Selberg period gives `L(s,Theta_1 x Theta_2)` or its
  logarithmic derivative at special `s`/central values, not a two-point
  spectral kernel of zeros at arbitrary heights `1/2+i gamma`.
- Zeros of the Rankin--Selberg L-function are analytic; GRH places them
  on the line but Alpöge's one-sided determinant/Stepanov gives zero-free/
  single-sum bounds, not the microscopic pair correlation/repulsion at
  scale `1/log(qT)` and not the Lorentzian kernel energy.
- A two-insertion period can at best encode a *moment* or special value;
  extracting the zero-pair kernel requires an explicit formula/contour
  integral over the Rankin--Selberg L-function plus pair-correlation
  control—again the missing input.

## 3. What could be added to make the route precise

1. **Doubling/relative trace formula for two CM theta lifts**:
   develop the geometric side as a sum over Hermitian lattice vectors and
   Kloosterman/torus periods; this would supply a genuine two-insertion
   identity (analogous to Rankin--Selberg for `GL_2`).
2. **Two-variable Stepanov determinant / positivity**:
   adapt Alpöge's determinant to a product of two theta values with
   complex conjugation, proving sign-sensitive (not one-sided) bounds.
3. **Conductor-uniform theta lifts**:
   a family version over all characters mod `q<=x^{1-eps}`, with uniform
   `D^a` divisibility/multiplicity and `max_a` control; currently absent.
4. **Arithmetic parity identity**:
   an integer analogue of the quadratic discriminant/Pellet identity for
   `mu`, or a two-insertion CS/theta coefficient that is literally `mu`;
   none known.
5. **Zero-pair/explicit-formula step**:
   connect the two-insertion Rankin--Selberg period to the Lorentzian
   zero-pair kernel and prove repulsion, beyond GRH and one-sided bounds.

## Verdict

The two-insertion Rankin--Selberg theta-lift is a natural and promising
algebraic wrapper for a Hermitian/signed version of Alpöge's machinery;
formally, `P(Theta_1,Theta_2)` supplies complex conjugation/Hermitian
cancellation and product L-function Euler factors.  However, none of the
four required inputs is currently constructed:
- signed cancellation at the determinant/Stepanov level,
- family-uniform level-aspect/max_a,
- integer `mu`/`Lambda` parity encoding,
- zero-pair repulsion/explicit-formula control.

Alpöge's proof supplies the CM theta/D local weight/multiplicity and
single-character zero-free apparatus, but extending it to a genuine
two-insertion relative trace formula with uniform level aspect and parity
encoding remains open.  No AC2 proof obtained.
