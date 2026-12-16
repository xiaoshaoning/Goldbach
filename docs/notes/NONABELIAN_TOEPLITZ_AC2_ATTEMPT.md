# Developing a nonabelian Toeplitz/Selberg/Fourier version for AC2

The finite-character Fourier/Parseval structure is abelian
(`G_q=(Z/q)^x`).  We try nonabelian extensions.

## 1. Nonabelian Fourier/Plancherel replacement

For a finite nonabelian group `G`, the Fourier transform of a function
`f:G->C` is matrix-valued:
\[
  \hat f(\pi)=\sum_{g\in G} f(g)\pi(g),\qquad
  \sum_{g\in G}|f(g)|^2
   =\frac1{|G|}\sum_{\pi\in\widehat G} d_\pi
      \|\hat f(\pi)\|_{\rm HS}^2 .
\]
A matrix-valued Toeplitz/Fredholm determinant could then be defined for
a group-valued kernel `K(x,y)=f(x^{-1}y)` by
`det(I-z Khat(pi))`, giving off-diagonal energy through
`tr((K-D)^2) = sum_pi ...`.

`nonabelian_heisenberg_parseval_probe.py` verifies the Plancherel
identity for the finite Heisenberg group `H_3` (order 27) using its
`p^2` one-dimensional and `p-1` `p`-dimensional irreps; difference is 0.

Candidates for nonabelian `G`:
- **Heisenberg/Weil group `H_q`**: matrix coefficients give additive
  phases `e(hmr/q)`/Gauss sums; irreps of dimension `q` encode Fourier
  transforms on finite abelian rings.
- **`SL_2(Z/q)` / `GL_2(Z/q)`**: Weil representation/principal series;
  acts on residue functions and product congruences; local Hecke
  operators.
- **Finite Hecke algebra of `GL_2(F_q)`**: principal series and
  cuspidal representations; local Rankin--Selberg factors.

## 2. Where nonabelian Selberg/Toeplitz integrability would be needed

Nonabelian Selberg/Toeplitz formulas require a **Haar/ensemble measure**
on a compact group, e.g.
- Weyl integration formula for `U(N)`/`SU(N)`/`O(N)`/`Sp(N)`;
- Harish-Chandra/Itzykson--Zuber matrix integrals;
- finite-group character orthogonality / fusion rules.

To evaluate an off-diagonal fourth moment exactly one needs:
1. a measure (Haar/ensemble) on the nonabelian group or representation
   space;
2. a class-function/product-form potential whose determinant/Selberg
   integral factorizes;
3. character formulas/representation dimensions allowing explicit sums.

In AC2:
- the arithmetic weights `Lambda(m)Lambda(n)Lambda(r)Lambda(s)` are not
  class functions, not Haar-invariant, and not a product-form potential;
- the product congruence `mr==ns` is an abelian/ring condition; passing to
  `SL_2/GL_2` makes it a matrix/torus double-coset condition, but the
  arithmetic weights break `GL_2(Z/q)` symmetry;
- no finite-dimensional ensemble measure corresponds to the sum over
  arithmetic prime variables/characters mod `q`.

## 3. Heisenberg/Weil representation attempt

In the Heisenberg group `H_q`, the `q`-dimensional Schrödinger
representation has matrix coefficients
\[
  \langle v|\pi(x,y,z)|u\rangle
  =w^{z+i y\cdot ?}\delta ...
\]
and Weil/`SL_2(Z/q)` intertwiners encode Gauss sums/Fourier transforms.
This can represent the product phase `e(hmr/q)` as a matrix coefficient
and nonabelian Plancherel turns the Fourier expansion into sum over
`q`-dimensional irreps.

But:
- `H_q`/Weil representation depends on the additive ring `Z/q`, not on
  Dirichlet L-zero ordinates `gamma` or the Lorentzian zero-pair kernel;
- the arithmetic prime weights `Lambda` are not matrix coefficients of
  a finite-dimensional rep of `H_q`;
- nonabelian Plancherel is exact algebraically but no Selberg/Haar
  integral evaluates the weighted kernel;
- representation dimensions `q`/`q+1` depend on modulus `q`, and no
  uniform `q<=x^{1-eps}` compression follows.

## 4. Automorphic nonabelian side

The automorphic nonabelian counterpart is `GL_2` principal series
`Ind(chi_i,chi_j)` and its Rankin--Selberg/Kuznetsov trace formula (see
`LANGLANDS_COUNTERPART_AC2.md`).  The finite-group principal-series reps
of `GL_2(F_q)` are the local finite-field analogues, with `q+1`-dim
irreps.  But the global automorphic side still lacks:
- a test function matching the short log window + `Lambda` weights;
- uniform level-aspect `q<=x^{1-eps}` spectral bounds;
- Kloosterman/relative-trace structure for the flat product phase.

## Verdict

A nonabelian Fourier/Plancherel/Toeplitz framework can be constructed:
- finite Heisenberg/Weil and `GL_2(F_q)` representation theory,
- matrix-valued Fourier transforms and nonabelian Plancherel,
- local principal-series/Rankin--Selberg factors.

However, nonabelian Selberg/Toeplitz exact integrability requires a Haar/
ensemble measure and class/product-form potential, which the arithmetic
`Lambda`-weighted congruence does not possess.  The finite-group
nonabelian version is algebraically exact but provides no new analytic
bound for `||K_off||_F^2<<T^2log^C(qT)`.  The missing input remains a
global level-aspect spectral/relative-trace theorem with arithmetic test
functions, not a finite-group Toeplitz determinant.
