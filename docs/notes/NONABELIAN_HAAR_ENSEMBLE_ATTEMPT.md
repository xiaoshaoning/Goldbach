# Attempt to build a Haar/ensemble measure and product-form potential

We try to supply the two missing ingredients for nonabelian Selberg/Toeplitz
integrability: (i) a Haar/ensemble measure, (ii) a product-form potential
carrying arithmetic Lambda weights.

## 1. Abelian Dirichlet-character ensemble

Take the finite abelian group `G_q=(Z/q)^x`, its dual `\hat G_q` of
characters, and the uniform (Haar) probability measure on `\hat G_q`.
For a prime cutoff `X` define the product-form potential
\[
  \mathcal L_X(s,\chi)=\prod_{p\le X}(1-\chi(p)p^{-s})^{-1}.
\]
Under the uniform measure, Haar/character orthogonality gives
\[
  \mathbb E_\chi \chi(m)\overline{\chi(n)}
   =\mathbf 1_{m\equiv n\ (q)}
\]
for units, and factorized moment computations reproduce exactly the
**total** fourth-moment/residue-class expression
\[
  \mathbb E_\chi |\mathcal L_X|^4
  \quad\longleftrightarrow\quad
  \varphi(q)^2\Bigl|\sum_r P_r(s)\overline{P_r(t)}\Bigr|^2.
\]
But the AC2 target is the **variance/off-diagonal correction**
\[
  \|K_{\rm off}\|_F^2
  =\text{total fourth moment}
   -\text{same-character diagonal};
\]
the Haar ensemble gives the mean/total term, not a bound on the
cross-character variance unless one invokes a separate spectral/
fourth-moment estimate.  The measure exists, but its Haar average is
exactly the total term we already had; it does not suppress `K_off`.

## 2. Nonabelian Heisenberg/Weil ensemble

Let `H_q` be the finite Heisenberg group (or `SL_2(Z/q)`/`GL_2(F_q)`),
with uniform Haar measure and irreducible unitary representations `rho_pi`.
Define a matrix/group product potential
\[
  \mathcal D_X(g)=\det\Bigl(I-z\prod_{p\le X}(1-\rho_pi(g)p^{-s})^{-1}\Bigr).
\]
Finite-group Fourier/Plancherel (verified for `H_3` in
`nonabelian_heisenberg_parseval_probe.py`) gives exact character-orthogonality
averages of class functions:
\[
  \frac1{|G|}\sum_{g\in G}\chi_\pi(g)\overline{\chi_\sigma(g)}
   =\delta_{\pi\sigma},
\]
and `U(N)`/finite-group Selberg-type integrals can be evaluated from
representation dimensions.

However:
- `\mathcal D_X` depends on additive/multiplicative ring `Z/q` and
  finite-dimensional irreducible reps; it does not know Dirichlet zero
  ordinates `gamma` or the Lorentzian zero-pair kernel;
- the arithmetic weights `\Lambda(m)\Lambda(n)\Lambda(r)\Lambda(s)` are
  deterministic functions of prime powers, not Haar-invariant class
  functions; averaging over `H_q/SL_2` produces representation-theoretic
  constants and does not reproduce the Lambda-weighted product congruence;
- the group size/dimension grows with `q` and the finite irrep dimension
  `q/q+1`; no uniform `q<=x^{1-eps}` compression or level-aspect bound
  follows;
- there is no Haar measure on the infinite product of prime phases that
  matches the deterministic character relations and yields a theorem
  about actual Dirichlet L-functions.

## 3. Random-matrix `U(N)` Haar ensemble

The compact group `U(N)` with Haar measure and Toeplitz determinant
potential
\[
  \mathcal D_N(z)=\det(I-zU)
\]
has exact Selberg/Toeplitz integrals (`E|det(I-U)|^{2k}`), and
Christoffel--Darboux/eigenvalue repulsion.  But this is a probability
ensemble with Haar measure, not an arithmetic Frobenius trace for
Dirichlet L-functions; CFKRS/Keating--Snaith averages over `U(N)` give
predictions, not deterministic bounds for fixed-modulus L-zeros.

## 4. Why product-form fails for Lambda weights

The `Lambda` function has the exact multiplicative identity
\[
  \Lambda(m)=-\sum_{d\mid m}\mu(d)\deg d,
\]
and its generating Euler product is
`sum_n Lambda(n) n^{-s} = -L'/L(s,chi)`.  To make it a Haar-invariant
product-form potential, one would need to factor it over group elements
of a finite ensemble with independent Haar variables.  The prime-power
terms are correlated by the character group relations
`chi(m)chi(n)=chi(mn)`; conditioning on all these relations makes the
measure deterministic (the uniform character ensemble), where the
variance `K_off` remains the positive non-Haar term.  There is no
ensemble with both the exact arithmetic correlations and a
factorization/orthogonality that bounds the off-diagonal term.

## Verdict

We can construct:
- the uniform Haar ensemble on the Dirichlet character group `\hat G_q`
  (exact orthogonality, total fourth moment);
- finite nonabelian Haar ensembles (`H_q`, `SL_2`, `GL_2(F_q)`) with
  matrix-valued Toeplitz potentials and Plancherel/Selberg identities;
- the `U(N)` Haar/Toeplitz ensemble (RMT predictions).

None supplies a product-form arithmetic potential whose Haar/Selberg
average yields a deterministic upper bound on the subtracted AC2
off-diagonal zero-pair energy.  The Haar average produces the total/
diagonal term; the variance `K_off` is exactly the non-invariant part
that remains uncontrolled.  The needed input is still a deterministic
arithmetic fourth-moment/zero-repulsion bound, not a Haar ensemble.
