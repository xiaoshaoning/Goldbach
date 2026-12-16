# Can we invent a genuinely finite Frobenius-weight model for AC2?

The missing AC2 estimate is the off-diagonal Gram/zero-pair energy
\[
  \|K_{\rm off}(q,T,L)\|_F^2\ll T^2\log^C(qT)
\]
with a Frobenius/purity interpretation.  We try several finite models.

## 1. Truncated spectral zero model

For fixed `q,T`, the zeros `Z_chi(T)` form a finite set.  Define
\[
  M_{q,T}=\bigoplus_{\chi\bmod q}\bigoplus_{\gamma\in Z_\chi(T)}
     \mathbb C\,u_{\gamma,\chi},
  \qquad
  \Theta_L u_{\gamma,\chi}=e^{iL\gamma}u_{\gamma,\chi}.
\]
This is finite-dimensional (`dim ~ phi(q) T log(qT)`), and `K_off` is the
off-diagonal block of the Lorentzian pair kernel on
`M_{q,T}\otimes\overline{M_{q,T}}`.

Problems:
- `Theta_L` is not an algebraic Frobenius operator; its eigenvalues are
  transcendental `e^{iL gamma}`, with no purity/weight theorem;
- the model depends on the exact zero locations; proving
  `||K_off||_F^2<<T^2log^C` is exactly the zero-repulsion analytic input;
- as `T,q` grow, dimension grows without a uniform finite-type variety.

## 2. Finite group-algebra Frobenius model

The fixed-q twisted exterior model
\[
  C_{Z,q}=\Lambda^*(V)\otimes Q[G_q]^\vee,\qquad
  T_{p,\chi}=\chi(p)T_p
\]
has finite coefficient part `Q[G_q]^vee` (dimension `phi(q)`), and the
character twists `chi(p)` are algebraic Frobenius eigenvalues of roots of
unity/weight 0.

Problems:
- the exterior factor is infinite-rank if all primes/prime powers are
  included; truncating to primes `<=X` reintroduces boundary/truncation
  classes;
- the Frobenius eigenvalues `chi(p)` only encode multiplicative character
  residue/Frobenius bookkeeping; they do **not** encode the analytic zero
  ordinates `gamma` or the Lorentzian zero-pair kernel;
- there is no weight/purity filtration that bounds the zero-pair energy.

## 3. Dwork/p-adic finite Frobenius truncation

One can try a p-adic Dwork complex with divided-power variables `x_p^k`
and Frobenius lift `x_p -> x_p^p`; modulo `p^N` it is finite-dimensional
and carries a Frobenius operator/Newton slopes.  However:
- it models p-adic L-values/unit-root Frobenius, not complex zeros of
  Dirichlet L-functions or the additive zero-pair kernel;
- dimension depends on conductor `q`, p-adic precision `N`, prime cutoff
  `X`; no uniform finite model bounded in terms of `log(qT)`;
- Frobenius slopes of p-adic L-functions do not directly bound the
  complex pair-correlation energy `|K_{ij}|^2`;
- divided powers `x_p^k` make the module infinite-rank before truncation.

## 4. Function-field/geometric model

Over `F_p[t]`, Deligne/Katz--Laumon cohomology of a finite-type variety
has a genuine Frobenius with purity weights `p^{w/2}`, and Sawin--Shusterman
prove polynomial Chowla/Möbius estimates.  One can write a finite field
analogue of `K_off` with cohomological Betti bounds.

But this models function-field Dirichlet L-functions/Frobenius
eigenvalues, not the integer Dirichlet L-functions over `Q`; there is no
functor taking the integer zero-pair kernel to that finite-field
cohomology.  A transfer would be a new Langlands/cohomological
correspondence over `Z`.

## 5. Random matrix/unitary model

The finite `U(N)`/CUE random matrix model has exact finite-dimensional
eigenvalue repulsion and weight structure; CFKRS/Ratios/Keating--Snaith
use it to predict moments.  It is not an arithmetic Frobenius model: Haar
measure is not a Frobenius trace on an algebraic variety over a finite
field, and its predictions do not give unconditional upper bounds for
fixed-modulus integer Dirichlet L zeros.

## Verdict

A finite model can be invented in several ways, but none is a
**genuinely finite Frobenius-weight model** for the integer AC2 zero-pair
kernel:
1. truncated zero matrices are finite but have transcendental
   eigenvalues/no weight;
2. `C_{Z,q}` has finite character part but infinite prime/exterior rank
   and no zero spectral eigenvalues;
3. p-adic Dwork truncations are p-adic, not complex-zero/additive-pair
   models, and lack uniform dimension;
4. function-field cohomology is genuine Frobenius-weight but only for
   `F_q[t]`, not `Q`;
5. random-matrix `U(N)` gives predictions, not arithmetic Frobenius.

Thus inventing a genuine finite Frobenius-weight model would require a
new cohomological realization of Dirichlet L-function zero-pair kernels
over `Z`—essentially a new Langlands/geometric theory—not an algebraic
modification of the current complex.  The AC2 gap remains open.
