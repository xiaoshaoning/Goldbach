# Imitating mathematical-physics methods for AC2

We try the four mathematical-physics strategies on the AC2 off-diagonal
zero-pair energy.

## 1. Fredholm determinant / trace of powers (RMT imitation)

For an `n x n` matrix `K`, the off-diagonal energy is
\[
  \|K_{\rm off}\|_F^2
  =\operatorname{tr}\bigl((K-D)^2\bigr),
  \qquad D=\operatorname{diag}(K_{ii}).
\]
Formally this is a coefficient in the expansion of
\[
  \det(I-z(K-D))^{-1}
   =\exp\Bigl(\sum_{m\ge1}\frac{z^m}{m}\operatorname{tr}(K-D)^m\Bigr),
\]
so `||K_off||_F^2` is the `m=2` power-sum term.  In RMT this determinant
is a Toeplitz/Fredholm determinant and can be evaluated by orthogonal
polynomials/Selberg integrals.

Attempt: `K` is PSD, but `K-D` has both signs/eigenvalues; the determinant
identity is purely algebraic and gives no vanishing/positivity.  The
character matrix `K_{ij}` is not a determinantal kernel from an orthogonal-
polynomial ensemble: it depends on arbitrary Dirichlet zeros and `Lambda`
weights, and no Christoffel--Darboux/Selberg evaluation exists.  The
formal determinant is exact bookkeeping, not an analytic bound.

## 2. Replica / supersymmetry / sigma model

Replica methods require a disorder average or Gaussian ensemble measure;
e.g. average products of resolvents/characteristic polynomials over a
random matrix ensemble, then saddle-point/zero-mode reduce.

Attempt: averaging over the finite character group `G_q` (or over moduli
`q<=Q`) is not a Gaussian ensemble; characters are deterministic
multiplicative functions.  The only exact average is finite character
orthogonality (`sum_i chi_i(m) bar{chi_i}(n)=phi(q)1_{m==n mod q}`), which
we already used and which leaves the positive four-prime congruence sum;
there is no saddle point or Goldstone/zero-mode manifold whose expansion
could cancel the primitive core.  No replica identity available.

## 3. Periodic-orbit / encounter expansion

In quantum chaos, the spectral form factor is a double sum over periodic
orbits; the diagonal/Berry term gives the ramp and off-diagonal pairs
with close encounters (Sieber--Richter) resum to RMT.

Attempt: the Weil explicit formula is the arithmetic trace formula; its
"orbits" are prime powers with weight `Lambda(n)`.  The condition
`mr==ns mod q` can be viewed as an encounter between two pairs of prime
orbits.  Expanding by common factors/gcd gives an encounter graph:
- trivial diagonal/equal prime configurations;
- pairwise shared/equal primes;
- primitive four-prime congruence core.

The diagonal and shared-prime graphs can be evaluated by divisor sums;
the primitive core remains.  Crucially there is no semiclassical small
parameter `hbar` and no universal Sieber--Richter cancellation theorem
for arithmetic `Lambda` weights; the count of encounter diagrams does not
resum to a Gaussian/RMT result.  No proof.

## 4. Gaussian multiplicative chaos / random Euler product

For characteristic polynomials/GMC, one replaces `L`-values by a random
Euler product with independent Steinhaus phases and computes moments via
log-correlated field/GMC integrals.

Attempt: define a random multiplicative surrogate by replacing
`chi(p)` with independent phases `e^{i theta_p}`.  Then the expected
fourth moment of a truncated prime sum can be computed combinatorially
and predicts the `T^2 log^C` scale/connected terms.  However:
- this is a probabilistic heuristic; deterministic Dirichlet characters
  mod fixed `q` are not independent random phases;
- it gives no upper bound on the actual prime-weighted error or `q`-uniform
  maximum over `a`;
- it cannot handle the parity/zero-repulsion deterministic cancellation.

## 5. Toeplitz/Selberg exact integrability

CUE characteristic-polynomial moments use Toeplitz determinants and
Selberg integrals; our finite-character `A_s` is a Fourier transform on
the abelian group `G_q`.  We have the exact finite group Fourier/Parseval
structure (already used and Lean-verified), but `G_q` is abelian and
there is no nonabelian Selberg/Selberg-type integral; the arithmetic
kernel `K` has no product-form potential.

## Outcome

Mathematical-physics imitations provide:
- the algebraic trace/determinant identity for `K_off`;
- an encounter-graph heuristic that separates diagonal/shared-prime pieces
  from the primitive four-prime core;
- a random-Euler/GMC prediction for the scale of the fourth moment.

None gives a deterministic proof of
`||K_off||_F^2<<T^2log^C(qT)`; the missing ingredient is precisely the
absence of an arithmetic ensemble/determinantal kernel or a rigorous
arithmetic Sieber--Richter resummation.
