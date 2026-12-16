# Can taking a logarithm linearize the multiplicative-prime/parity core?

There are two distinct logarithms to consider.

## 1. Discrete logarithm in `(Z/qZ)^x` (for prime q)

For prime `q`, `G_q=(Z/q)^x` is cyclic of order `q-1`.  Choosing a generator
`g`,
\[
  mr\equiv ns\pmod q
  \iff
  \log_g m+\log_g r-\log_g n-\log_g s\equiv0\pmod{q-1}.
\]
So the multiplicative product congruence becomes a single **additive linear
congruence** in exponent variables mod `q-1`.  This is the matroid rank-1
linearization already observed.

What it does:
- puts the congruence into an additive cyclic group, where Fourier/
  theta/convolution/character methods apply;
- makes the four-prime determinant relation additive `x_m+x_r=x_n+x_s`.

What it loses:
- the prime weights `Lambda(m)` depend on the integer `m`, not on its
  discrete-log exponent `x_m mod q-1`;
- the short log-window condition `|log m-t|<=1/T` is an archimedean
  condition on `m`, not a condition on `x_m mod q-1`;
- prime powers/nonunits/carry arithmetic are lost;
- the residue weight function `W_q(a)` pulled back to the cyclic exponent
  group is an arbitrary function of size `q`, with no low-degree/low-rank
  structure;
- the parity of integer `mu(m)` is not a character of the discrete-log
  group.
Thus discrete-log linearization turns the geometric congruence into a
trivial additive equation but leaves the arithmetic prime/`Lambda` weights
and parity core untouched.

## 2. Analytic logarithm / logarithmic derivative

The von Mangoldt weight is the logarithmic derivative of the Euler product:
\[
  \sum_{n\ge1}\frac{\Lambda(n)}{n^s}\chi(n)
   =-\frac{L'}{L}(s,\chi).
\]
Taking `log L` turns multiplicative Euler products into sums over prime
powers; differentiating in `s` produces `log p` weights.  In our cohomology
this is the crosscut/Gauss--Manin connection:
\[
  \rho_{s,\chi}(T_{p,\chi})=\chi(p)p^{-s},
  \qquad
  -\partial_s\log\rho \sim \log p .
\]
So `Lambda` belongs to a **logarithmic derivative/D-module in `s`**.

What it gives:
- an additive/analytic linearization of prime powers via
  `log m=sum_p v_p(m)\log p`;
- derivative/Gauss--Manin structure replacing the impossible finite
  Frobenius trace for `log p`;
- potentially a continuous additive convolution in log coordinates.

What it does not give:
- `log m` is transcendental and not an algebraic Frobenius/sheaf trace;
- zeros of `L(s,chi)` are poles/branch points of `log L(s,chi)` in the
  complex `s`-plane; their pair correlation is not linearized into a
  finite-dimensional additive problem;
- the short-window product condition on `mr` vs `ns` is only a small
  real-log ratio, not integer equality; combining it with the residue
  congruence still leaves a modular-arithmetic problem;
- the D-module is infinite-dimensional over the `s`-family, with no
  finite rank/purity/Weil bound;
- integer `mu` parity is not obtained by differentiating `log L` (the
  derivative gives `Lambda`, not `mu` signs on individual integers).

## 3. Can we combine both logarithms?

The pair
\[
  n\ \longmapsto\ (\log n,\ \log_g(n\bmod q)\bmod q-1)
\]
is not a simple linear/algebraic group homomorphism: the first is
multiplicative-to-additive in the real scalar `log`, the second wraps
modulo `q-1`; sizes/carries and prime residue relations are incompatible
in one additive Fourier transform.  The theta/doubling additive
orthogonality works for additive lattice vectors, not this twisted pair.

## 4. Where logarithm helps and where it stops

- **Helps:** converts multiplicative product congruence into a linear
  congruence in discrete-log residues; converts Euler products/`Lambda`
  into logarithmic derivatives and additive prime-power sums in `s`.
- **Stops:** loses integer prime-size/`Lambda` localization and `mu`
  parity under residue discrete log; analytic `log L` gives an infinite
  D-module/analytic zeros, not finite Frobenius/weight bound;
  zero-pair repulsion and uniform `q<=x^{1-eps}` remain.

## Verdict

Taking logarithms can reformulate the product congruence as an additive
congruence and `Lambda` weights as logarithmic derivatives, but it does
not produce a low-conductor finite Frobenius model or solve parity/zero
pair correlation.  The core obstruction survives both discrete and
analytic logarithmic linearizations.
