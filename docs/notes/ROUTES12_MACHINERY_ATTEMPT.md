# Routes 1--2 revisited with our Möbius homology and historical analogies

We tried to bypass the two structural blocks of ROUTES 1--2 using:
- our Möbius incidence homology / order-complex Euler characteristic;
- the affine-fibration recursion;
- historical analogues (Stickelberger quadratic characters, two-point
  Chowla/convolution, circle-method dispersion).

## Route 1: discriminant degree of the paired forms

The long-divisor product is
    mu(c) mu(F-dc),   c=c0+k g.
By Stickelberger, each factor is a quadratic discriminant character:
    mu(f) = (-1)^{deg f} chi(Disc f).
The product is the **single quadratic character**
    chi(Disc(c) Disc(F-dc)).
So one might hope that the two-form application of SS22 Theorem 4.5 could
be replaced by a one-character estimate, removing the n_forms=2 factor.

However:
- The conductor/modulus of the product character is the product (lcm) of
  the two squarefree discriminant moduli; its degree is
  `d(E_r^(1))+d(E_r^(2))`, not max.  Combining the characters does not
  reduce this degree; it is exactly the same product-of-discriminants
  degree that caused the factor 2 in SS22 Eq. (4.24).
- Note that the two discriminants are not scalar multiples or Frobenius
  powers: the linear forms `c0+kg` and `F-dc0-dkg` have different constant
  and slope degrees (`<e` vs `n`, `e` vs `s+e`), so their discriminant
  divisors have different supports; the conductor of the product has
  degree equal to the sum, and no cancellation makes one factor constant.
- Applying a Weil/Deligne bound directly to the quadratic character of
  `Disc(c)Disc(F-dc)` over `g in M_d` gives the same cohomological
  `Betti q^{d/2}` problem as discriminant_probe/cohomology attempts: in
  the variable g coefficients it is a degree-d polynomial character sum
  with `d^D` Betti constants, not the uniform bound from SS22's
  p-th-power/Dirichlet-character method.
- Our Möbius incidence homology: the order complex of the divisor
  lattice of `c` maps via Stickelberger/crosscut to the quadratic
  character of `Disc(c)`.  Taking the product with the same construction
  for `F-dc` gives a tensor/join complex whose Euler characteristic is the
  product; its homology rank is the product of the two fiber ranks
  (no small-model compression), and its Frobenius trace is the product
  quadratic character.  The degree sum and Betti growth remain.

Thus the Stickelberger product identity is exact but does not provide a
smaller discriminant degree; Route 1 remains structurally blocked.

## Route 2: single-mu decomposition via the relation dc+v=F

Set `u=c`, `v=F-dc`.  The pair satisfies the linear relation
    d u + v = F,   u monic degree r, v monic degree n.
The long-divisor sum is a **two-point Möbius correlation along the affine
line** `{d u + v = F}`, restricted by `u=c0 mod k` and with a variable
coefficient `d`.

Historical analogues:
- In the circle method this is a binary convolution of two multiplicative
  functions along a linear equation; major arcs/divisor switching give
  main terms, minor arcs require cancellation of `mu(u)mu(v)` (the
  two-point Chowla/prime-pair problem).
- Sawin--Shusterman (Ann. Math. 2022) resolves the function-field
  two-point Chowla/twin-prime problem in the large-q regime via trace
  functions/monodromy; their method is what gives SS22 Theorem 4.5.
  At fixed q with growing degrees/coefficients, the product remains the
  same two-point obstruction.
- Our affine-fibration recursion applies to a single mu box; for a
  product `mu(u)mu(v)` one gets a product of two smaller boxes on each
  branch, and summing over the base loses its exponential cancellation
  (separate bounds lose `q^{s/2}`).  The tensor product of order complexes
  has no cross-differential that would collapse the product to a single
  mu sum.
- Expanding one mu by Mobius inversion creates a third variable/divisor
  and a modulus condition; it does not yield a single-mu linear form
  covered by SS22 Theorem 1.7 (which also requires full monic AP cosets,
  whereas the other mu lives on a short/affine slice).
- Additive-character orthogonality mod k gives twisted products
  `mu(u)mu(v)psi(u)`; SS22 Theorem 1.8 handles single mu times inverse
  additive characters, not products of two mulike functions.

Conclusion: Route 2 is structurally blocked as well; no single-mu
decomposition or trace-formula reduction exists in our machinery or in
the historical analogues.

## Verdict

Routes 1--2 remain structurally blocked even when combined with our
Möbius homology/affine-fibration machinery and the Stickelberger /
two-point-Chowla historical analogies.  Moving further requires either
a genuinely new product multi-linear-forms theorem with a finer
discriminant invariant (Route 3) or fixed-q product estimates for the
residual fields (Route 4), not a rearrangement of the existing complex.
