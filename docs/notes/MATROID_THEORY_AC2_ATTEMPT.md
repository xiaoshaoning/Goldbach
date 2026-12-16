# Can matroid theory help the AC2 zero-pair fourth-moment gap?

We examine matroid/Orlik--Solomon/characteristic-polynomial tools on the
product congruence and incidence strata.

## 1. Discrete-log linearization of `mr==ns mod q`

For prime `q`, the multiplicative group `G_q` is cyclic of order `n=q-1`.
Choosing a generator `g`, unit residues `m,n,r,s` have discrete logs
`x_m,x_n,x_r,x_s mod n`, and
\[
  mr\equiv ns\pmod q
  \quad\Longleftrightarrow\quad
  x_m+x_r-x_n-x_s\equiv0\pmod n .
\]
Thus the product congruence becomes a **single linear congruence** in
the exponent variables.

The associated matroid is trivial: a rank-1 linear/congruence condition
on four variables.  Its characteristic polynomial/Tutte polynomial is
elementary; counting solutions gives `phi(q)`-type factors and Ramanujan
sums, but nothing about prime weights `Lambda(m)Lambda(n)Lambda(r)
Lambda(s)` or Dirichlet zero ordinates.  Discrete logs do not preserve
additive size/log-window structure (`log m` is not linear in `x_m`), and
prime powers/nonunits require separate handling.

## 2. Divisor/incidence matroid and Orlik--Solomon algebra

For squarefree variables, the divisor lattice is the Boolean matroid
`B_{omega(m)}`; its order complex is a sphere and its Orlik--Solomon
algebra is the exterior algebra with Möbius/Tutte bookkeeping.  Tensor
products over four variables reproduce the incidence complex already
studied; total Betti is `~X^4/q`, no small model.

Matroid characteristic polynomials give exact counts of complement/strata
(`chi_M(1)`, beta invariant, Möbius numbers), but they average uniformly
over all integer variables; they cannot incorporate
`Lambda(m)`/prime-power weights or the analytic zero-pair kernel.
Cross-fiber prime transfers/congruence couplings are not matroid exchange
relations; no differential/Morse compression.

## 3. Representable matroids/Orlik--Solomon over finite fields

If the linear congruence is realized over a finite field in exponent
space, the hyperplane complement has Orlik--Solomon cohomology with pure
Tate/Frobenius weights (Weil/Deligne).  This is genuine Frobenius-weight
cohomology.

However:
- it models the exponent/linear relation, not the prime/`Lambda` weights
  or the Dirichlet L-zero spectral kernel;
- the complement `x+y-z-w!=0` in four variables over a field has no
  high-rank arithmetic geometry; its Frobenius eigenvalues are trivial
  powers, and no `T^2log^C(qT)` bound arises;
- the integer zero-pair kernel lives on analytic zero ordinates, not in
  a matroid representation.

## 4. Matroid Kazhdan--Lusztig/Chow ring/Bergman fan

Matroid KL polynomials, Chow rings, and Bergman fans provide
combinatorial intersection cohomology and tropical compactifications of
arrangements.  They could organize the strata/characteristic polynomial
of the congruence arrangement and the Möbius/order-complex ranks, but
there is no arithmetic prime-weight/Frobenius-weight operator attached;
the weights come from uniform tropical/torus geometry, not from
`Lambda`/zeros.

## 5. Verdict

Matroid theory can:
- linearize `mr==ns mod q` into a trivial rank-1 linear congruence via
  discrete logs;
- count strata/complements via characteristic/Tutte polynomials;
- organize the Boolean/divisor incidence homology already studied.

It cannot:
- incorporate `Lambda`/prime-power weights or short log-window additive
  phases;
- provide a small-model/cross-fiber differential compression;
- produce Frobenius-weight bounds for the analytic zero-pair kernel over
  `Q`.

The rank-1 linear congruence matroid is too simple, while the incidence
matroid has huge Betti and no analytic weights.  Matroid theory supplies
bookkeeping/tropical tools, not the missing fourth-moment bound.
