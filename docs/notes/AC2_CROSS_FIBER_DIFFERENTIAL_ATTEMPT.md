# Inventing a cross-fiber differential for AC2 incidence cohomology

We try to add a differential connecting the tuple fibers
`(m,n,r,s)` with `mr≡ns mod q` in `C_AC2(X,q)`.

## 1. Scaling differentials preserving the congruence

A congruence-preserving operation is simultaneous prime scaling of one
factor on each side:
- `S_{p,L}: (m,n,r,s) -> (p m, p n, r, s)` multiplies both `mr` and `ns`
  by `p`, so `mr≡ns` is preserved;
- `S_{p,R}: (m,n,r,s) -> (m, n, p r, p s)` likewise preserves it.

In the exterior picture these act as `T_p` on two variables.  Since
`T_p^2=0` on squarefree generators (`e_p∧e_p=0`), composing with itself
gives zero:
\[
  S_{p,L}^2 = T_p^2\otimes T_p^2 + \text{sign terms}=0.
\]
With alternating signs one can try a sum over primes
`D = sum_p c_p S_{p,L}` or `sum_p c_p(S_{p,L}±S_{p,R})`; each
`S_{p,L}` is a degree +2 map on the Künneth grading (each variable's
interval complex suspension adds one degree).  To make a standard
degree +1 differential requires regrading/pairing variables (Z/2 grading
or a rescaled degree), and the mixed term signs need `S_p S_q = - S_q S_p`
for distinct primes; with wedge symbols `e_p` this can be imposed.

## 2. Euler-characteristic obstruction

Even if such a differential satisfies `d^2=0`, chain complexes preserve
the Euler characteristic.  The underyling tuple complex has
\[
  \chi(C_{\mathrm{AC2}})
  =\sum_{\substack{m,n,r,s\le X\\mr\equiv ns(q)}}\mu(m)\mu(n)\mu(r)\mu(s)
  \quad(\text{before weight factors}),
\]
where only squarefree tuples contribute `±1` (four interval factors give
sign `(-1)^{4}` positive).  This sum is asymptotically
`~c X^4/q` (all squarefree contributions positive), not zero.  Hence no
differential can make the complex acyclic; total Betti remains bounded
below by `|chi|/max cell dimension`, still `~X^4/q` up to polynomial
factors.  Therefore a scaling differential cannot compress the complex
to a small model.

## 3. Degree and truncation obstructions

- Each scaling adds two primes, shift +2 not +1; a standard cohomological
  differential cannot be formed without rescaling degrees, and odd-sized
  subsets break the grading.
- The cutoff `m,n,r,s<=X` makes `S_{p,L}` non-closed at the boundary:
  tuples with `pm>X` or `pn>X` leave the complex, producing boundary
  terms.  Those boundary terms are exactly the large-prime/truncation
  contributions that would need analytic estimates.
- Prime powers require divided-power extension; there the analog of
  `T_p` is not square-zero, so a `d^2=0` scaling differential fails or
  becomes infinite-rank.

## 4. Same-side transfer maps

Transferring a prime factor between variables on the same side, e.g.
`(m,n,r,s)->(p m,n/p,r,ps)` preserves `mr=ns` and degree (one prime lost,
one gained).  These maps are degree 0, not differentials, and on interval
homology the natural transfer maps are zero (the earlier
`CROSS_DIFFERENTIAL_OBSTRUCTION` cone obstruction).  They can generate
identifications, but no chain differential with `d^2=0` compressing the
rank.

## 5. Coefficient-space Koszul/Fourier alternatives

One could add a differential in the character/residue coefficient space
(e.g. a Koszul operator for `mr≡ns` after Fourier expansion).  The
Fourier coefficients are products of additive characters
`e(h mr/q)`; a Koszul differential in the residue labels again does not
respect the multiplicative structure and its Euler trace is dense
(`COEFF_FOURIER_OBSTRUCTION`).  It does not produce a finite-rank
compressed complex.

## Verdict

A cross-fiber scaling differential can be written algebraically with
`d^2=0` on squarefree tuples, but:
1. it shifts degree by 2 (or 4), not the standard +1;
2. its Euler characteristic is `~X^4/q`, so it cannot be acyclic/compress
   Betti below that scale;
3. truncation at `X` produces non-closed boundary terms;
4. prime powers/divided powers break square-zero nilpotence;
5. same-side transfer maps are degree 0/zero on homology.

Thus inventing a cross-fiber differential does not yield a small
cohomology model for AC2; the Betti/Euler obstruction persists.
