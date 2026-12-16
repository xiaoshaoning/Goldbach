# Alternative ideas for the function-field Goldbach boundary gap

The slice Betti/trace route did not close Lemma BC.  Here we record six
alternative ideas (tried one by one) and their quantified obstructions.

## 1. Function-field Bombieri--Vinogradov / averaged moduli for S2

The target is naturally averaged over moduli `k`:
`S2=sum_{deg k=e}|T_F(k)|^2 = D + Off`.
Finite data (`lemma_bc_second_moment.py`, p=3,5) give `S2/q^n=O(1)`
(max ~0.82) with diagonal dominating and `Off` often negative.

However standard FF BV/large sieve controls all-class variance/diagonal
or character orthogonality; our `W(k)` fixes one residue class `F mod k`
and involves the product `Lambda(x) mu(F-x)`.  Expanding `Off` yields the
prime-pair-with-growing-modulus correlation
`sum_{z1,z2} mu(z1)mu(z2) sum_{deg k=e} Lambda(F-kz1)Lambda(F-kz2)`,
exactly the boundary object already identified in `AOKI_FF.md` and
`COMMON_BLOCKER.md`.  Standard BV/large sieve gives only the diagonal
bound; no proof of `Off<<q^{n+o(n)}` follows.

## 2. Fourier transform in the leading coefficient (remove monic slice)

The monic restriction on `h` can be written via an additive character in
the leading coefficient, converting the slice sum into a full affine-box
sum with an extra additive twist.  Full-affine-box Chowla/Mobius results
(Sawin--Shusterman; GWX unvetted) require either large `q` (with
`10^{O(n)}` constants for GWX) or do not cover the coprime/affine-modulus
correlation.  At fixed `q` near `q>75353p^2` the constants are unusable.
No proof obtained; this might improve a large-`q` asymptotic statement but
not the exact fixed-`q` threshold.

## 3. Bilinear / Vaughan decomposition with coprime condition

Expand `mu(F-kz)` or `Lambda(F-kz)` by a Vaughan identity; the coprime
indicator `1_{(k,z)=1}` can be expanded as
`sum_{d|k,d|z} mu(d)`, introducing another divisor modulus.  The resulting
sum is a Type II/III bilinear form with growing moduli; the FF large sieve
controls diagonal/character sums but not the off-diagonal `prime-pair`
correlation.  Historical Vaughan+Burgess/Kloosterman does not transfer:
there is no pointwise Kloosterman-square-root analog at growing slice
rank.  No proof; this is essentially a reformulation of the same boundary
object.

## 4. L-function moments / zero-free / moment method

`mu(Q-h)` is the quadratic Kummer character of `Disc(Q-h)`.  One could
average its L-function over `Q` or over characters/moduli, using moments
and the function-field Riemann hypothesis.  RH gives individual
eigenvalues weight `q^{D/2}`, but the moment over exponentially many
eigenvalues/characters still needs either a Betti bound or a large-sieve
identity; finite extension traces show normalized traces are `O(1)`, but
no moment theorem for the fixed residue-class boundary is available.
No proof.

## 5. Coprime local complex / affine-fibration recursion

The coprime local complex `C(f;k)` gives an exact chain model whose Euler
characteristic is `mu(f) 1_{(f,k)=1}` (verified in F3/F5 and Lean
`FFLocalComplex.lean`).  Exact affine-fibration recursion exists for
divisor sums, but combining fibers requires a cross-fiber differential;
common-divisor intersections are cones and `CROSS_DIFFERENTIAL_OBSTRUCTION.md`
shows natural poset maps vanish on reduced homology.  No compressed
coprime complex with subexponential Betti/cross-differential was found.

## 6. Pragmatic threshold / twin-side options

- The exact FF Goldbach threshold `q>75353p^2` has residual 4515 fields
  (Bagshaw/SS22); this can potentially be reduced numerically but does
  not close Lemma BC.
- The twin-prime FF result is unconditional at `q>212000p^2`; a two-form
  analogue of the boundary estimate/twin parameter slices might improve
  the twin threshold but does not directly prove Goldbach.

## Summary

None of the six alternatives gives a proof yet.  The most promising
analytic direction is an averaged `S2/Off` large-sieve/Kuznetsov theorem
(idea 1), while ideas 2-5 either reduce to the same prime-pair boundary or
lack the needed cross-differential/constants.  Idea 6 can improve constants
but not close the fundamental Lemma BC gap.
