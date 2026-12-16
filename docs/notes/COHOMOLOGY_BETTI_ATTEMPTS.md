# Attempts to improve cohomological constants / Betti bounds (methods 1--7)

One-by-one attempt on the methods listed in COHOMOLOGY_ALTERNATIVES.md.
No method currently gives the uniform bound at `q>75353p^2`.

## 1. Exact/low-dimensional cohomology of configuration spaces

- For `D=1`, `f=Q-h = t^d - t - a`; `Disc(f)` has degree `d-1` in `a`,
  and the quadratic-character sum is the trace of Frobenius on the
  hyperelliptic curve `y^2 = Disc(f(a))`.  Genus `g <= (d-1)/2`, so the
  Weil/cohomological bound is
      |S| <= (2g+2) sqrt(p) = O(d sqrt(p)),
  with explicit cohomology dimension `2g+2 ~ d`.
  This is a genuine improvement over the crude GX/Deligne constants for
  `D=1`, but still `O(d sqrt p)` (grows with `d`).
- For general `D`, `h` varies in an affine space of dimension `D` and
  `Disc(Q-h)` is a degree-`~2d` polynomial in `D` variables; the
  discriminant complement is a **linear section** of the full coefficient
  configuration space.  Representation stability/cohomology of braid
  configuration spaces applies to the full coefficient space, not to these
  high-codimension coefficient slices.  No bounded Betti theorem is known
  for the sections.

## 2. Sheaf Fourier transform / stationary phase

Fourier transform in the `D` coefficient variables reduces the quadratic
character sum to stationary-phase sums over critical points of
`Disc(Q-h)` with respect to the coefficient directions.  The degree of
`Disc` is `2d-2` and the number of critical points generically grows like
`(2d-2)^D`; controlling the rank of the direct image sheaf requires a
uniform bound on the number of nondegenerate critical points/strata,
which is not available.  In the `D=1` case this recovers the hyperelliptic
bound above; for `D>=2` it does not improve the `d^D` dependence.

## 3. p-adic/Newton-polytope bounds (`cohomology_newton_probe.py`)

Computed symbolically `Disc(Q-h)` for `Q=t^d`, `h=t^D+sum a_i t^i`
(`D<d`), its Newton polytope normalized volume `nv`, and compared with the
crude Deligne degree bound `(2d-2)^D`:

    d  D   terms  deg   normvol   crude(2d-2)^D   ratio
    3  1       2    2       2.0              4     2.00
    4  2       6    4      10.0             36     3.60
    4  3      16    5      32.0            216     6.75
    5  3      19    6      88.0            512     5.82
    5  4      59    7     400.0           4096    10.24
    6  4      76    8    1152.0          10000     8.68

The Newton bound is only a fixed factor `2--10` better than the crude
degree bound; `nv^{1/D}` still grows with `d` (`4.45` at d=5,D=3;
`5.75` at d=6,D=3; `5.80` at d=6,D=4).  Since `d -> infinity` at fixed
`q`, the base per dimension eventually exceeds `q^{1/4}` at our threshold
`q>75353 p^2`; the Newton-polytope route does not produce a uniform
constant.  Adding the `10^{2d}` GX loss is even worse.

## 4. Reducing the auxiliary-variable Betti proof

Gou--Wang--Xu's `s=1` proof encodes squarefreeness by auxiliary
`A_i,B_i` (`deg A<d-1`, `deg B<d`) with degree-<=4 equations, ambient
dimension `L+2d`, giving `10^{L+2d+...}`.  Alternatives:
- use the single discriminant equation of degree `2d-2` in `L` variables:
  Deligne gives `(2d-2)^L q^{L/2}`, whose base grows with `d`;
- eliminate one family of auxiliary variables: the squarefree locus is a
  principal open `Disc != 0`; homological inclusion--exclusion still
  requires incidence correspondences with cohomology dimensions at least
  those of the discriminant cover.
No known multihomogeneous Betti refinement reduces the `d`-dependent
factor to `q^{o(d)}`; the crude `10^{2d}` can be improved only by fixed
constant factors, not by removing the `exp(O(d))` dependence.

## 5. Numerical extraction of actual cohomology

The `D=1` hyperelliptic curve has actual Betti dimension `2g+2=O(d)`
(vs `10^{2d}` in GX), confirming the GX/degree bounds are very loose.
For `D>=2`, point-counting over extension fields `F_{p^r}` and fitting
zeta functions is possible in Sage only for tiny `(p,d,D)` and cannot
establish uniform Betti bounds.  It can only tell us what cohomology
degrees occur in tiny cases.  (At `D=1` the actual sums are `0--5` in the
probe, consistent with `(2g+2)sqrt p`; the bound is still growing in
`d`.)

## 6. Avoid cohomology by a different divisor-switching split

If one restricts cohomology to short divisors `deg c <= theta D`, the
remaining long-divisor term has at most one `h` per `c` and is trivial
termwise; summing over `c` reconstructs the original `Lambda` and cannot
be bounded.  On the short part, single-function Sawin/SS bounds apply
(with their own constants), but the long tail is the obstruction.  No
choice of cutoff removes the `(c,h)` nonlinear family from the tail.

## 7. Selberg sieve / squarefree sieve instead of discriminant cohomology

A Selberg sieve can bound the squarefree indicator/mu^2 averages with
good constants, but the sign of `mu(Q-h)` is parity-sensitive: upper-bound
sieves cannot recover signed Möbius cancellation (the parity problem).
Any signed asymptotic needs a Chowla/Mobius orthogonality input, which is
the missing theorem.  No improvement of Betti constants follows from the
sieve route.

## Conclusion

- `D=1` exact hyperelliptic cohomology improves constants but is only a
  small-degree slice and still `O(d sqrt q)`.
- Newton/Weil/Das--Howe bounds all retain exponential-in-`d` Betti
  factors; numerical Newton volumes show only `2--10x` improvement.
- Reducing auxiliary variables trades `10^{2d}` for `(2d)^L`; no
  degree-independent Betti bound is known.
- Sieve/divisor-switching alternatives do not obtain signed `mu`
  cancellation.

Therefore no method 1--7 yields the required fixed-`q` bound
`S2(F,e)<=n^C D(F,e)`; the missing input remains a uniform effective
cohomological/Betti estimate or a new two-point Chowla bound.

## Addendum (web refresh 2026-12)

Pan--Zhang--Zhang (arXiv:2601.20179) prove asymptotic (sharp) Betti bounds
`~deg(X)d^n` for degree-`d` hypersurfaces in dimension `n`, and
Hu--Teyssier (arXiv:2502.11060) bound Betti numbers of constructible
sheaves polynomially in highest logarithmic conductor with degree
`max{i,2n-i}`.  For our rank-one discriminant local system on a
`D`-dimensional slice these give `O(d^D)` again (no fixed base `<sqrt(q)`
as `d->infty`), and the sharp hypersurface bound shows generic cohomology
cannot beat this.  Wan--Zhang (Adv. Math. 2026) and Sawin--Shusterman
(arXiv:2512.24080, large-q short trace sums) likewise do not remove the
obstruction.  See LITERATURE_2026.md sec. 10.
