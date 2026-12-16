# Attempt to imitate recent effective Betti bounds (Pan--Zhang--Zhang,
# Hu--Teyssier, Wan--Zhang)

Goal: use the 2026 effective Betti-number theorems directly or imitate
their proof scheme to derive a usable bound for
    S = sum_{h in M_D} mu(Q-h),   deg Q=d>D,
uniformly for fixed q>75353 p^2 and d -> infinity.  Outcome: no
improvement; the general Betti bounds give the same (2d)^D obstruction.

## 1. Pan--Zhang--Zhang (arXiv:2601.20179)

Theorem shape: for a degree-e hypersurface Y in a possibly singular
projective X subset P^N of dimension n,
    b(Y) <= 3 deg(X) e^n + C e^{n-1}   (or deg(X)e^n+C e^{n-1} for lci X),
asymptotically sharp, with analogous bounds for constructible sheaves.

Apply to our family: f_h = Q-h, h in M_D, with Disc(f_h) a polynomial of
degree <=2d-2 in the D free coefficients (indeed <=2d-2 as a resultant
degree; the weighted-homogeneous structure can lower the degree in the
low variables, but never below ~d for D~d).  Homogenizing Disc=0 gives a
hypersurface Y in P^D of degree e<=2d-2, dimension D-1.  The theorem gives
    b(Y) <= 3(2d-2)^D + C(2d-2)^{D-1} = O((2d)^D).
By Stickelberger, mu(Q-h)=(-1)^d chi(Disc), so the character sum on the
complement is a Frobenius trace on H_c^*(U,L) with rank-one tame L and
Betti dimension bounded by b(Y)+O(1).  Deligne/Lefschetz then yields the
same bound as before:
    |S| <= O((2d)^D q^{D/2}) + (O(q) boundary terms).
At fixed q, the base 2d grows without bound as d->infty, so
`(2d)^D q^{D/2}` loses to the target `q^{D(1-c)}` for every fixed c>0.
Even using the sharper weighted Newton volume (COHOMOLOGY_BETTI_ATTEMPTS
sec. 3), the obtained normalized-volume base `nv^{1/D}` grows with d
(4.45 at d=5,D=3 to 5.80 at d=6,D=4) and eventually exceeds q^{1/4}.

Imitation of the proof scheme: PZZ prove the bound by induction on
ambient dimension using hyperplane slicing/Lefschetz and controlling the
singular/section strata.  Slicing `Disc(Q-h)=0` by hyperplanes in the
coefficient variables does not create extra structure; the recursion
still counts degree^dimension.  The theorem is stated to be sharp for
generic hypersurfaces, so no cohomological induction based only on degree
and dimension can yield a fixed base independent of d.  Only a
special-structure theorem for this discriminant (e.g. exploiting its
weighted-homogeneous/sparse form quantitatively beyond the Newton volume)
could do better, and no such theorem is known.

## 2. Hu--Teyssier (arXiv:2502.11060)

Theorem shape: Betti numbers of constructible sheaves/perverse sheaves
in char p are bounded in terms of rank r, stratification, and highest
logarithmic conductor lc_D(L):
    b_i <= P_i(lc_D(L)) * r,   deg P_i = max{i, 2n-i},
uniformly in algebraic families and independent of ell.

Our local system L is the rank-one quadratic discriminant/Kummer sheaf
on the complement of Disc(Q-h)=0 in the D-dimensional affine parameter
space (tame since p is odd).  Its logarithmic conductor along the
discriminant divisor is controlled by the degree of Disc in the
coefficient variables, O(d) (or the local weighted degree, still growing
with d).  With ambient dimension n=D and middle cohomology i=D,
    b_D(L) <= P_D(O(d)) = O(d^D),
the same scale as PZZ/Deligne.  This bound is uniform in families and
independent of ell, which is conceptually useful, but it does not
produce a fixed base <sqrt(q) uniformly as d->infty.  Applying it to a
shorter auxiliary family (Gou--Wang--Xu s=1) also keeps conductor O(d).

## 3. Wan--Zhang (Adv. Math. 2026)

The published Betti/point-count bounds for varieties and exponential sums
are of the same degree^dimension type (Betti growth controlled by
degree/dimension and exponential-sum estimates via cohomology).  They
provide no q-uniform improvement when the polynomial degree grows with
n at fixed q, and they do not apply directly to the multiplicative
quadratic-character twist without reducing to the same discriminant
sheaf.

## 4. Can the sharpness examples be avoided by our special slice?

The discriminant polynomial Disc(Q-h) is special: weighted homogeneous
and sparse in the low coefficients (our Newton-volume probe gives
smaller normalized volumes than the crude `(2d-2)^D`, by factors 2--10
in tested cases).  But:
- the normalized-volume base nv^{1/D} still grows with d
  (4.45 -> 5.80 in small data), and the degree can reach 2d-2 when
  D is close to d;
- no known theorem bounds these special discriminants by C^D with
  C<q^{1/2}; PZZ sharpness suggests generic linear sections achieve
  degree^dimension, and the low-coefficient slice is a generic enough
  linear section in the top variables.
- Actual sums |S|/q^{D/2} in the finite probe are O(1), far below the
  Betti bound; explaining that requires cancellation among Frobenius
  eigenvalues (trace smaller than Betti), which Betti-number bounds alone
  cannot capture.  This is a monodromy/trace-cancellation question, not a
  Betti-counting question.

## 5. Extended Newton-volume and variance diagnostics (`betti_variance_probe.py`)

- **Newton base growth** for `Disc(Q-h)` (`d=3..7`, `D<=min(d-1,5)`):
  `nv^{1/D}` grows steadily with `d`:
  `d=3: 2.00`, `d=4: 3.16--3.18`, `d=5: 4.24--4.47`,
  `d=6: 5.29--5.86`, `d=7: 6.33--7.28`.
  The crude/nv ratio rises to `14.5` (`d=6,D=5`), but the per-dimension
  base still grows roughly linearly with `d`; no uniform base `<sqrt(q)`
  appears.  At fixed `q~75353p^2` it eventually exceeds `q^{1/4}`.
- **Moments of `S(Q)=sum_{h in M_D}mu(Q-h)` over all monic `Q`** of degree
  `d` (`p=3` a`d<=5`; `p=5,7` `d<=4`):
  * `E_Q[S]=0` exactly in all cases;
  * `max_Q |S|/p^{D/2}` is `1.0--2.3`;
  * `E_Q[S^2]/avg(nonzero mu)` is `0--1.56` (order 1, consistent with
    random-sign variance);
  * `E_Q[S^4]/E[S^2]^2` is roughly `1.2--5.2` (order Gaussian/small-sample);
  * for the top slice `D=d-1`, `S(Q)=0` identically for every tested
    `(p,d)` (`P(S=0)=1`).
  This suggests `S(Q)` behaves like a random trace with square-root scale;
  no special low-rank decomposition is visible.  The top-slice identity
  `D=d-1` is an exact finite cancellation but does not cover the
  `D~d/2` boundary slices needed in Lemma BC.
- Coding cannot produce the uniform Betti/trace bound; these diagnostics
  only rule out simple low-rank/special-factor mechanisms.

## Conclusion

Neither applying nor imitating the recent effective Betti bounds gives
the required `q^{D(1-c)}` estimate at fixed `q>75353 p^2` and
`d->infty`.  They confirm the `d^D` scale is intrinsic to generic
cohomological bounds; a proof would need either a special-structure
bound for this weighted discriminant slice with uniform base <sqrt(q),
or a direct trace/eigenvalue cancellation/monodromy argument beyond
Betti counts (or a new two-point Chowla estimate).  No proof obtained.

## 6. Fourier-spectrum and factorization-type probe (`spectrum_monodromy_probe.py`)

- **Fourier support of `S(Q)` over coefficient space:** for fixed `D<d`,
  `h=t^D+...` runs over all monic degree-`D` polynomials; `Q-h` leaves
  coefficients of degrees `>=D` fixed and runs over all lower `D`
  coefficients.  Hence `S(Q)=sum_{h in M_D}mu(Q-h)` is exactly independent
  of the `D` low coefficients of `Q`, so its additive Fourier transform is
  supported on frequencies with `k_0=...=k_{D-1}=0` (weight `<= d-D`).
  The observed energy fractions (e.g. `p=3,d=4,D=2`: `E<=2=1.0`;
  `p=5,d=3,D=1`: `E<=2=1.0`; `p=3,d=4,D=1`: `E<=1=0.5,E<=2=0.667,
  E<=3=1`) exactly reflect this symmetry; in particular the zero-frequency
  mean is `0` in every tested case.  There is no additional low-dimensional
  Fourier support beyond this trivial invariance.
- **Factorization types vs `S_d` Chebotarev:** empirical cycle-type
  distributions of `Q-h` agree with `S_d` to total-variation distance
  `0.07--0.15` in tested cases:
  `p=3,d=4,D=1/2: TV=0.144`; `p=3,d=5,D=2: 0.149`;
  `p=5,d=3,D=1: 0.113`; `p=5,d=4,D=2: 0.070`.
  Most types are close to `S_d` values, with finite-size/linear-slice bias
  (e.g. `(1,1,1,1)` overrepresented at small `p`); consistent with full
  symmetric monodromy and no visible small/imprimitive group symmetry.
  Finite data only; not a proof of monodromy or trace cancellation.

