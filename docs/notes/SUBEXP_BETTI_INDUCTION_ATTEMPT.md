# Attempt at the subexponential Betti target via multiplicity strata

## Target

For fixed monic `Q` of degree `d`, slice `U_D` (fix coefficients above D-1
of `f=Q-h`, vary lower D coefficients), and rank-one Kummer sheaf
`L_chi` of `chi_2(Disc f)`:
\[
  B(U_D,L_\chi):=\sum_i \dim H_c^i(U_D,L_\chi)
    \le C(q)\,p(d)\,d^C \quad\text{uniformly in }D,
\]
where `p(d)` is the partition number.  Since `p(d)=exp(O(sqrt d))`,
this is subexponential and (via Deligne's trace formula) would give
`|S_D| <= q^{D/2+o(d)}`, enough for the FF boundary/dEH estimate and the
exact `q>75353p^2` threshold.

## Why p(d) is natural: braid/configuration interpretation

For the full coefficient space (`D=d`, before the coordinate slice), the
discriminant complement is the unordered configuration space of `d` roots,
i.e. the classifying space of the braid group `B_d`, with `L_chi` the sign
local system.  The stable homology of braid groups/configuration spaces is
described by configuration-space operad/homology algebras, whose Betti
numbers grow at the partition-number/subexponential scale rather than
factorially in positive degrees (some versions are polynomial algebras on
classes in even degrees, giving partition numbers).  Thus a `p(d)`-scale
Betti bound is plausible for the full family; the fixed-low-coefficient
slice is the harder part.

## Suggested induction: perverse middle extension on multiplicity strata

Let `P_d := j_{!*} L_chi[D]` be the middle extension on the affine
coefficient space `A^D` (or full coefficient space).  For the full
coefficient space, stratification by root multiplicity partition
`lambda=(lambda_1,...,lambda_k)\vdash d` has `p(d)` types.  On the open
stratum `lambda=(1^d)` the sheaf is lisse and generic monodromy around the
discriminant is `-1` (nontrivial); at a singular stratum where roots collide
in clusters of multiplicities `lambda_i`, the local discriminant is a
product of cluster discriminants and pairwise resultants; monodromy can
have invariants when an even number of local signs contribute.

A possible induction:
1. Compute the perverse cohomology sheaves/vanishing cycles of `P_d`
   along each multiplicity stratum `S_lambda`.
2. Each `S_lambda` is a configuration space of `k` distinct roots with
   multiplicity labels; its local systems inherit Kummer characters from
   cluster discriminants/resultants.
3. Assume by induction on the number of distinct roots `k<d` (or on the
   partition refinement order) that the total cohomology over each
   stratum/partition is bounded by `p(d')d^C` with `d'≤d`.
4. Sum over at most `p(d)` strata to obtain `B(U_D,L_chi)≤p(d)^2 d^C =
   exp(O(sqrt d))`.

## Obstacles in executing the induction

1. **Fixed coordinate slice is not the full coefficient space.**  The
   slice fixes high coefficients; the decomposition theorem/stratum
   restrictions are not automatically stable under intersecting with this
   non-generic affine subspace.  Restricting a middle extension to a
   non-generic slice can change monodromy and create new cohomology.
2. **Discriminant is not a normal-crossing divisor at singular strata.**
   Local monodromy at higher multiplicities is not simply a product of
   disjoint `-1` signs; cluster merging involves braid/monodromy groups,
   and the local discriminant can have complicated vanishing cycles.
3. **Configuration-space local-system cohomology.**  Even for `k` distinct
   roots, the local system may be nontrivial with monodromy in a finite
   group; its cohomology can grow with `k` (partition/braid algebra).
   Showing the sum over `lambda` is still `exp(O(sqrt d))` requires a
   precise generating-function/representation-theoretic calculation,
   not currently available.
4. **Uniformity in `D`:** even if the full coefficient-space bound holds
   with partition scale, restricting to the coordinate slice requires a
   uniform Lefschetz/vanishing-cycle statement for arbitrary coordinate
   hyperplane slices; generic Lefschetz does not apply.

## What would be a concrete first success

- Prove the `D=1` and `D=2` cases with explicit counts (Euler/point-count
  curves) uniformly; then attempt an induction in `D` using the pencil in
  the highest free coefficient and Vanishing Cycles.
- Alternatively, replace the coordinate slice by a **generic** linear
  slice, where Hamm--Lê/Lefschetz gives a relation to the full coefficient
  space; then average over the affine group to relate the coordinate slice
  if a uniform Fourier/change-of-variables argument can be found.
- Formalize the partition stratification count (`p(d)=exp(o(d))`) and
  formulate the needed vanishing-cycle bound as an explicit condition
  (a Lean `Prop` skeleton) to guide future work.

## Status

No proof yet.  This note records the most plausible weakened Betti target
(`p(d)d^C`), its natural braid/partition interpretation, and the precise
obstacles: non-normal-crossing monodromy, coordinate-slice non-genericity,
and configuration-space local-system cohomology.
