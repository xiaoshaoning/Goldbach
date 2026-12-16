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


## Explicit low-D base cases

### D=1: exact curve calculation
With h=t+a and f=Q-t-a=R-a, `Disc(R-a)` is a polynomial in `a` of degree
`d-1` (verified symbolically in `ff_discriminant_degree_probe.py`).
Thus `U_1=A^1\{zeros}` has at most `d-1` punctures; the rank-one Kummer
local system is tame with monodromy `+-1`.  Since `U_1` is a smooth affine
curve, Artin vanishing leaves only `H_c^1` (and `H_c^2` only if the local
system is globally trivial), giving
\[
  B(U_1,L_chi)\le d.
\]
This is uniform in `d`, polynomial, and directly verifies the low-D base.

### D=2: plane curve complement
With `h=t^2+a_1 t+a_0`, `Disc(f)` is a polynomial in `(a_0,a_1)` of total
degree `<=2d-2` (symbolic check).  Thus `U_2` is the complement of a plane
affine curve of degree `O(d)`.  Standard plane-curve/Lefschetz bounds for
its complement with rank-one Kummer sheaf give
\[
  B(U_2,L_chi)\le C d^2.
\]
Again polynomial in `d` with fixed exponent, consistent with the bounded-D
theorem.

The induction difficulty begins at D growing: combining the D=1 and D=2
degree calculations recursively via pencils in the newest coefficient
reproduces `d^D` unless one exploits vanishing-cycle cancellation across
the root-multiplicity strata (the partition-scale induction proposed
above).


## Full coefficient-space test: sign local system is acyclic

Before testing coordinate slices, we computed the full coefficient-space
case `D=d`, where `U_d = Conf_d(C)/S_d = UConf_d(C)` and `L_chi` is the
sign local system of the braid group `B_d`.  Via the Orlik--Solomon algebra
of the braid arrangement, `H^*(Conf_d(C);Q)` is computed with its `S_d`
action; the sign-isotypic Betti numbers are
\[
  b_j^{sign} = \frac1{d!}\sum_{\sigma\in S_d} \operatorname{sgn}(\sigma)
     \operatorname{Tr}(\sigma\mid H^j(Conf_d;Q)).
\]
`scripts/ff_braid_sign_betti_probe.py` gives, for `d=2,3,4,5`:
- Orlik--Solomon Hilbert series `prod_{k=1}^{d-1}(1+kt)` correctly
  (`1,3,2`; `1,6,11,6`; `1,10,35,50,24`);
- all sign-isotypic Betti numbers vanish, total sign Betti `0` at every
  `d=2..5`.
For `d=3`, a direct Fox-calculus check of the braid presentation
`<a,b | aba=bab>` at `t_a=t_b=-1` also gives all cohomology groups zero.

Thus the full-space sign local system is acyclic (at least in the tested
range; plausibly for all `d>=2`).  This falsifies the naive hope that the
subexponential Betti target is inherited from partition-scale homology of
the full unordered configuration space: the full-space Betti number is
zero, not `p(d)`.

Consequences:
1. The partition-number heuristic is **not** supported by the full braid
   configuration space in the sign local system; that space has vanishing
   cohomology.
2. Cohomology of the coordinate slice `U_D` is therefore genuinely
   **relative/boundary** cohomology: it arises from the discriminant
   boundary and monodromy of the family projection, not from the total
   space.  The Leray spectral sequence of the family has a vanishing
   total space with nonzero fibers, so fiberwise cancellation/monodromy
   must be the mechanism.
3. Any induction proof must work with **relative vanishing cycles**
   (pairs of slices/strata), not with a direct restriction of total
   cohomology.


## Relative vanishing-cycle formulation

The full-space acyclicity means the target cannot be a restriction of
total cohomology.  The correct relative induction uses the projection
\[
  p_D: U_D \longrightarrow \mathbb A^1,
  \qquad (c_0,\dots,c_{D-1})\mapsto c_{D-1},
\]
whose fiber over `c_{D-1}` is `U_{D-1}` with the corresponding fixed high
part (after deciding which coordinate is varied).  The symbolic degree
checks in `ff_slice_projection_probe.py` give
`deg_{c_i} Disc(f) = d` for `i>=1` and `=d-1` for `i=0` (tested `d<=5`),
so the discriminant polynomial in the projection variable has bounded
degree `O(d)`.

For a tame rank-one sheaf on a curve, the long exact sequence of
compact-support cohomology for the projection gives a relative inequality
of the form
\[
  B(U_D,L_\chi) \le B(U_{D-1},L_\chi)
     + \sum_{t\in\mathrm{Crit}(p_D)} B(\mathrm{Van}_t(p_D,L_\chi)),
\]
up to the contribution of the base `A^1` / horizontal vanishing at
infinity.  Therefore the following **relative vanishing-cycle condition**
is the key weakened statement:
\[
  \mathrm{VC}(d):\quad
  \sup_{D\le d}\sum_{t\in\mathrm{Crit}(p_D)}
     B(\mathrm{Van}_t(p_D,L_\chi))
  \le C(q)\,p(d)\,d^C .
\]
If `VC(d)` holds, induction in `D` gives
`B(U_D,L_chi)<=C(q)p(d)d^{C+1}` (absorbing the base term), which is
subexponential and suffices for the FF boundary estimate.  Naively the
number of critical values is polynomial (`O(d)` values, each potentially
with Betti `O(d^{D-1})`), which only yields the known `d^D` bound;
`VC(d)` asks for cancellation across the critical values, expected to
come from the root-multiplicity stratification: critical points of the
slice projection occur when the discriminant in the lower coefficients
becomes singular, i.e. when roots collide and local monodromy reduces to
cluster/partition data.

This relative `VC(d)` condition is now the precise target replacing the
naive full-space partition-Hilbert-series hope.


## D=2 critical values: polynomial count and multiplicity interpretation

For `D=2`, fix generic high coefficients `c_2,...,c_{d-1}` and let
`Disc(c_0,c_1)` be the discriminant in the two low coefficients.  The
projection to `c_1` has critical locus
`Disc=0`, `dDisc/dc_0=0`; eliminating `c_0` gives a univariate polynomial
in `c_1` of degree
\[
  d(d-2) \qquad (d=3,4,5:\ 3,8,15),
\]
verified symbolically in `ff_slice_strata_probe.py`.  Thus the number of
critical values is polynomial (`O(d^2)`), confirming that a naive
vanishing-cycle bound still costs `O(d^2)` times fiber Betti and is not
enough by itself for `VC(d)`.  The critical points correspond to root
collisions of higher multiplicity (e.g. a triple root or two double
roots), i.e. to **partition strata** of `d`; the desired `VC(d)` must show
that the total vanishing-cycle cohomology over all these polynomial-many
values grows only at partition scale, rather than each value costing a
full `d^{D-1}` fiber bound.


## Finite-field stratification of D=2 critical points

`scripts/ff_slice_partition_strata_probe.py` fixes generic high
coefficients over `F_p` (`p=13,17,19,23`), enumerates critical points
`Disc(c0,c1)=0`, `dDisc/dc0=0`, and factors the corresponding polynomial
`f` to record its root-multiplicity partition over the algebraic closure.
Aggregated observations:
- `d=3`: only `(3)`.
- `d=4`: `(2,2)`, `(3,1)`, `(4)`.
- `d=5`: `(5)`, `(3,1,1)`, `(2,2,1)`.

Every observed pattern is a **singular root partition** (a root of
multiplicity `>=3` or at least two double roots).  The resultant degree
`d(d-2)` counts these critical points with multiplicity over the closure;
the partition types are a subset of partitions of `d`, hence at most
`p(d)` types.  This supports the picture that the `O(d^2)` critical values
collapse into `<=p(d)` multiplicity types; proving `VC(d)` still requires
bounding the total vanishing-cycle Betti carried by each type uniformly in
`D`, not just counting types.


## Exact D=2 vanishing-cycle count

The `D=2` discriminant curve can be parameterized by the double root `r`:
\[
  c_1(r)=-d r^{d-1}-\sum_{i=2}^{d-1} i c_i r^{i-1},\qquad
  c_0(r)=-r^d-\sum_{i=2}^{d-1} c_i r^i-c_1(r)r .
\]
Symbolic checks (`ff_slice_vanishing_rank_probe.py`, `d=3..6`) give
`deg c1=d-1`, `deg c0=d`, `deg c1'=d-2`.  The plane discriminant curve
has degree `d` and arithmetic genus `(d-1)(d-2)/2`.  Its finite
singularities for generic high coefficients are:
- `d-2` ordinary cusps (where `c1'(r)=0`), each `delta=1`;
- `(d-2)(d-3)/2` ordinary nodes (pairs of distinct double roots), each
  `delta=1`, by the genus formula.

Thus the total number of finite critical points is
\[
  (d-2)+\binom{d-2}{2}=\binom{d-1}{2}=O(d^2).
\]
At each cusp/node the local projection has a rank-one vanishing cycle for
the Kummer sheaf (the two local branches collide), so the **exact total
`D=2` vanishing-cycle rank is `C(d-1,2) = O(d^2)`**.  This is a genuine
polynomial bound for `D=2` (stronger than the naive
`O(d^2)*fiber-Betti` estimate) and provides a concrete base case for
`VC(d)`.  The challenge for growing `D` is to generalize such a
parameterization/stratum count where critical points involve higher
clusters and multiple free coefficients.


## Correction for D>=3: exceptional values, not all critical points

For `D>=3` the discriminant hypersurface projection has a positive-dimensional
singular locus: every fiber already contains moving cusps (triple roots)
and nodes (two double roots).  Therefore summing over all critical points
of `Disc=0` is not the right relative invariant; the finite jumping locus
is the set `Exc_D` of parameter values where the **singularity type or
topology of the fiber changes** (equisingular stratification).

Corrected relative target:
\[
  \mathrm{VC}(d):\quad
  \sup_{D\le d}\sum_{t\in\mathrm{Exc}_D}
     B(\mathrm{Van}_t(p_D,L_\chi))
  \le C(q)\,p(d)\,d^C .
\]
For `D=3`, the generic fiber discriminant curve has cusps `(3,1,...)`
and nodes `(2,2,1,...)`; exceptional values are where a worse cluster
appears.  `scripts/ff_slice3_special_values_probe.py` (finite field
`p=7,11`, `d=4,5`) finds:
- `d=4`: exceptional pattern `(4)` (quadruple root);
- `d=5`: exceptional patterns `(4,1)` and `(3,2)`
  (quadruple root, or triple root plus disjoint double root).

All observed exceptional patterns are worse root clusters of partition
type; the finite check supports the equisingular/partition description.
The `D=2` exact count `C(d-1,2)` remains the base case; for growing `D`
one needs to bound vanishing-cycle cohomology over equisingular
exceptional values via higher-multiplicity cluster partitions.


## D=3 codimension-3 strata and the C(d-1,D) pattern

For `D=3`, the finite exceptional set comes from codimension-3
root-multiplicity strata (since the fixed-high-coefficient slice has
codimension `D=3` in coefficient space).  The codimension-3 partitions and
their intersection counts with a generic slice are:
- `(4)`: `d-3` points (`f'''(r)=0` has degree `d-3`);
- `(3,2)`: `(d-3)(d-4) = 2 C(d-3,2)` (degree of `Disc(h)(r)` where
  `f=(t-r)^3 h`; verified `d=5,6,7`: `2,6,12`);
- `(2,2,2)`: `C(d-3,3)` (checked `d=6,7,8`: `1,4,10`; `d=6,7` via
  explicit elimination, `d=8` via lex Groebner degree 10).

Summing:
\[
  (d-3)+(d-3)(d-4)+inom{d-3}{3}=inom{d-1}{3}.
\]
Combined with `D=1` (`C(d-1,1)=d-1`) and `D=2` (`C(d-1,2)`), the total
number of codimension-`D` exceptional points is
\[
  inom{d-1}{D}\qquad(D=1,2,3).
\]
This suggests the general conjecture that the total intersection degree
of all codimension-`D` root-multiplicity strata with a generic `D`-plane
slice is `C(d-1,D)`.

**Warning:** if this general pattern holds and each codimension-`D` point
carries a nonzero local vanishing cycle, then at `D~d/2`
\[
  \sum_{t\in\mathrm{Exc}_D} B(\mathrm{Van}_t)
  \gtrsim inom{d-1}{D}\sim 2^d/\sqrt d,
\]
which is exponentially larger than `p(d)d^C=exp(O(sqrt d))`.  Thus the
stated `VC(d)` bound is **false** if the pattern persists with nonzero
local ranks.  The subexponential Betti target itself is not disproved
(slice cohomology can be much smaller than the sum of vanishing cycles by
cancellation), but the relative vanishing-cycle route via codimension-`D`
exceptional points cannot prove it.


## First D=4 check (d=6): pattern survives after symmetry

For `d=6`, `D=4` fixes `c5,c4` and leaves `c0..c3` free.  The possible
codimension-4 root-multiplicity partitions are `(5,1)`, `(4,2)`, `(3,3)`.
Eliminating the second root from the two high-coefficient equations gives:
- `(5,1)`: 2 distinct solutions;
- `(4,2)`: 2 distinct solutions;
- `(3,3)`: 2 labelled solutions, but swapping the two equal-multiplicity
  roots gives the same polynomial, so 1 distinct solution.

Total: `2+2+1=5 = C(5,4)`, matching the `C(d-1,D)` pattern
(`scripts/ff_slice_D4_count_probe.py`).  This shows that equal-multiplicity
root symmetries must be divided out when counting stratum intersections.
The general `C(d-1,D)` count remains conjectural, but the `D=1..4` checks
are consistent.


## Exact vanishing at the top slice D=d-1

Translation `t -> t+s` identifies the full monic degree-`d` coefficient
space
\[
  M_d \cong \mathbb C \times U_{d-1},
\]
where `U_{d-1}` fixes the top coefficient `c_{d-1}` and the sign Kummer
local system is trivial along the translation factor.  Since `M_d` with
the sign local system is acyclic (full braid probe), `U_{d-1}` has zero
cohomology:
\[
  B(U_{d-1},L_\chi)=0 .
\]
Equivalently the finite trace
`S_{d-1}(Q)=sum_{h monic deg d-1} mu(Q-h)` vanishes for all `Q`.
`scripts/ff_high_D_vanishing_probe.py` verifies `S_{d-1}=0` for
`(q,d)=(3,3),(3,4),(5,3)`.

Consequences:
1. The slice Betti numbers cannot simply follow the binomial sum
   `sum_{j<=D} C(d-1,j)`; there is massive cancellation by `D=d-1`.
2. The top slice provides an exact (zero) endpoint for any induction or
   duality argument, and suggests a symmetry/duality between low and high
   `D` slices.
3. The subexponential target is trivially true at `D=d-1`; the open
   regimes are intermediate `D`.


## Duality tests and revised primary target

We tested for a possible low/high-`D` duality or reciprocal symmetry.

**Finite traces are not symmetric under `D <-> d-1-D`.**
For `Q=t^d` over `F_q`:
- `(q,d)=(3,4)`: `S_D = (-1, 0, 3, 0)` for `D=0,1,2,3`;
- `(q,d)=(5,4)`: `S_D = (1, 0, -5, 0)`.
Thus there is no simple equality `S_D = +- S_{d-1-D}`.

**Reciprocal polynomial.**  For `c0 != 0`,
`g(t)=c0^{-1} t^d f(1/t)` reverses the coefficient order and satisfies
`Disc(g)=c0^{-2d+2} Disc(f)` up to a fixed factor.  This exchanges high
and low coefficient constraints only after dividing by `c0`; the boundary
`c0=0` is not mapped to a finite slice, so it does not define an
isomorphism `U_D ~ U_{d-1-D}`.  Combined with translation normalization
(`M_d ~ C x U_{d-1}`), these are the natural projective symmetries, but
they do not yield a slice duality.

**Implication for the target.**  The vanishing-cycle route via
codimension-`D` strata is obstructed by the exponentially many
intersections `C(d-1,D)`, and actual slice Betti numbers may also grow
exponentially (the exact top-slice vanishing forces massive cancellation
from any naive binomial count).  However the function-field proof only
needs cancellation in the Frobenius trace:
\[
  \mathrm{TRACE}(d):\qquad
  |S_D(Q;k)|\le q^{D/2}\,p(d)\,d^C
  \quad\text{uniformly in }D,Q,k.
\]
`TRACE(d)` is strictly weaker than the subexponential Betti bound and is
the primary target now: exponential Betti with strong Frobenius
eigenvalue cancellation (or sign alternation across strata) would still
suffice.  Finite probes so far show normalized traces small
(`|S_D|/q^{D/2}` of order 1 or less), consistent with `TRACE(d)`.


## Direct trace cancellation across codimension strata: a model calculation

Suppose the local contribution of codimension-`j` strata enters the
`D`-slice trace with the cohomological sign `(-1)^{D-j}` (the standard
degree shift from vanishing cycles / failure of properness).  Replacing
the unsigned stratum count `C(d-1,j)` by its alternating sum gives
\[
  A(D)=\sum_{j=0}^{D}(-1)^{D-j}\binom{d-1}{j}
      =\binom{d-2}{D},
\]
verified in `scripts/ff_alternating_strata_probe.py`.

This is a genuine cancellation, but it only changes `C(d-1,D)` to
`C(d-2,D)`.  At the middle `D~d/2`,
\[
  \binom{d-2}{D}\sim \frac{2^{d-2}}{\sqrt d},
\]
still exponentially larger than `p(d)d^C=exp(O(\sqrt d))`.  Therefore
alternating signs across codimension strata alone cannot prove
`TRACE(d)`.

What would be needed beyond this model:
1. **Cancellation inside a fixed codimension stratum:** the local
   monodromy/Frobenius eigenvalues at different points of the same
   `C(d-2,D)`-type stratum must cancel, not just alternate by codimension.
   At `D=2`, cusps and nodes each have rank-one local vanishing cycle, so
   there is no same-stratum cancellation in that base case.
2. **Horizontal Leray cancellation:** the total trace is the Euler
   characteristic of the full Leray complex on the base; `R^{D-1}p_*L`
   has nontrivial horizontal monodromy, and the exact top-slice vanishing
   shows strong global cancellation not visible in local stratum signs.
3. **Frobenius phase cancellation:** eigenvalues of Frobenius on
   different strata have phases of size `q^{w/2}`; bounding the trace
   requires square-root cancellation in these phases, not just counting
   strata with signs.

Status: model sign alternation does not suffice; the remaining task is
same-stratum/local-monodromy or horizontal cancellation.


## Horizontal monodromy at D=2: reduced Burau at t=-1

For the projection `p_2: U_2 -> A^1` (`t=c_1`), the generic fiber is
`U_1 = A^1` minus the `m=d-1` roots (in `c_0`) of `Disc(c_0,t)`.  The
Kummer sign local system has monodromy `-1` around each puncture, and
`H_c^1(U_1,L)` has dimension `m-1=d-2`.

As `t` moves around the discriminant curve's critical values, the roots
of `Disc(c_0,t)` braid.  On `H_c^1` this is the reduced Burau
representation at `t=-1`; the standard block
`[[1-t,t],[1,0]]` becomes `[[2,-1],[1,0]]`, and the all-ones vector is
quotiented out.  `ff_burau_monodromy_probe.py` computes common
invariants/coinvariants of all braid generators for `m=2..8`:
\[
  \dim(H_c^1)^{B_m} =
  \dim (H_c^1)_{B_m} =
  \begin{cases}
    1,& m \text{ even } (d\text{ odd}),\\
    0,& m \text{ odd } (d\text{ even}).
  \end{cases}
\]
Thus the horizontal invariant term in the Leray spectral sequence is at
most one-dimensional for `D=2` (and vanishes for even `d`); for `D=2`
this confirms strong horizontal cancellation but by itself does not
produce the full top-slice vanishing (there are also exceptional
vanishing-cycle terms).  It gives a concrete monodromy computation to
generalize to the higher `R^{D-1}p_*L` (`D>=3`) where the braid/Gassner
representation is higher-dimensional.


## Higher-D proposal: exterior powers of the reduced Burau/Gassner rep

For `D>=3`, `R^{D-1}p_*L` is higher-dimensional.  A natural candidate
model is the exterior-power representation
\[
  H_c^{D-1} \;\leadsto\; \Lambda^{D-1}(\text{reduced Burau}_{t=-1}),
\]
of dimension `C(n,D-1)` with `n=d-2`.  `ff_burau_exterior_probe.py`
computes common invariants of these exterior powers for `m=3..7`
(`n=m-1`, `k=1..min(n,3)`):
\[
  \dim\bigl(\Lambda^k V\bigr)^{B_m}
    = \begin{cases}
        1,& n-k\text{ even},\\
        0,& n-k\text{ odd}.
      \end{cases}
\]
For `D=2` (`k=1`) this recovers the Burau parity result.  For general
`D` (`k=D-1`, `n=d-2`) this predicts a horizontal invariant term of
dimension at most one, equal to 1 iff `d-D-1` is even.

Caveats:
1. The exterior-power identification is a conjecture/model: it would
   require proving that the slice cohomology is generated by degree-one
   Gassner/Burau classes with monodromy extended multiplicatively.
   The actual Gauss-Manin monodromy on `R^{D-1}p_*L` may be a genuine
   higher Gassner (pure braid) representation, not simply the exterior
   power.
2. Even if true, the invariant term is at most one-dimensional, so
   horizontal invariance alone gives only a tiny contribution; the
   top-slice vanishing (`D=d-1`) still requires cancellation between
   this one-dimensional horizontal term and exceptional/local terms.
3. At `D=d-1`, `k=n=d-2`, the top exterior power is always invariant
   (one-dimensional), consistent with the translation/full-space
   argument where the total cancellation is global rather than
   horizontal-vanishing.


## Test 1: actual Betti of U_2 (fiber of p_3) for D=3

Using the projection `p_2: U_2 -> A^1`, the generic fiber `U_1` has
`H_c^1` dimension `r=d-2`, and the exceptional values are the
`s=C(d-1,2)` cusps/nodes.  The middle-extension sheaf has stalk drop by 1
at each exceptional value and global invariant dimension
`h0=1` if `d` is odd, `0` if `d` is even (Burau parity).  Leray/Artin
vanishing gives
\[
  h_c^2(U_2,L)=s-r+h0=\binom{d-2}{2}+\mathbf 1_{d\text{ odd}},\qquad
  h_c^3(U_2,L)=h0=\mathbf 1_{d\text{ odd}}.
\]
Hence
\[
  h_c^2-h_c^3=\binom{d-2}{2},
\]
matching the number of nodes of the plane discriminant curve; total Betti
is `C(d-2,2)+2*1_{d odd}`.  The exterior-power model predicts rank
`C(d-2,2)`, so it matches for even `d` but misses one invariant copy for
odd `d` (the `H_c^3=h0` line).  `ff_actual_R_betti_probe.py` verifies the
formulas for `d=3..8`.

## Test 2: genuine pure-braid Gassner matrices

At all `t_i=-1`, the reduced Gassner representation of `P_m` is the
restriction of reduced Burau at `t=-1`; pure generators
`A_{i,j}=sigma_{j-1}...sigma_{i+1} sigma_i^2 sigma_{i+1}^{-1}...`
were built as words.  `ff_gassner_pure_probe.py` computes pure-subgroup
invariants for `m=3..6`:
- for `V` (k=1): dimension `1` for all tested `m`;
- for `Lambda^2 V`: dimension `1` for all tested `m`.
This differs from full-braid invariants (which alternate `1/0` by parity),
so the choice of monodromy subgroup (full braid vs pure braid) changes the
horizontal invariant count by at most one.  The actual `U_2` Betti result
matches the **full-braid** Burau parity, supporting that the geometric
monodromy group is the full braid group, not the pure subgroup.


## Representation-level correction and its caveat

From the actual `U_2` Betti computation, the corrected model is
\[
  W = \Lambda^2 V\quad(d\text{ even}),\qquad
  W = \Lambda^2 V \oplus \mathbf 1\quad(d\text{ odd}),
\]
with `V` the reduced Burau representation at `t=-1` of dimension `n=d-2`.
`ff_corrected_exterior_probe.py` checks dimensions against the actual
`U_2` Betti for `d=3..8` and computes full-braid invariants:
- `d` even: `dim (Lambda^2 V)^{B_m}=1`, extra `0`, so `dim W^{B_m}=1`;
- `d` odd: `dim (Lambda^2 V)^{B_m}=0`, extra `1`, so `dim W^{B_m}=1`.
Hence the corrected model has a one-dimensional full-braid invariant
space for **both parities** of `d`, unlike the uncorrected exterior
model.

**Caveat:** `V` is the `p_2` braid monodromy (varying `c_1`), while the
actual `R^2 p_{3*} L` for `D=3` has Gauss-Manin monodromy as `c_2` varies.
The two monodromy actions are different; the corrected `W` is a formal
representation model on the fiber cohom vector space, not yet the
geometric `p_3` Gauss-Manin representation.  The next genuine test is to
compute the `p_3` monodromy directly (or its invariants) using the
codimension-3 exceptional strata and Picard-Lefschetz transformations.


## Direct `p_3` monodromy test at `d=4`

At `d=4`, `D=3=d-1` is the top slice, so `U_3` has zero cohomology.
The projection `p_3: U_3 -> A^1` has generic fiber `U_2` with
`h_c^2=C(2,2)=1`, `h_c^3=0`, and there is exactly
`C(d-1,3)=C(3,3)=1` codimension-3 exceptional value.  Thus the local
system on the base has a single puncture with scalar monodromy `lambda`
on the one-dimensional `H_c^2`.

If `lambda=1`, the middle-extension sheaf extends as a constant rank-one
sheaf across the puncture, producing nonzero compact-support cohomology
on `A^1`; this contradicts the vanishing of `H_c^*(U_3,L)`.  Hence
`lambda != 1`, and the actual `p_3` monodromy on `H_c^2(U_2,L)` has
**0 invariants**.

The corrected `p_2`-Burau model predicted `dim W^{B_m}=1` for `d=4`.
This discrepancy confirms explicitly that the `p_2` braid monodromy
(varying `c_1`) is **not** the geometric `p_3` Gauss-Manin monodromy
(varying `c_2`).  The next calculation must construct the `p_3`
vanishing-cycle/Picard-Lefschetz action directly (even at `d=4` it is a
nontrivial scalar), not infer it from the `p_2` Burau representation.
`ff_p3_monodromy_d4_probe.py` records the arithmetic/logical check.


## Explicit d=5, D=3 exceptional values

For `f(t)=t^5+t^4+2t^3+c_2t^2+c_1t+c_0` (`c_4=1,c_3=2`,
projection `t=c_2`), `ff_p3_d5_special_values_probe.py` computes
symbolically the four codimension-3 exceptional values:
- `(4)` quadruple-root type:
  `t = 26/25 +- 32 i/25` (from `f'''(r)=12(5r^2+2r+1)`);
- `(3,2)` triple-root plus disjoint double-root type:
  `t = 26/25 +- (32 sqrt(6)/225) i` (from `Disc(h)(r)` where
  `f=(z-r)^3 h`).

Thus the fiber rank-4 horizontal local system has four distinct
punctures: two of type `(4)` and two of type `(3,2)`.  The local
Picard-Lefschetz transformations at these four points are still to be
constructed; this probe provides their exact locations and confirms the
codimension-3 count `2+2=4=C(4,3)`.


## Direct `p_3` monodromy at `d=5`: node subspace

For `d=5`, the three nodes of the plane discriminant curve are
parameterized by roots `u` of the cubic
\[
  P_t(u)=5u^3+6u^2+4u+2-t=0 ,
\]
where `u=r+s` for the two double roots and `v=rs` is rational in `u,t`.
The crucial split is:
- the branch values of `P_t` are exactly the two `(3,2)` exceptional
  values; loops around them give transpositions of two node roots;
- the two `(4)` exceptional values are unbranched in `u`, but at each a
  node discriminant `Delta=u^2-4v=(r-s)^2` vanishes, giving a sign flip
  of one node basis vector.

Numerical continuation around the four exceptional values
(`ff_p3_d5_node_monodromy_probe.py`) gives the signed permutation
matrices in a common base labeling:
- `(3,2)+`: transposition `(0 1)`, signs `(+,+,+)`, determinant `-1`;
- `(3,2)-`: transposition `(0 2)`, signs `(+,+,+)`, determinant `-1`;
- `(4)+`: sign flip on coordinate `2`, determinant `-1`;
- `(4)-`: sign flip on coordinate `1`, determinant `-1`.

Intersecting their fixed subspaces gives **node-subspace invariant
dimension `0`**.  Every monodromy has determinant `-1`, so the
determinant character is nontrivial; if the extra `d`-odd line carries
this determinant character, it also has no invariants and the total
`p_3` horizontal invariants are `0` for `d=5`.  (That extra-line
character remains a hypothesis.)
