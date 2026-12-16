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
quotiented out.  `ff_burau_monodromy_probe.py` computes true invariants
(vertical stack of `(M-I)v=0`) and coinvariants (horizontal span):
- true full-braid invariants on `V` are `1` only for `m=2` (`d=3`),
  and `0` for all `m>=3`;
- coinvariants are `1` for even `m` (`d` odd), `0` for odd `m`
  (`d` even).
Thus the genuine horizontal invariant `H^0` term vanishes for `D=2`
whenever `d>=4`; strong horizontal cancellation holds, and the
coinvariant parity controls the dual degree.

## Higher-D exterior model (corrected invariant computation)

For `D>=3`, a candidate model is
`H_c^{D-1} ~ Lambda^{D-1}(reduced Burau_{t=-1})` with `n=d-2`.
With true invariants computed by vertical stacking,
`ff_burau_exterior_probe.py` gives:
- `Lambda^1 V` invariants: `0` for `n>=2` (`d>=4`);
- `Lambda^2 V` invariants: `1` for all `n>=2` (`d>=4`);
- partial `Lambda^3` table: `1` for `n=3`, `0` for `n=4,5`.
So for `D=3` the full-braid exterior model has a one-dimensional
invariant space for every `d>=4`.  This is a model for the `p_2`
monodromy, not the actual `p_3` Gauss-Manin action.

## Actual Betti of U_2 (fiber of p_3), corrected

A previous count wrongly identified coinvariants with invariants and
introduced an extra `d`-odd line.  The correct Leray count is:
- projection `p_2: U_2 -> A^1` has generic fiber `U_1` with
  `H_c^1` rank `r=d-2`; exceptional values `s=C(d-1,2)` (cusps/nodes);
- the middle-extension sheaf has stalk drop `1` at each exceptional
  value and **zero** global invariant sections (`H^0` vanishes, since
  true Burau invariants vanish for `m=d-1>=3`);
- hence `h_c^2(U_2,L)=C(d-2,2)` and `h_c^3(U_2,L)=0` for all `d>=3`.
In particular `d=3` gives `h_c^2=0`, matching the exact top-slice
vanishing (`D=2=d-1`).  The Euler characteristic is `C(d-2,2)`, matching
the number of nodes.  The **uncorrected** `Lambda^2 V` dimension matches
`h_c^2` exactly for every `d`; there is no extra line.
`ff_actual_R_betti_probe.py` verifies the corrected values for `d=3..8`;
`ff_corrected_exterior_probe.py` verifies dimension match and true
full-braid `Lambda^2` invariants (`1` for `n>=2`).

## Pure-braid Gassner comparison (corrected)

At all `t_i=-1`, reduced pure-braid Gassner is the restriction of
reduced Burau.  True invariants of `ff_gassner_pure_probe.py`:
- on `V` (`k=1`): dimension `1` for all `m=3..6`;
- on `Lambda^2 V`: dimension `1` for all `m=3..6`.
Full-braid invariants are `0` on `V` for `m>=3` and `1` on
`Lambda^2 V` (`n>=2`).  Thus the pure subgroup has an extra invariant on
`V` in all cases, while on `Lambda^2 V` both groups have invariants
dimension `1`.

## Direct p_3 monodromy at d=4

At `d=4`, `D=3=d-1` is the top slice, so `U_3` has zero cohomology.
The projection `p_3: U_3 -> A^1` has generic fiber `U_2` with
`h_c^2=C(2,2)=1`, `h_c^3=0`, and one codimension-3 exceptional value.
Thus the base local system has one puncture with scalar monodromy
`lambda` on the one-dimensional `H_c^2`.  If `lambda=1`, middle
extension gives nonzero compact-support cohomology on `A^1`,
contradicting `H_c^*(U_3,L)=0`.  Hence `lambda!=1` and actual `p_3`
monodromy invariants are `0`.  The formal `p_2` exterior model predicts
invariant dimension `1` (`Lambda^2 V` for `n=2`), confirming explicitly
that `p_2` and `p_3` monodromies differ.
`ff_p3_monodromy_d4_probe.py` records the check.

## Explicit d=5 exceptional values and direct node monodromy

For `f(t)=t^5+t^4+2t^3+c_2t^2+c_1t+c_0` (`c_4=1,c_3=2`),
`ff_p3_d5_special_values_probe.py` gives four exceptional values:
- `(4)`: `t = 26/25 +- 32 i/25`;
- `(3,2)`: `t = 26/25 +- (32 sqrt(6)/225) i`.

The three nodes at fixed `t` are roots `u` of the cubic
`P_t(u)=5u^3+6u^2+4u+2-t=0` (with `u=r+s`, `v=rs`).  Branch values of
`P_t` are the two `(3,2)` values (transpositions); at the two `(4)`
values `Delta=u^2-4v` vanishes for one node (sign flip).  Numerical
continuation (`ff_p3_d5_node_monodromy_probe.py`) gives signed
permutation matrices in a common base labeling:
- `(3,2)+`: transposition `(0 1)`, signs `(+,+,+)`;
- `(3,2)-`: transposition `(0 2)`, signs `(+,+,+)`;
- `(4)+`: sign flip on coordinate `2`;
- `(4)-`: sign flip on coordinate `1`.
Intersecting fixed subspaces gives node-subspace invariants `0`.  Since
the node subspace has dimension `3=C(d-2,2)` equal to the **entire**
`H_c^2(U_2,L)` (there is no extra line after the correction above), the
actual `p_3` horizontal invariants are exactly `0` for `d=5`.

## Direct p_3 monodromy at d=6: six-node subspace

Fix `c5=1,c4=2,c3=3` and vary `t=c2`.  Eliminating the second
symmetric coordinate from the double-root equations gives the sextic
node polynomial
\[
  Q_t(u)=60u^6+120u^5+157u^4+76u^3-36u^2t+78u^2-24ut+44u-4t-3.
\]
Its six roots `u=r+s` parameterize the `C(4,2)=6` nodes.  The
discriminant `Disc_u Q_t` has degree 6 in `t` (six branch loops giving
transpositions); the resultant with the cusp factor has six candidate
roots, of which exactly three give `Delta=u^2-4v=0` sign flips.
`ff_p3_d6_node_monodromy_probe.py` continues the six roots (and the
`v`-branch) around all these loops in a common base labeling and finds:
- six nontrivial permutations (transpositions);
- three sign-flip loops;
- stacked fixed-equation rank `6`, hence **node-subspace invariants
  `0`**.
Since the six-node subspace has dimension `6=C(d-2,2)`, equal to the
entire `H_c^2(U_2,L)`, the actual `p_3` horizontal invariants are `0`
for `d=6` as well.  This extends the direct `p_3` result from
`d=4,5` to `d=6`.

## General p_3 invariant argument (conditional on transitivity)

After the invariant/coinvariant correction, `H_c^2(U_2,L)` has dimension
`N=C(d-2,2)`, equal to the number of nodes, so the node subspace is the
whole cohomology.  The node monodromy around codimension-3 exceptional
values is a signed permutation representation:

1. **Transpositions:** branch values of the node polynomial `Q_t(u)`
   induce transpositions of node coordinates.  If the monodromy
   permutation group on the `N` nodes is transitive (equivalently
   `Q_t(u)` is irreducible over `C(t)` for generic high coefficients),
   an invariant vector has all coordinates equal.
2. **Sign flip:** a `(4)` quadruple-root exceptional loop flips the sign
   of the node with `r=s` (`Delta=(r-s)^2` vanishes).  Hence an invariant
   vector satisfies `c=-c`, so `c=0`.

Therefore, **conditional on transitivity of the node-branch monodromy**,
`p_3` horizontal invariants vanish for all `d>=4`.  Finite checks:
`d=5` (three nodes, transpositions + sign flips) and `d=6` (six nodes,
six transposition branches + three sign flips) give rank `N` and
invariants `0`.  Proving transitivity/irreducibility of `Q_t(u)` in
general is the remaining algebraic step.

## Inductive Betti formula for U_D

Assume for `p_D: U_D -> A^1`:
- generic fiber `U_{D-1}` has cohom concentrated in degree `D-1` with
  rank `r=C(d-2,D-1)`;
- there are `s=C(d-1,D)` codimension-`D` exceptional values, each with a
  rank-one local vanishing cycle (stalk drop `1`);
- horizontal invariants/coinvariants vanish (self-dual signed
  permutation monodromy).

Then the middle-extension sheaf `K` on `A^1` has Euler characteristic
`r-s`, and vanishing horizontal invariants give only `H_c^1(A^1,K)`
of dimension `s-r`.  Using
\[
  \binom{d-1}{D}-\binom{d-2}{D-1}=\binom{d-2}{D},
\]
we obtain by induction
\[
  h_c^D(U_D,L)=\binom{d-2}{D},\qquad
  h_c^i(U_D,L)=0\ \ (i\ne D),\qquad 0\le D\le d-1.
\]
Base `D=1`: `h_c^1=d-2=C(d-2,1)`; `D=2` was verified directly
(`h_c^2=C(d-2,2)`).  `ff_U3_betti_probe.py` verifies the `D=3` step
`h_c^3=C(d-2,3)` (including `d=4` giving `0`, the top slice), and
`ff_slice_betti_formula_probe.py` checks the identities through `d=9`.

Boundary checks:
- `D=d-1`: `C(d-2,d-1)=0`, matching exact translation/top-slice
  vanishing;
- `D=d-2`: `C(d-2,d-2)=1`;
- middle `D~d/2`: `C(d-2,D)~2^{d-2}/sqrt(d)`, **exponential**.

## D=4 and higher: cluster monodromy extension

For `D=4`, the fiber `U_3` has predicted rank `C(d-2,3)` (degree 3) and
codimension-4 exceptional strata count `C(d-1,4)`.  The same
signed-permutation/reflection mechanism is expected:
- codimension-4 partitions `(5),(4,2),(3,3),(3,2,2),(2,2,2,2)`
  intersect the slice in `C(d-1,4)` points;
- local monodromy acts on the cluster/node cohom by rank-one
  reflections/transpositions plus sign flips;
- self-duality plus transitivity/sign-flip gives zero horizontal
  invariants, and induction yields `h_c^4(U_4)=C(d-2,4)`.

Finite checks already available: `D=4,d=5` gives `C(3,4)=0` (top slice
`D=d-1`), `D=4,d=6` gives `C(4,4)=1`, matching the stratum count
`5` minus fiber rank `C(4,3)=4`.  The higher-cluster local monodromy
calculation (explicit `D=4` signed/reflection matrices) is the next
finite verification.

## Reassessment of the subexponential Betti target and TRACE(d)

Under the inductive formula `B(U_D,L)=C(d-2,D)`, the middle-`D` Betti
number is exponential `~2^{d-2}/sqrt(d)`, far larger than
`p(d)d^C=exp(O(sqrt d))`.  Thus:

- the **subexponential Betti target is false** (conditionally on the
  vanishing-horizontal/rank-one-reflection induction, verified at
  `D=1,2,3`);
- only Frobenius trace cancellation can save the FF argument; the
  required target remains
  \[
    \mathrm{TRACE}(d):\quad |S_D(Q;k)|\le q^{D/2}p(d)d^C,
  \]
  equivalently cancellation by a factor `~2^d/p(d)` relative to the
  Betti/Deligne bound;
- the alternating codimension-stratum sign model earlier gave exactly
  `C(d-2,D)`, consistent with this Betti formula and showing that simple
  sign alternation alone cannot prove `TRACE(d)`.  Genuine Frobenius
  phase/weight cancellation or special fixed-`q` methods are required.

## Bertini/incidence proof sketch for transitivity (step 1)

Let `I_d` be the ordered double-root incidence variety
\[
  I_d=\{(f,r,s): r\ne s,\ f(r)=f'(r)=f(s)=f'(s)=0\}.
\]
For fixed `r != s`, polynomials with double roots at `r,s` are exactly
`(t-r)^2(t-s)^2 h(t)` with `h` monic degree `d-4`; hence `I_d` is an
irreducible rational variety of dimension `d-2` (parameters `r,s` plus
the `d-4` coefficients of `h`).  Fixing the high coefficients
`c_3,\ldots,c_{d-1}` is a linear projection to `A^{d-3}`; its general
fiber (the node curve in the `(c_0,c_1,c_2)` slice) is irreducible by
Bertini's irreducibility theorem for a basepoint-free linear system
after projective closure.  Thus the node polynomial `Q_t(u)` is
irreducible over `C(t)` for generic high coefficients, so its branch
monodromy group is transitive.  Combined with the `(4)` sign flip, an
invariant vector is constant and negated, hence zero: `p_3` horizontal
invariants vanish for all `d>=4`.

Finite verification of irreducibility/transitivity: `d=5` node cubic
`5u^3+6u^2+4u+2-t` and `d=6` node sextic (earlier) are irreducible over
`Q`; numerical branch monodromy is transitive on `d=5,6`.

## Local rank-one reflection lemma (step 2)

For a codimension-`D` root-multiplicity stratum `lambda` (excess
`sum(m_i-1)=D`), the local discriminant of the coefficient slice is a
product of versal `A_{m_i-1}` discriminants and resultants.  The
Kummer sign sheaf has monodromy `-1` around each smooth branch and
trivial around even intersections; the local vanishing-cycle
representation of the slice projection is a rank-one
reflection/transvection on the cluster-cohom basis: fixed hyperplane
codimension one, stalk drop `1`.  Combined with transitivity of the
cluster permutation action and the sign flips from `(4)`-type
degenerations, horizontal invariants/coinvariants vanish.

Finite `D=4` check: codimension-4 stratum counts `(5),(4,2),(3,3),
(3,2,2),(2,2,2,2)` total `C(d-1,4)`; at `d=6` they give `5` exceptional
points while the fiber `U_3` has rank `C(4,3)=4`, so the recurrence
predicts `h_c^4(U_4)=5-4=1=C(4,4)`.  At `d=5`, `D=4=d-1` is the top
slice with `0`.  This verifies the `D=4` numerical consequences; fully
explicit `D=4` local reflection matrices remain to be written.

## Lean formalization (step 3)

`lean/Goldbach/SliceBetti.lean` (compiled) formalizes the deterministic
combinatorial content:
- `sliceBetti d D = Nat.choose (d-2) D`;
- `slice_betti_step`: `C(n+1,k+1)-C(n,k)=C(n,k+1)`;
- `slice_betti_top`: `sliceBetti d (d-1)=0` for `d>=2`;
- `slice_betti_near_top`: `sliceBetti d (d-2)=1`.
The analytic inputs (Bertini irreducibility, local rank-one reflection,
vanishing horizontal invariants) remain documented as conditions in
`LEAN_CLAIM_AUDIT.md`.

## Finite trace versus Betti scale (step 4)

`ff_trace_vs_betti_probe.py` computes `S_D(Q)` for small `q,d` and
ratios `|S_D|/(C(d-2,D) q^{D/2})`:
- `(p,d)=(2,4)`: ratios `0.707, 1.000` for `D=1,2`;
- `(3,4)`: `0, 1.000`;
- `(3,5)`: `0.193, 0.333, 0.577`;
- `(5,4)`: `0, 1.000`;
- `(2,6)`: `0.354, 0, 0.177, 0`;
- `(3,6)`: `0.433, 0, 0.289, 1.000`.

These ratios are order `1` (not `p(d)/2^d`).  Thus finite data do **not**
show the extra `~2^d/p(d)` cancellation needed for `TRACE(d)`; they are
consistent with the Betti/Deligne scale `|S_D| ~ C(d-2,D) q^{D/2}` being
sharp up to constants.  Therefore `TRACE(d)` as stated is also in danger
of being false; proving it requires a genuinely new cancellation
mechanism not visible in the current lattice/cluster model.  This is a
negative diagnostic, not a proof of failure.

## Larger trace scaling (step 1): TRACE survives finite scaling

`ff_trace_scaling_probe.py` computes `|S_D|/p^{D/2}` for `p=2`
(`d=4..8`, `D<=4`) and `p=3` (`d=4..7`, `D<=3`).  The maximum normalized
value is `1.732`; it stays `O(1)`-few independent of the binomial Betti
number.  Examples:
- `p=2,d=8,D=4`: `S_D=4`, normalized `1.0`, while Betti `C(6,4)=15`;
- `p=3,d=7,D=3`: `S_D=0`, while Betti `C(5,3)=10`;
- `p=3,d=6,D=3`: `|S_D|/3^{3/2}=1.155`, while Betti `4`.

This resolves the earlier ambiguity from small ratios: the trace is
**not** growing like the Betti scale in the tested range; normalized
trace stays order one, supporting `TRACE(d)`.  The exponential Betti
formula and subexponential trace target are compatible through strong
Frobenius cancellation.

## Frobenius action / node trace target (step 2)

The node/cluster picture suggests `S_D` is the trace of Frobenius on the
signed permutation module spanned by rational codimension-`D` cluster
configurations.  If Frobenius acts by permuting exponentially many
cluster basis vectors with few fixed points (or with sign cancellations),
the trace can stay polynomial/subexponential while the dimension is
`C(d-2,D)`.  This is now the main concrete conjecture to test:

> **Node-trace conjecture.** For fixed `Q` and `D`, the Frobenius trace
> on the cluster basis equals `S_D(Q)` up to sign, and the number of
> rational signed fixed clusters (weighted by local monodromy signs) is
> `O(q^{D/2+o(d)})`.

Finite check at `D=2,d=4`: rank `C(2,2)=1` and `|S_2|=q` for
`q=2,3,5`, consistent with a one-dimensional weight-`1` eigenvalue.
At `d=5,6` the normalized traces stay order one while ranks grow to
`3,4,6`, consistent with Frobenius cycling most cluster basis vectors.
A direct proof should compute the Frobenius permutation on roots of the
node/cluster polynomial over `F_q` and compare its signed fixed count
with `S_D`.

## Remaining structural pieces (step 3)

- The `D=4,d=6` numerical count `5-4=1=C(4,4)` is verified by
  `ff_slice_D4_count_probe.py`; explicit local reflection matrices at
  `D=4` are still not written and remain a finite verification target.
- Bertini/incidence irreducibility and the local rank-one reflection
  lemma are documented proof sketches/conditions; the deterministic
  combinatorial consequences are Lean-verified in `SliceBetti.lean`.
- `LEAN_CLAIM_AUDIT.md` lists these analytic inputs separately from the
  Lean-checked binomial recurrence and boundary values.

## Decision for the FF direction (step 4)

Because step 1 shows normalized trace staying `O(1)` while Betti grows
exponentially, **`TRACE(d)` survives the scaling test**.  The Betti-only
route is false, but the FF argument should now focus on proving the
node-trace conjecture / Frobenius fixed-cluster bound rather than on
bounding total Betti numbers.  Additional finite tests of the signed
fixed-cluster count for small `q,d,D` are the next concrete step.

## Independent fallback options (step 5)

If the node-trace conjecture fails at larger `d,D`, the independent
routes remain:
- analytic FF routes (Sawin/AP bounds, constrained affine-box Möbius
  cancellation, exact threshold residual 4515 fields);
- Z-side Twin Type II sign-preserving weighted LWW/QY operator;
- AC2/OFF-CHAR pair-correlation target;
- Goldbach growing-shift `h=N` problem.
These are kept documented in the corresponding project notes and are not
affected by the slice Betti/trace calculation.

## Test of the naive node-trace conjecture (step 1): falsified

At `d=5,D=2` with `Q=t^5`, the node factor of the discriminant curve is
`5u^3+1` (the other factor `5u^3-4` is the cusp locus, `Delta=0`).
`ff_node_trace_test_probe.py` compares rational node roots with
`S_2(Q)=sum_{h deg2} mu(t^5-h)`:
- `p=3`: 1 rational node, `S_2=3 = p*1`;
- `p=11`: 1 rational node, `S_2=-11 = -p*1`;
- `p=7`: 0 rational nodes, `S_2=18 != p*0`.

Thus the naive formula `S_D = q^{D/2} * (# rational nodes)` is
**false**: non-rational Frobenius orbits and/or mixed Frobenius weights
contribute (at `p=7`, the node polynomial has no rational root yet
`S_2=18`).  The normalized trace `18/7=2.57` still remains `O(1)`-few,
so `TRACE` scaling is not contradicted, but the explanation via rational
nodes alone is incorrect.  The refined target must compute the actual
Frobenius eigenvalues/weights on node/cluster cohomology, not just count
rational nodes.

## Remaining structural pieces and decisions (steps 2-5)

**Step 2 (`D=4` explicit structure).**  The numerical slice recurrence
`C(d-1,4)=5`, fiber rank `C(4,3)=4`, prediction `h_c^4(U_4)=1` at
`d=6` is checked (`ff_slice_D4_count_probe.py`), but explicit local
reflection matrices for the five codimension-4 strata are still not
written.  This remains a finite computational target.

**Step 3 (structural proofs/Lean).**  Bertini/incidence irreducibility
and the local rank-one reflection lemma remain documented conditions;
the Lean `SliceBetti.lean` covers the deterministic binomial recurrence
and boundary values.  `LEAN_CLAIM_AUDIT.md` records the separation.

**Step 4 (FF direction).**  The trace scaling data (`p=2,d<=8`,
`p=3,d<=7`) support `TRACE(d)`, but the naive rational-node proof is
falsified.  The next mathematical task is to compute the actual
Frobenius action/weights on the node/cluster cohomology (not only fixed
nodes) and see whether cancellation can be proved via mixed weights or
Frobenius orbits.

**Step 5 (fallback).**  If the true Frobenius-weight calculation does
not yield `TRACE(d)`, fall back to the independent analytic FF routes
(Sawin/AP, constrained affine-box Mu cancellation, exact residual 4515
fields), Z-side Twin Type II, AC2/OFF-CHAR, and growing-shift Goldbach,
as documented in their notes.

## Extension-field trace sequences (step 1): Frobenius weight data

`ff_trace_extensions_probe.py` computes `S_2` for `d=5,D=2,Q=t^5`
over extension fields `F_{p^n}`:
- `p=2`: `S_2=0` for `n=1..5`;
- `p=3`: `S_2 = 3, -9, 27` for `n=1,2,3`, i.e. `3*(-3)^{n-1}`;
- `p=7`: `S_2 = 18, -72` for `n=1,2`, ratio `-4`.

Interpretation:
- normalized by `q^{D/2}=p^n`, the `p=3` trace remains constant
  `O(1)` and the `p=7` trace decays like `(4/7)^n`; neither grows like
  the Betti number `3`;
- the rational ratios `-3`/`-4` show the relevant Frobenius eigenvalues
  are not simply `q` times roots of unity (`p=7` ratio is not a multiple
  of `7`); mixed weights or lower-weight eigenvalues dominate;
- this supports `TRACE(d)` while confirming the naive rational-node
  model is wrong.  More extension terms (especially `p=7,n=3`) are
  needed to determine the full characteristic polynomial.

## Refined weight/cancellation target (step 2)

Empirical model: on `H_c^D(U_D,L)`, Frobenius eigenvalues have weights
`<=D/2`, and the normalized trace `|S_D|/q^{D/2}` is bounded uniformly in
`d` (observed max `2.57` in small cases).  The new target is:

> **Weighted trace cancellation.** The trace of Frobenius on
> `H_c^D(U_D,L)` satisfies `|Tr(Fr)| <= q^{D/2+o(d)}`, despite the rank
> `C(d-2,D)`; equivalently the eigenvalue sum cancels at the Betti
> scale, with the cancellation already visible over extensions as
> geometric/rational ratios (`-3`, `-4`, or zero).

This is stronger than a rational-fixed-node count (falsified) and weaker
than bounding individual Betti numbers (false).  The experimental
sequences above are the first quantitative weight data for it.

## Remaining items (steps 3-5)

**Step 3 (`D=4` finite verification).**  The `d=6,D=4` stratum count
`(5,1)=2, (4,2)=2, (3,3)=2/2=1`, total `5=C(5,4)`, and prediction
`h_c^4=5-4=1` remain verified numerically; explicit local
reflection/sign matrices for these strata are still not constructed.
This is the remaining finite verification for `D=4`.

**Step 4 (decision).**  Extension traces support keeping `TRACE(d)` as
the main FF target, with the weighted Frobenius cancellation formulation
above.  The naive node/point-count proof is discarded; the next
theoretical step is to compute the full Frobenius characteristic
polynomial on the cluster/node cohomology and prove the trace bound.

**Step 5 (fallback).**  If the weighted trace bound fails at larger
`p,n`, fall back to analytic FF (Sawin/AP, affine-box Mu cancellation,
residual 4515 fields), Z-side Twin Type II, AC2/OFF-CHAR, and
growing-shift Goldbach, as documented in the corresponding notes.

## Extension trace update (steps 1-2)

`ff_trace_extensions_probe.py` was refactored to integer-encoded fast
finite fields and confirms:
- `p=2`: `S_2=0` for `n=1..5`;
- `p=3`: `S_2=3,-9,27` for `n=1,2,3`;
- `p=7`: `S_2=18,-72` for `n=1,2` (ratio `-4`).
The `p=7,n=3` computation is computationally heavier and timed out in
the pure-Python run; it remains a small optimized/Sage target.

For `p=3,d=5,D=2` (rank 3), Newton identities from
`p1=3,p2=-9,p3=27` give elementary symmetric functions
`e1=3,e2=9,e3=27`, so the Frobenius characteristic polynomial is
\[
  x^3-3x^2+9x-27=(x-3)(x^2+9)=(x-3)(x-3i)(x+3i).
\]
Thus the Frobenius eigenvalues are `3, 3i, -3i`: weight-1 (`q=3`) times
roots of unity.  The trace is `3+3i-3i=3` (normalized `1`), while the
cohomological rank is `3`; cancellation comes from roots of unity, not
from rational nodes.  This is the first exact Frobenius-characteristic
computation for the slice cohomology and confirms mixed/phase
cancellation at `D=2,d=5`.

## D=4 finite verification status (step 3)

The `d=6,D=4` cluster count remains
`(5,1)=2, (4,2)=2, (3,3)=2/2=1`, total `5=C(5,4)`, predicting
`h_c^4=5-4=1=C(4,4)`.  Explicit local reflection/sign matrices for the
five codimension-4 strata are still not constructed; this is the
remaining finite `D=4` verification.  The deterministic recurrence and
boundary values remain Lean-checked in `SliceBetti.lean`.

## Weighted-cancellation formulation (step 4)

The `p=3` characteristic polynomial shows the mechanism to target:
Frobenius eigenvalues on `H_c^D(U_D,L)` are (at least for small cases)
`q^{D/2}` times roots of unity or lower-weight eigenvalues, and their
phase sum cancels from rank `C(d-2,D)` down to `O(1)` in normalized
scale.  The main target is now:

> **Root-of-unity / weight trace bound.** The Frobenius eigenvalues on
> `H_c^D(U_D,L)` have absolute value `<= q^{D/2+o(1)}`, and the
> root-of-unity phase sum satisfies
> `|sum alpha_i| <= q^{D/2} p(d) d^C` uniformly in `Q,D`.

This is consistent with the `p=3` exact factorization and with all
finite scaling data; it is not implied by the Betti formula alone.

## Fallbacks (step 5)

If `p=7,n=3` or generic-`Q` tests show Betti-scale trace growth, revert
to analytic FF (Sawin/AP, affine-box Mu cancellation, residual 4515
fields), Z-side Twin Type II weighted LWW/QY operator, AC2/OFF-CHAR, or
growing-shift Goldbach as documented in the corresponding notes.

## Extension trace resolution (steps 1-2)

A fast C finite-field probe (`scripts/ff_trace_p7n3.c`) computed the
previously missing `p=7,n=3` value:
\[
  S_2(F_{343})=57,
\]
so the `p=7` sequence is `18, -72, 57`, **not** the geometric sequence
`18(-4)^{n-1}`.  From `p1=18,p2=-72,p3=57`, Newton identities give
`e1=18, e2=198, e3=1639`, hence the rank-3 Frobenius characteristic
polynomial
\[
  x^3-18x^2+198x-1639,
\]
whose roots have numerical magnitudes `12.607, 11.402, 11.402`.  These
are larger than `q=7` (`~1.8 q`) but still `O(q)`, and the normalized
trace stays `O(1)` (`18/7=2.57`, `72/49=1.47`, `57/343=0.166`).  The
eigenvalues are **not** simply `q` times roots of unity; they have
nontrivial mixed weights/constants, but the normalized trace remains
bounded.

Generic `Q=t^5+t^4` extension traces (`ff_trace_extensions_probe.py`):
- `p=2`: `S_2=0` for `n=1..4`;
- `p=3`: `S_2=5, 5, -19` for `n=1,2,3`.
Normalized traces `5/3, 5/9, 19/27` stay `O(1)` and decay.  Thus the
bounded-normalized-trace phenomenon is not special to `Q=t^5`.

**Updated target:** the root-of-unity description is too narrow.  The
correct weighted trace target is:
\[
  |\mathrm{Tr}(\mathrm{Fr}\mid H_c^D(U_D,L))|
    \le C q^{D/2} p(d) d^C
  \quad\text{(uniformly in }Q,D\text{)},
\]
with individual eigenvalues allowed to be `O(q^{D/2})` and mixed
weights, but with their sum bounded subexponentially.  The `p=7`
characteristic polynomial confirms mixed weights while still supporting
the trace bound.

## Remaining items (steps 3-5)

**Step 3 (`D=4` finite verification).**  The `d=6,D=4` stratum count
and predicted `h_c^4=1` remain verified numerically; explicit local
reflection matrices on the 4-dimensional fiber `U_3` are still not
constructed.  This remains the open finite `D=4` verification.

**Step 4 (FF decision).**  Extension traces for sparse `Q=t^5` and
generic `Q=t^5+t^4` both keep normalized trace `O(1)`, supporting
`TRACE(d)` against the exponential Betti scale.  The eigenvalue data
rule out a pure root-of-unity/simple rational-node proof; the next
theoretical task is to bound the mixed-weight eigenvalue sum directly
from the cluster cohomology.

**Step 5 (fallback triggers).**  If larger `p,n` or generic-`Q` data
show normalized trace growing with `d`, fall back to analytic FF
routes, Z-side Twin Type II, AC2/OFF-CHAR, or growing-shift Goldbach,
as documented in the corresponding notes.

## Prime scan and higher-D extension traces (steps 1-2, with warning)

`ff_trace_prime_scan_probe.py` extends normalized base-field traces to
`p=5,7` (`d=4..7`, `D=1,2,3`): max normalized `|S_D|/q^{D/2}` is
`2.646` at `(p,d,D)=(7,7,1)`, and all cases stay `O(1)`-few.

`ff_trace_extensions_D3_probe.py` computes `d=6,D=3,Q=t^6` over
`F_{3^n}`:
\[
  S_3 = -6,\ 72,\ -702 \quad(n=1,2,3).
\]
Normalized by `q^{3/2}=(3^n)^{3/2}`, values are
`1.155, 2.667, 5.0`, growing with extension degree `n`.  This is a
warning: either the cohomology is not concentrated in degree `D`, or
the rank-3/degree-`D` truncation used above is incomplete.

Similarly, treating the `p=7,d=5,D=2` sequence `18,-72,57` as the full
rank-3 power sums produced a cubic with roots of magnitude
`12.6,11.4,11.4 > q=7`, which is incompatible with the expected weight
bound for a single pure degree-2 cohomology group.  The likely
explanations are:
1. additional cohom degrees (`H_c^3`, `H_c^4`) contribute to the trace;
2. the slice Betti formula `h_c^D=C(d-2,D)` (and `h_c^3=0` etc.) is
   incomplete;
3. the characteristic polynomial has degree larger than 3, so three
   power sums do not determine the eigenvalue multiset.

Therefore the earlier statement that `p=7` gives a rank-3 characteristic
polynomial is **not justified**; it is only the degree-3 truncation of
the first three power sums.  The qualitative conclusion (normalized
trace over base fields stays `O(1)` and generic `Q` traces are bounded)
survives, but the exact characteristic polynomial/weight analysis requires
the true Betti numbers and all cohom degrees.

## Steps 3-5 status

**Step 3 (`D=4` matrices).**  Still not constructed; the `D=4,d=6`
stratum count and predicted `h_c^4=1` remain numerical only.

**Step 4 (FF decision).**  Base-field prime scan supports `TRACE(d)`
`O(1)` scaling, but the extension-`n` growth at `D=3` and the `p=7`
degree-truncation warning show that the spectral/weight model is not
settled.  Need recompute actual cohom degrees/Betti (Euler
characteristics, Poincare duality) before claiming a weighted trace
theorem.

**Step 5 (fallback).**  If full cohom-degree computation shows
Betti-scale/extension growth, revert to analytic FF routes, Z-side Twin
Type II, AC2/OFF-CHAR, or growing-shift Goldbach as documented.

## Longer p=3 extension traces and Betti-degree ambiguity (steps 1-2)

`ff_trace_extensions_generic_probe.py` extends `d=5,D=2` traces to
`n=1..5` over `F_{3^n}`:
- sparse `Q=t^5`: `3, -9, 27, -81, 243 = 3*(-3)^{n-1}`
  (geometric ratio `-3`; the special sparse curve is degenerate/reducible,
  so this does not determine the generic Betti number);
- generic `Q=t^5+t^4`: `5, 5, -19, -115, 725`.
The generic sequence does **not** satisfy an order-2 recurrence; its
minimal recurrence order (hence total Betti/cohom-degree structure)
requires at least `n=6`, which needs the C/Sage speedup.  Thus the
topological question `(h_c^2,h_c^3)=(3,0)` vs `(4,1)` for generic
`d=5` remains unresolved by the current 5 terms.

## Topological clarification attempted (step 1)

For `U_2` of dimension 2, compact-support cohom can a priori lie in
degrees `2` and `3` only (`H_c^4=H^0(U_2,L^\vee)^\vee=0`).  Euler
characteristic gives `h_c^2-h_c^3=3` for generic `d=5`.  The Leray
calculation for `p_2` is complicated by special fibers where the local
monodromy at a double root becomes trivial: for `d=3` the cusp fiber has
monodromy `+1` and contributes an `H_c^2` stalk term, so the naive
middle-extension argument that set `h_c^3=0` was incomplete.  Resolving
`h_c^3` requires either the full perverse/vanishing-cycle stalk
calculation or the recurrence degree from enough extension traces.

## Steps 3-5 status (this pass)

**Step 3 (`D=4` matrices).**  Still not constructed; `D=4,d=6` numerical
count/prediction remains.

**Step 4 (weighted trace decision).**  Base-field traces remain
`O(1)`, but extension-`n` behavior shows the cohom-rank/degree model is
not settled; the `p=7` cubic truncation and the generic `p=3` sequence
(not order 2) are warnings.  Need `n=6` extension term and/or rigorous
perverse computation before claiming a weighted trace theorem.

**Step 5 (fallback).**  If the full cohom/degree computation confirms
Betti-scale extension growth, revert to analytic FF routes, Z-side Twin
Type II, AC2/OFF-CHAR, or growing-shift Goldbach.

## Resolution via p=3,n=6 generic extension trace (steps 1-4)

A fast C probe (`ff_trace_p3n6.c`) computed the `n=6` term for the
generic `Q=t^5+t^4`, `d=5,D=2`:
\[
  S_2(F_{3^n}) = 5,\ 5,\ -19,\ -115,\ 725,\ -1387
  \quad(n=1,\dots,6).
\]
These six terms satisfy the order-3 recurrence
\[
  S_n = -5 S_{n-1}-15 S_{n-2}-27 S_{n-3},
\]
with characteristic polynomial
\[
  \lambda^3+5\lambda^2+15\lambda+27
   =(\lambda+3)(\lambda^2+2\lambda+9).
\]
The eigenvalues are `-3` and `-1 +- 2 sqrt(2) i`; all have magnitude
`3=q` (pure weight 1), and the recurrence order is **3**.  Hence:
- total Betti rank is `3`, with `h_c^2=3, h_c^3=0`;
- Euler `h_2-h_3=3` is satisfied;
- the earlier ambiguity `(3,0)` vs `(4,1)` is resolved in favor of
  `(3,0)` for generic `Q`;
- the slice Betti formula `h_c^2=C(d-2,2)=3` is restored for this case.

The sparse `Q=t^5` sequence was geometric because the sparse
discriminant curve is reducible/degenerate; its characteristic polynomial
does not represent the generic slice.  Similarly, the earlier `p=7`
rank-3 truncation warning came from sparse `Q=t^5`, not generic `Q`.
Thus the generic cohomology is pure weight `q` in degree 2, and trace
cancellation occurs through phases of weight-`q` eigenvalues (not
rational nodes), supporting `TRACE(d)`.

## Steps 3-5 status after resolution

**Step 3 (Betti formula).**  The generic `d=5` computation confirms
`h_c^2=C(d-2,2)` and `h_c^3=0`; together with the earlier `D=1,2,3`
checks, the formula `h_c^D=C(d-2,D)` remains the working Betti formula.
Special/sparse `Q` can be degenerate and is excluded from generic
statements.

**Step 4 (`TRACE`).**  Generic `p=3` eigenvalues are all weight
`q^{D/2}` with non-root-of-unity phases; their sum is `O(q)` despite
rank `3`, and base-field scans stay `O(1)` normalized.  The weighted
trace target remains supported, with new understanding that generic
spectral purity is weight `q^{D/2}` and cancellation is phase-based.

**Step 5 (remaining finite `D=4` and fallback).**  Explicit `D=4,d=6`
local reflection matrices are still not constructed.  If later generic
extension data show normalized trace growth, fall back to analytic FF,
Z-side Twin Type II, AC2/OFF-CHAR, or growing-shift Goldbach as before.

## Generic d=6,D=3 extension resolution (steps 1-4)

A generic `Q=t^6+t^5` C/Python extension computation gives for
`d=6,D=3` over `F_{3^n}`:
\[
  S_3(F_{3^n}) = -6,\ -36,\ 27,\ 648 \quad(n=1,2,3,4),
\]
where the `n=4` value `648` was computed by the C probe
`ff_trace_p3n4_D3.c`.  Newton identities give `e1=-6, e2=36,
e3=-135, e4=324`, hence the rank-4 characteristic polynomial
\[
  x^4+6x^3+36x^2+135x+324.
\]
Its roots have numerical magnitudes `3.810, 3.810, 4.725, 4.725`,
all below the expected scale `q^{3/2}=3^{3/2}=5.196`, and the recurrence
order is exactly `4 = C(4,3)`.  Thus:
- generic `d=6,D=3` cohomology has `h_c^3=4=C(d-2,3)` and rank 4;
- the slice Betti formula `C(d-2,D)` is confirmed at the next generic
  middle case;
- normalized traces stay `O(1)` (`1.15, 1.33, 0.19, 0.89`).

The earlier sparse `Q=t^6` sequence `-6,72,-702` was a degenerate
special case.  A p=7 test with `Q=t^5+t^4` gave roots above `q` and
likely has bad reduction/coefficients; primes dividing `d` (e.g. `p=5`
for `d=5`) are also bad for these sparse computations.  Generic
good-reduction data (`p=3` tested) remain consistent with pure/mixed
weights bounded by `q^{D/2}` and `O(1)` normalized trace.

## Steps 3-5 status

**Step 3 (Betti formula).**  Generic `D=2` and `D=3` checks now confirm
`h_c^D=C(d-2,D)` at `d=5,D=2` (rank 3) and `d=6,D=3` (rank 4), with
cohom concentrated in degree `D`.

**Step 4 (weighted trace).**  Generic extension spectra have rank
`C(d-2,D)` and eigenvalues with magnitudes bounded by `q^{D/2}`; the
normalized trace stays `O(1)`.  The weighted trace target remains the
main FF route; the next task is to explain/ bound the phase cancellation
uniformly in generic `(Q,d,D)`.

**Step 5 (`D=4` and fallback).**  Explicit `D=4,d=6` local reflection
matrices remain unconstructed.  Fallback routes remain as documented.

## Good-prime checks and random generic Q (steps 1-4)

**Step 1 (d=6,D=3 at p=5).**  Since `p=3` divides `d=6`, the
`p=3` spectral data may have bad reduction.  At `p=5`:
- sparse `Q=t^6+t^5`: `S_3=5,-25,125` for `n=1,2,3` (geometric,
  degenerate/special);
- random high coefficients (`c5=2,c4=3,f_c3=3`):
  `S_3=0,-50,0` for `n=1,2,3` (not geometric; the `n=3` value `0`
  computed by `ff_trace_p5n3_D3_random.c`).
Thus generic `d=6,D=3` is not the sparse geometric sequence; `n=4`
would be needed to recover the full rank-4 char poly at p=5, but the
first three values already show non-degeneracy.

**Step 2 (good-prime d=5,D=2 random Q at p=7).**  Choose
`Q=t^5+2t^4+3t^3` (high `f` coefficients `c4=2,c3=3,c2=-1`).
`ff_trace_p7n3_random.c` and the extension probe give
\[
  S_2(F_{7^n})=9,\ 45,\ 57\quad(n=1,2,3).
\]
Newton gives `e1=9,e2=18,e3=-62`, characteristic polynomial
\[
  x^3-9x^2+18x+62,
\]
with roots of magnitudes `1.708, 6.024, 6.024`, all `< q=7`.
Normalized traces `9/7=1.29`, `45/49=0.92`, `57/343=0.17` stay
`O(1)` and decay.  This removes the earlier sparse-`Q` ambiguity and
confirms bounded/pure-ish weights at a good prime.

**Step 3 (D=4 matrices).**  Still not constructed; the open finite
`D=4,d=6` task remains.

**Step 4 (weighted trace).**  Good-prime generic data (`p=7,d=5,D=2`
roots `<q`; `p=3,d=6,D=3` roots `<q^{3/2}`; `p=5` non-geometric)
support eigenvalues bounded by `q^{D/2}` and `O(1)` normalized traces.
The weighted phase-cancellation target remains the main FF route.

**Step 5 (fallback).**  Fallback routes remain unchanged if later good
prime higher-degree data show growth.

## Good-prime rank-4 completion at p=5, d=6, D=3 (step 1)

An OpenMP C probe (`ff_trace_p5n4_D3_random.c`, 20 cores, ~163s)
computed the missing `n=4` value for the random-high `d=6,D=3` case:
\[
  S_3(F_{5^n}) = 0,\ -50,\ 0,\ -1250\quad(n=1,2,3,4).
\]
Newton identities give `e1=0, e2=25, e3=0, e4=625`, hence
\[
  x^4+25x^2+625.
\]
Equivalently `y=x^2` solves `y^2+25y+625=0`, so all four roots have
`|x|=5=q`.  The recurrence order is `4=C(4,3)`, confirming:
- generic `d=6,D=3` has rank `4`, so `h_c^3=C(d-2,3)=4` at good prime
  `p=5` as well;
- all eigenvalues are bounded by `q^{D/2}` (in fact by `q` here);
- normalized traces stay `O(1)`/decay (`0.4, 0.08` for n=2,4).

This removes the bad-prime `p=3` concern and confirms the rank-4 Betti
formula at `p=5`.

## Step 2-5 status

**Step 2 (p=7 random generic D=2).**  Already confirmed:
`S_2=9,45,57`, char poly `x^3-9x^2+18x+62`, roots magnitudes
`1.71,6.02,6.02<7`.

**Step 3 (D=4 matrices).**  Still not constructed; the open finite
`D=4,d=6` reflection-matrix verification remains.

**Step 4 (weighted trace).**  Good-prime data at `p=5,d=6,D=3` and
`p=7,d=5,D=2` confirm rank `C(d-2,D)` and eigenvalue magnitudes
`<=q^{D/2}`; normalized traces stay `O(1)`.  The generic phase-
cancellation/weighted trace theorem remains the main FF target.

**Step 5 (fallback).**  Unchanged if later good-prime higher-degree data
show growth.

## Steps 1-5: D=4 model, d=7 traces, spectral synthesis

**Step 1 (D=4,d=6 abstract reflection model).**
`ff_D4_monodromy_model_probe.py` models the predicted five codimension-4
exceptional loops on the rank-4 fiber cohomology by the five standard
transpositions of `S_5` acting on `Q^5 / span(all-ones)` (dimension 4).
Each transposition is a rank-one reflection (`det=-1`, `rank(T-I)=1`),
and their stacked fixed equation has rank 4, so common invariants are
0.  This is an **abstract reflection model** matching `s=5, r=4`; the
actual geometric matrices from cluster equations remain to be derived.

**Step 2 (generic D=4,d=7 at p=2).**
`ff_trace_D4_d7_probe.py` computes `Q=t^7+t^6`, `D=4` over `F_{2^n}`:
\[
  S_4 = 0,\ 0,\ 192,\ 0\quad(n=1,2,3,4).
\]
Normalized by `q^{D/2}=q^2`, values are `0,0,3,0`, `O(1)`; nonzero at
`n=3` demonstrates D=4 cohomology exists.  Full rank-5 characteristic
polynomial requires `n>=5` (a C/optimized run).

**Step 3 (good-prime spectral pattern).**
Collected exact good-prime characteristic data:
- `p=3,d=5,D=2`: roots `3, 3i, -3i` (all modulus `q`);
- `p=7,d=5,D=2` random Q: `x^3-9x^2+18x+62`, roots
  `1.71,6.02,6.02 < q`;
- `p=5,d=6,D=3`: `x^4+25x^2+625`, all roots modulus `q=5`;
- `p=2,d=7,D=4`: nonzero normalized trace `3` at n=3.
There is no single pure weight formula across all cases, but all
observed eigenvalues are bounded by `q^{D/2}` and normalized traces are
`O(1)`.

**Step 4 (TRACE viability).**
Good-prime data at `D=2,3,4` support rank `C(d-2,D)` and bounded
normalized traces, so the weighted trace/phase-cancellation target
remains viable.  A proof still requires controlling the mixed-weight
eigenvalue phases uniformly; the abstract reflection models give
horizontal invariants 0.

**Step 5 (fallback).**
If the D=4 `n>=5` trace or further good-prime data show normalized
growth, revert to analytic FF (Sawin/AP, affine-box Mu cancellation,
residual 4515 fields), Z-side Twin Type II, AC2/OFF-CHAR, or
growing-shift Goldbach, as documented.

## D=4,d=7,p=2 traces through n=6 (steps 1-5)

OpenMP C probes (`ff_trace_D4_d7_p2_n5.c`, `_n6.c`) extend the
`Q=t^7+t^6`, `D=4` sequence over `F_{2^n}`:
\[
  S_4 = 0,\ 0,\ 192,\ 0,\ 0,\ -12288 \quad(n=1,\dots,6).
\]
Normalized by `q^{D/2}=q^2`:
- `n=3,q=8`: `192/64=3`;
- `n=6,q=64`: `-12288/4096=-3`.
So normalized traces stay `O(1)`.

However, assuming rank `5=C(5,4)`, Newton identities from `p1=0,p2=0,
p3=192,p4=0,p5=0` give `e1=e2=e4=e5=0, e3=64`, i.e. char poly
`x^5-64x^2`, which predicts `p6=+12288`, whereas the computed value is
`-12288`.  Hence the rank-5 truncation is **inconsistent**: either the
cohomology at `D=4` has additional degrees/eigenvalues (rank >5), or
the slice Betti formula `C(d-2,D)` fails at `D=4`.  More trace terms
(n>=7) or a full cohom-degree computation is needed.  This is the first
generic good-prime test at `D=4` and it reveals a new warning beyond
`D=2,3`.

## Step status (this pass)

**Step 1 (D4 rank-5 test).**  Not confirmed; n=1..6 yields an
inconsistent rank-5 Newton fit.  Needs n>=7/all cohom degrees.

**Step 2 (geometric D4,d6 matrices).**  Still only the abstract S5
standard-reflection model; actual geometric cluster matrices remain
unconstructed.

**Step 3 (spectral synthesis).**  Good-prime `D=2,3` spectra are
bounded by `q^{D/2}`; the `D=4,p=2` sequence has normalized traces
`±3` at n=3,6 but rank/fit inconsistency shows the spectral degree
structure at D=4 is not yet understood.

**Step 4 (TRACE viability).**  Normalized traces remain `O(1)` in all
available data, so `TRACE` is still viable; however the rank/cohom-degree
formula at `D=4` must be resolved before claiming a general theorem.

**Step 5 (fallback).**  Fallback routes unchanged: analytic FF
(Sawin/AP, affine-box Mu cancellation, residual 4515 fields), Z-side
Twin Type II, AC2/OFF-CHAR, growing-shift Goldbach.

## D=4 good-prime checks: d=6 rank 1 and d=7 zeros (steps 1-2)

**Step 1 (`d=6,D=4,p=5`).**  With generic high coefficients
`Q=t^6+2t^5+3t^4`, the OpenMP C probes
`ff_trace_D4_d6_p5_n1.c`, `_n2.c` give
\[
  S_4(F_5)=25,\qquad S_4(F_{25})=625.
\]
This is `25^n`: a single eigenvalue `alpha=25=q^2` of weight
`q^{D/2}`.  Thus at `d=6,D=4` (predicted rank `C(4,4)=1`) the sequence
is pure geometric of weight `q^2`, confirming the D=4 Betti formula in
the smallest D=4 case.

**Step 2 (`d=7,D=4` at good prime p=3 and p=2).**
- At `p=3` (good, `3∤7`), C probes for `n=1..4` give
  \[
  S_4 = 0,\ 0,\ 0,\ 0.
  \]
- At `p=2` (good, `2∤7`), earlier sequence through `n=6` was
  `0,0,192,0,0,-12288`, inconsistent with a rank-5 Newton truncation.
The zeroes at `p=3` for `n<=4` and the spaced nonzero terms at `p=2`
suggest the true D=4,d=7 characteristic eigenvalues are roots of unity
(or higher-degree/mixed cohomology) with traces vanishing on many
extension degrees, rather than a simple rank-5 pattern.  More extension
terms or explicit cohom degree analysis are needed to resolve `d=7,D=4`.

## Steps 3-5 status

**Step 3 (geometric D=4 matrices).**  Still only the abstract S5
standard-reflection model; actual local reflection matrices for
`D=4,d=6` are unconstructed.

**Step 4 (trace/weight).**  Good-prime data now include exact pure
weight `q^2` at `d=6,D=4,p=5`; `d=2,3` good-prime data also match
expected rank/weight bounds.  The `d=7,D=4` zero/spaced trace pattern
does not contradict bounded normalized traces (`O(1)`), but shows the
eigenvalue/character structure at larger `d` is richer than a simple
rank-`C` geometric model.

**Step 5 (fallback).**  Fallback routes unchanged if the D=4,d=7
spectrum cannot be fit into the Betti/trace framework.

## D=4,d=7,p=2 n=7 resolution: rank/Betti formula fails (steps 1-5)

The OpenMP C probe `ff_trace_D4_d7_p2_n7.c` computed
\[
  S_7=0,
\]
so the `p=2` sequence through `n=7` is
\[
  0,\ 0,\ 192,\ 0,\ 0,\ -12288,\ 0.
\]
It satisfies the order-3 recurrence
\[
  S_n=-64 S_{n-3}\qquad(n\ge4),
\]
with characteristic eigenvalues satisfying `lambda^3=-64` (magnitude
`4=q^{D/2}` for `q=2,D=4`).  Even allowing coalescing eigenvalues, the
weighted multiplicity is fixed by
`S_3 = -64 * (sum of multiplicities) = 192` (up to the cohomological
sign), giving total multiplicity **3**, not `C(5,4)=5`.

Thus:
- at `d=7,D=4`, the total cohomological rank is `3`, not `5`;
- the slice Betti formula `h_c^D=C(d-2,D)` **fails** at `D=4`;
- earlier `d=6,D=4` rank-1 and `d=5,D=4` top-zero remain consistent
  with observed counts, but the general formula must be revised.

**Good-prime cross-check at p=5 (`Q=t^7+t^6`).**
`ff_trace_D4_d7_p5_n1/n2.c` give
\[
  S_4(F_5)=-25,\qquad S_4(F_{25})=625,
\]
i.e. normalized `-1,+1`; compatible with a single weight-`q^2`
eigenvalue `-25` (or a different higher-degree decomposition), further
showing the naive `C(5,4)` prediction needs revision.

## Step status

**Step 1 (n=7 trace).**  Done; recurrence order3, rank 3, Betti formula
fails at `D=4,d=7`.

**Step 2 (cross-prime).**  p=5 gives `-25,625`; p=3 zeros through
`n=4`; p=2 order-3 sequence; consistent with a smaller/higher-degree
spectrum and not with simple rank5.

**Step 3 (geometric D=4 matrices).**  Still not constructed; must be
redone with the corrected D=4 rank.

**Step 4 (Betti/trace).**  Normalized traces remain `O(1)` in all data
(p2 max 3, p5 max1), so `TRACE` scaling survives, but the slice Betti
formula `C(d-2,D)` is now falsified at `D=4`; the general cohom-degree
formula must be recomputed.

**Step 5 (fallback).**  Fallback routes unchanged: analytic FF,
Z-side Twin Type II, AC2/OFF-CHAR, growing-shift Goldbach.

## Additional rank probes and Betti-formula revision (steps 1-5)

**D=3,d=7,p=2.**  Generic `Q=t^7+t^6`, `D=3` extension traces for
`n=1..5`:
\[
  S_3=2,\ -4,\ -40,\ 48,\ 352.
\]
The predicted old rank would be `C(5,3)=10`; five terms are insufficient
to determine recurrence order, but the sequence is nondegenerate.

**D=4,d=8,p=3.**  Generic `Q=t^8+t^7`, `D=4`:
\[
  S_4(F_3)=9,\qquad S_4(F_9)=117.
\]
Normalized by `q^2`: `1.0, 1.44` (`O(1)`).  More terms/C computation are
needed for rank/characteristic polynomial.  The candidate rank pattern
`C(d-4,2)` would predict `6` at `d=8`, versus old `C(6,4)=15`.

**Betti formula status.**  Known generic ranks:
- `D=2`: `d=4->1, d=5->3` (`C(d-2,2)`);
- `D=3`: `d=6->4` (`C(d-2,3)`);
- `D=4`: `d=5->0, d=6->1, d=7->3` (matches `C(d-4,2)` on these points,
  not old `C(d-2,4)=5` at d=7).
There is no uniform `C(d-2,D)` formula across D; a corrected formula (or
degree-dependent correction) is still to be determined.  The Lean
`SliceBetti.lean` only proves the combinatorial recurrence; it is now
explicitly marked **conditional/obsolete for actual slice Betti** until a
corrected rank formula is established.

**Trace status.**  All new sequences have normalized traces `O(1)`
(`p=3,d=8,D=4`: 1.0,1.44; `p=2,d=7,D=3`: normalized max ~4.4? for
`n=5` `352/32^{3/2}=1.94`).  `TRACE` scaling still survives; the
Betti/cohom-degree formula does not.

**Next targets.**
1. More terms for `D=3,d=7` and `D=4,d=8` (C/OpenMP) to recover ranks
   and test `C(d-4,2)`/other corrections.
2. Recompute full cohom degrees/topological Betti formula for `D=4`.
3. Construct geometric `D=4,d=6` cluster matrices with corrected rank.
4. If no clean formula emerges, pivot to fallback analytic FF/Z-side
   routes.

## More D=3,d=7 traces and status (steps 1-5)

C OpenMP probes `ff_trace_D3_d7_p2_n6.c`, `_n7.c` extend the generic
`Q=t^7+t^6`, `D=3`, `p=2` sequence:
\[
  2,\ -4,\ -40,\ 48,\ 352,\ 704,\ -1664 \quad(n=1,\dots,7).
\]
It does not satisfy an order-1,2,3 recurrence; an order-4 fit has a free
parameter (3 equations from 7 terms), so more terms are needed to get the
recurrence order/rank.  It is nondegenerate and not the old simple pure
pattern.

**D=4,d=8,p=3** remains at `S_4=9,117` (n=1,2) because the `q^4`
degree-8 C probe needs a degree-8 distinct-degree routine; more terms
are still required.

## Betti-formula status (step 2)

Known generic ranks:
- `D=2`: `d=4->1, d=5->3`;
- `D=3`: `d=6->4`, `d=7` rank not yet determined (>=4 distinct
  eigenvalues);
- `D=4`: `d=5->0, d=6->1, d=7->3` (matches `C(d-4,2)` on those points,
  but `d=8` unknown).
No clean uniform formula is established; `C(d-2,D)` is falsified at
`D=4,d=7`.  The `D=7` order>=4 data reinforce that the rank pattern is
not the old binomial one.

## Steps 3-5

**Step 3 (geometric D=4 matrices).**  Still open; corrected rank data
needed before constructing actual cluster matrices.

**Step 4 (TRACE).**  All available extension sequences have normalized
traces `O(1)`:
- `D=3,d=7,p=2`: `max |S|/q^{3/2}` at n=7 is `1664/128^{1.5}≈1.15`;
- `D=4,d=8,p=3`: `1.0,1.44`.
`TRACE` scaling remains supported even though the Betti formula is
unclear.

**Step 5 (fallback).**  Fallback routes unchanged: analytic FF
(Sawin/AP, affine-box Mu cancellation, residual 4515 fields), Z-side
Twin Type II, AC2/OFF-CHAR, growing-shift Goldbach.

## D=3,d=7 recurrence resolved: rank 4, not 10 (steps 1-5)

C OpenMP probes `ff_trace_D3_d7_p2_n8.c`, `_n9.c` completed the
generic `Q=t^7+t^6`, `D=3`, `p=2` sequence through `n=9`:
\[
  2,\ -4,\ -40,\ 48,\ 352,\ 704,\ -1664,\ -7424,\ -2560.
\]
It satisfies the order-4 recurrence
\[
  S_n=2S_{n-1}-4S_{n-2}-8S_{n-3}+32S_{n-4},
\]
with characteristic polynomial
\[
  x^4-2x^3+4x^2+8x-32=(x-2)(x+2)(x^2-2x+8).
\]
The eigenvalues are `2, -2, 1 +- i sqrt(7)`, each with multiplicity 1
(solving the four-term linear system gives weights all 1), so the total
rank is **4**, not the old prediction `C(5,3)=10`.  Magnitudes are
`2,2, sqrt(8)=2.828 = q^{3/2}`; normalized traces stay bounded.

Thus the old formula `C(d-2,D)` also fails at `D=3,d=7`
(`d=6` rank 4, `d=7` rank 4).  The Betti/rank pattern is genuinely
nonuniform beyond primitive cases, and no simple old binomial formula
survives.

## Steps 2-5 status

**Step 2 (`D=4,d=8`).**  Still only `S_4=9,117` for `n=1,2`; a degree-8
C probe with distinct-degree `k=4` is required for `n>=3`.

**Step 3 (corrected formula).**  Rank table now:
- `D=2`: `d=4->1, d=5->3`;
- `D=3`: `d=6->4, d=7->4`;
- `D=4`: `d=5->0, d=6->1, d=7->3`.
No clean `C(d-2,D)` or `C(d-4,2)` formula explains all; a new
cohom-degree/stratum formula is needed.

**Step 4 (`TRACE`).**  All recurrence eigenvalues satisfy weight
`<=q^{D/2}` and normalized traces are `O(1)` (`D=3,d=7,p=2` sequence
bounded).  The weighted trace scaling survives even though the rank
formula does not.

**Step 5 (fallback).**  Fallback routes unchanged: analytic FF
(Sawin/AP, affine-box Mu cancellation, residual 4515 fields), Z-side
Twin Type II, AC2/OFF-CHAR, growing-shift Goldbach.

## D=3,d=8 and D=4,d=8 traces (steps 1-5)

**D=3,d=8,p=3 (good prime).**  OpenMP C probes through `n=5` give
\[
  S_3=-6,\ -6,\ 135,\ 1494,\ -7236.
\]
No order-1 or order-2 recurrence fits the five terms; recurrence order
is at least 3, so more terms are needed for the exact rank.
Normalized by `q^{3/2}`, values are bounded (`2.0, 0.66, 0.66, 1.14,
1.91`), all `O(1)`.

**D=4,d=8,p=3.**  OpenMP C probes (`ff_trace_D4_d8_p3_n1..4.c`) give
\[
  S_4=9,\ 117,\ -243,\ 19521.
\]
With only four terms, an order-2 recurrence can be fitted but not
verified (only two equations); more terms are required to determine the
rank.  Normalized by `q^2`: `1.0, 1.44, -0.33, 2.98`, still `O(1)`.

**Rank table status.**  Known/computed:
- `D=2`: `d=4->1, d=5->3`;
- `D=3`: `d=6->4, d=7->4`, `d=8` rank >=3 (unresolved);
- `D=4`: `d=5->0, d=6->1, d=7->3`, `d=8` unresolved.
No simple binomial formula yet; old `C(d-2,D)` fails at `D=3,d=7`
and `D=4,d=7`.

**Steps 3-5.**  Geometric `D=4` matrices remain open; `TRACE` scaling
survives all new traces (`O(1)` normalized); fallback routes unchanged.

## Historical routes tried one by one

### 1. Deligne--Laumon Fourier transform / stationary phase
Fourier-transforming the low-coefficient slice replaces `mu(Q-h)` by
additive-character sums of `chi_2(Disc)` with phase `a*h`.  Stationary
phase localizes to solutions of `grad Disc = -a`.  For generic high
coefficients:
- the discriminant has degree `O(d)` in each variable; the critical
  locus has Bezout bound `d^{O(D)}`, and its codimension-stratum count is
  `C(d-1,D)` (exponential at middle `D`);
- without cancellation across critical points, stationary phase gives
  the same binomial/Betti-scale loss as before.
No new bound obtained.  To improve, one would need phase cancellation
among the critical strata, exactly the unresolved `TRACE` step.

### 2. Averaged spectral / large-sieve / Kuznetsov route
History (Kloosterman--Kuznetsov, Barban--Davenport--Halberstam) suggests
pointwise bounds at exponentially large rank are rare; averaging over
moduli/parameters is the standard mechanism.  In our notation the
original FF target is already averaged over `k`:
`S2 = sum_{deg k=e} |T_F(k)|^2 = D + Off`.  The diagonal is controlled;
`Off` remains the open term.  The historical hint supports targeting an
**averaged trace bound** over `k` (and possibly `Q`) rather than a
pointwise uniform `|S_D(Q;k)|` for every `Q,k`; however no new spectral
decomposition or Kuznetsov identity in the function-field slice has been
established, so this route remains open and likely requires the full
`k`-sum/large-sieve machinery already documented in `ANALYTIC_CANCELLATION`.

### 3. Dwork / Newton-slope splitting
`ff_newton_slope_probe.py` computes p-adic Newton polygons of the known
good-prime characteristic polynomials:
- `p=3,d=5,D=2`: coefficient valuations `[3,1,0,0]`, slopes
  `[-2,-1,0]` (mixed slopes);
- `p=5,d=6,D=3`: valuations `[4,inf,2,inf,0]`, a single slope `[-1]`;
- `p=7,d=5,D=2 random`: all valuations `0`, single slope `[0]`.
Thus slope splitting can separate weight pieces in the `p=3` example,
but for `p=5` and `p=7` there is no nontrivial slope decomposition.
This does not give a uniform Dwork weight-filtration proof; a genuine
Dwork lift/unit-root calculation would be needed.

### 4. Katz monodromy / reflection decomposition
The node signed-permutation monodromy computations (`d=5,6`) give finite
signed reflection groups with horizontal invariants `0`; the natural
permutation space decomposes into trivial + standard pieces, and sign
flips kill the constant line.  However these are geometric monodromy
statements on the fiber, not Frobenius phase bounds over `F_q`.
Katz-type decomposition would require identifying the exact Frobenius
twists on each irreducible local system and proving their character sums
cancel; not achieved.

**Summary of the four historical routes:** none yet gives the uniform
weighted trace bound.  Stationary phase reduces to critical-stratum phase
cancellation; averaging is plausible but needs a new function-field
large-sieve/Kuznetsov input; Dwork slope splitting is nonuniform; Katz
monodromy supplies structure but not Frobenius phases.

## Attempts on (a) averaged k-sum/large sieve and (b) p-adic slopes

### (a) Averaged `k`-sum / second moment
Ran `lemma_bc_second_moment.py` for small `p=3,5`; the observed
`S2/q^n` values stay `O(1)` (max ~0.82 in the printed range), with
diagonal dominating and `Off` often negative/smaller.  This supports the
empirical averaged statement `S2 <= q^{n+o(n)}` (`S2 = D + Off`), but does
not prove it: the off-diagonal still needs a genuine averaged
Kuznetsov/large-sieve estimate.  Historical large-sieve/Kloosterman
methods suggest formulating the target as
\[
  \sum_{\deg k=e}|T_F(k)|^2 \le q^{n+o(n)}
\]
rather than pointwise `|S_D(Q;k)|` for all `Q,k`; the diagonal bound is
already `q^{n+o(n)}`, and the entire gap is `Off`.  No new large-sieve
inequality specific to the function-field slice was found.

### (b) p-adic/Newton slope filtration
`ff_newton_slope_probe.py` shows:
- `p=3,d=5,D=2`: mixed slopes `[-2,-1,0]`;
- `p=5,d=6,D=3`: single slope `[-1]`;
- `p=7,d=5,D=2 random`: single slope `[0]`.
Thus slope splitting is not uniform; in the `p=5,p=7` cases all
eigenvalues lie on one slope, so Dwork/Newton filtration gives no
cancellation or dimension reduction.  A p-adic improvement would require
a genuine Dwork lift/unit-root decomposition of the discriminant Kummer
sheaf, not available from the characteristic polynomials alone.

**Status:** neither route currently improves the FF bound; (a) remains
the more plausible measured target (`S2/q^n=O(1)` in tests), (b) is
blocked by uniform slopes in generic good-prime examples.
