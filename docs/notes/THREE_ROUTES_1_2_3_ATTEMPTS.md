# Trying the three remaining routes one by one

We attempted the three routes left after the topological gluing obstruction:
(1) multiplicative/t-adic character analysis, (2) discriminant-sheaf
cohomology/Betti bounds, and (3) an arithmetic pairing of squarefree fibers.
All three give exact bookkeeping or sharp diagnostics, but none supplies the
missing uniform compression/uniform bound.

## Route 1: multiplicative / t-adic character analysis

### What is available
- Exact character expansion
  \[
    B_L(R)=\frac1{|U_L|}\sum_{\chi\in U_L^\vee}
      \overline{\chi(R)}\,c_d(\chi),\qquad
    c_d(\chi)=[z^d]\frac1{L(z,\chi)},
  \]
  with `U_L=1+t F_q[t]/t^L`.
- Exact Plancherel and character orthogonality (Lean-verified in
  `FFInventedCohomology.lean`, `FFLocalComplex.lean`).
- Proved bounded-conductor theorem (`WITT_BOUNDED_CONDUCTOR_THEOREM.md`):
  for fixed `L<=L0` (in particular `L<=p`),
  \[
    |B_L(R)|\le C(q,L_0)d^{L_0-1}q^{(d-L)/2}.
  \]

### What fails
- Conductor-stratification probe (`ff_witt_conductor_probe.py`): the
  exact top-conductor residual carries ~`97-100%` of RMS for `L=3`,
  ~`78-91%` for `L=4`; low conductor does not dominate.  Conductor
  truncation cannot reduce the growing-`L` problem.
- Coefficient-space Fourier probe (`ff_coeff_fourier_probe.py`):
  translation `h->h+c` changes Betti rank in `14/27` pairs (`Q=t^4,D=2`,
  `F_3`); additive DFT of the Euler trace has all `9/9` frequencies
  nonzero.  There is no sparse Fourier subcomplex or constant-rank
  parallel transport.
- Per-character Weil bound loses `q^{L/2}d^L` as `L~d/2`; uniformity in
  growing conductor remains open.

**Verdict Route 1:** exact character/Fourier bookkeeping and a restricted
bounded-conductor theorem, but no cross-fiber differential and no growing-L
uniformity.  It cannot currently produce T2 or T3b.

## Route 2: discriminant-sheaf cohomology / Betti bounds

`discriminant_weil_probe.py` checks the Stickelberger identity and compares
actual slice sums `S(Q)=sum_h mu(Q-h)` with the cohomological Betti bounds:
- Stickelberger mismatches: 0 in all tested cases (`p=3,5,7`, `d<=6`,
  `D<=4`).
- Actual ratios `|S|/p^{D/2}` in tested boxes: roughly `0`--`2.24`
  (consistent with square-root cancellation).
- Deligne/Weil Betti bound `(2d)^D q^{D/2}` exceeds actual sums by
  factors growing from `~1e1` to `~1e4` in the probe;
- Gou--Wang--Xu/cohomological bound exceeds by `~1e12`--`1e19`.

The regularized L-polynomial/Frobenius point count for a fixed slice does
not have a uniform Betti rank: the standard bound is `O(d^D)`, exploding at
fixed `q` as `d->infty`.  No known vanishing reduces this to the
`q^{D/2}` target.

**Verdict Route 2:** discriminant cohomology gives the exact trace and a
square-root exponent with nonuniform Betti prefactor; it is mathematically
sound but cannot close T1/T3b at fixed `q` and growing `d`.

## Route 3: arithmetic pairing of squarefree fibers

On the homology level, each squarefree fiber `h` contributes one class
with sign `mu(Q-h)=(-1)^omega(Q-h)`.  Pairing a `+1` class with a `-1`
class by a degree-`-1` map cancels both classes and preserves the Euler
trace `S(Q)`.

`ff_fiber_matching_probe.py` compares:
1. **Arbitrary complete bipartite matching**: pairs `min(#plus,#minus)`,
   leaving exactly `|S(Q)|=|#plus-#minus|` classes (tautological upper
   bound; no arithmetic content).
2. **Natural gcd-graph matching**: connect two fibers if
   `gcd(Q-h,Q-h')` is nonconstant.

Finite results (`F_3[t]`, `Q=t^d`, `d<=5`, `D<=3`):

| Q,D | #sq | #plus | #minus | S | arbitrary | gcd-graph | extra unmatched |
|---|---:|---:|---:|---:|---:|---:|---:|
| t²,1 | 2 | 1 | 1 | 0 | 1 | 0 | 2 |
| t³,2 | 6 | 3 | 3 | 0 | 3 | 0 | 6 |
| t⁴,2 | 5 | 4 | 1 | 3 | 1 | 0 | 2 |
| t⁴,3 | 18 | 9 | 9 | 0 | 9 | 3 | 12 |
| t⁵,3 | 17 | 7 | 10 | −3 | 7 | 4 | 6 |

The gcd graph often has no edges at all in small boxes, and when it has
edges leaves `2`--`12` extra unmatched classes beyond the theoretical
minimum `|S(Q)|`.

**Verdict Route 3:** arbitrary homology pairing is tautological; the
natural arithmetic graph (common divisor) is too sparse and leaves many
extra classes.  A different canonical arithmetic pairing or a
non-topological chain map is still needed.

## Overall conclusion for routes 1-3

- Route 1: multiplicative/t-adic analysis is exact but conductor-uniformity
  and sparse Fourier compression are absent.
- Route 2: discriminant-sheaf cohomology gives the right square-root shape
  but nonuniform Betti prefactors; no known new vanishing.
- Route 3: natural gcd pairing is insufficient; arbitrary pairing is
  tautological.

No route closes T1/T2/T3b in the present state.  The strongest
remaining possibilities are:
- a genuinely new **uniform Artin--Schreier--Witt sheaf/trace bound** in
  growing conductor (T2);
- a new **non-topological spectral/Koszul operator** mixing fibers with
  uniform rank control (T3b);
- a new **arithmetic pairing/involution** giving a much smaller unmatched
  set than the gcd graph.


## Route 1 continued: bounded free dimension D gives growing-L theorem (further limits in `ROUTE1_FURTHER_ANALYSIS.md`)

With `L=d-D+1` and fixed `D<=D0`, the T2 sum is a quadratic-character sum
of the discriminant in `D` free variables (scalar + `D-1` high
coefficients).  The standard Weil/Deligne bound gives
`d^{O(D0)} q^{D/2} = d^{O(D0)} q^{1/2} q^{(D-1)/2}`, so absorbing fixed
`q^{1/2}` yields T2 with polynomial exponent `C=O(D0)` for **arbitrary
growing `L`**.  See `WITT_BOUNDED_CONDUCTOR_THEOREM.md` complement.
Thus T2 is proved on two boundary regimes:
`L` bounded (arbitrary `D`) and `D` bounded (arbitrary `L`); the open bulk
is `L,D` both growing (`L~D~d/2`).

## Route 2 continued: bounded-D discriminant-sheaf regime

The discriminant-sheaf Betti bound `(2d)^D q^{D/2}` is already a fixed
polynomial `d^{D}` bound when `D<=D0`; hence the discriminant-sheaf route
also proves the unweighted T1/UABS bound in the bounded-`D` regime.  It
fails in the bulk because the polynomial exponent `D` grows with `d`.

## Route 3 continued: monomial-translation pairings

Updated `ff_fiber_matching_probe.py` to compare:
- arbitrary complete bipartite matching (leaves exactly `|S(Q)|`, tautology);
- gcd graph matching (extra unmatched `2`--`12`);
- monomial-difference graph (`h'-h` has at most one nonzero coefficient):
  unmatched extra `0` in most small boxes and at most `2` in tested boxes;
- best fixed monomial translation `h->h+c t^i` as an involution: extra
  `0` in several boxes but up to `8` in tested `D=3` boxes.

Finite table (`F_3[t]`, `Q=t^d`, `d<=5`, `D<=3`):

| Q,D | min | gcd extra | monomial-graph extra | best fixed-shift extra |
|---|---:|---:|---:|---:|
| t2,1 | 0 | 2 | 0 | 0 |
| t3,2 | 0 | 6 | 0 | 0 |
| t4,2 | 3 | 2 | 2 | 2 |
| t4,3 | 0 | 12 | 2 | 8 |
| t5,2 | 3 | 2 | 0 | 2 |
| t5,3 | 3 | 6 | 2 | 8 |

Interpretation: monomial translations are much better than gcd edges, but
the **complete** translation graph (pair any `h,h'` differing by an
arbitrary polynomial of degree `<D`) is tautologically complete and leaves
only `|S(Q)|`; a fixed monomial shift is not uniformly optimal (extra up to
8).  No canonical involution/uniform arithmetic pairing with zero extra is
known.
