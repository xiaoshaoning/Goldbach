# Route 1 further: can T2 go beyond bounded L or bounded D?

Route 1 (multiplicative/t-adic character analysis) currently has two
proved boundary-axis theorems:

1. **Bounded conductor `L<=L0` (arbitrary `D`)**:
   \[
     |B_L(R)|\le C(q,L_0)d^{L_0-1}q^{(d-L)/2}.
   \]
2. **Bounded free slice dimension `D<=D0` (arbitrary growing
   `L=d-D+1`)**:
   \[
     |B_L(R)|\le C(q,D_0)d^{O(D_0)}q^{(d-L)/2},
   \]
   from the fixed-dimensional Weil/Deligne bound for the discriminant
   character sum in `D` variables.

The open regime is `L,D` both growing, in particular `L~D~d/2`.

## 1. Quantitative barrier for naive extension

Let `D+L=d+1`.

- **D-variable Weil bound for arbitrary D**:
  \[
    |B_L(R)|\le C(q)\,d^{D}\,q^{D/2}.
  \]
  Since the target is `q^{(D-1)/2}`, the relative loss is
  \[
    d^{D} q^{1/2}.
  \]
  This is only a fixed polynomial `d^C` when `D=O(1)`; as soon as `D->infty`
  it exceeds every fixed `d^C` (and eventually dominates any power of q at
  fixed q).

- **L-conductor bound for arbitrary L**:
  \[
    |B_L(R)|\le C(q,L)\,d^{L-1}q^{d/2}
               =C(q,L)\,d^{L-1}q^{L/2}q^{(D-1)/2}.
  \]
  Relative loss `d^{L-1}q^{L/2}` grows super-polynomially once `L->infty`.

- Since `D+L=d+1`, choosing `D<=D0` covers only the low-`D` tail and
  `L<=L0` covers only the high-`D` tail; every decomposition into a
  bounded-`D` region and a bounded-`L` region leaves a central interval with
  both growing.  The worst loss in the naive bounds at `D~L~d/2` is
  `d^{d/2}` (or `q^{d/4}d^{d/2}`), far beyond any fixed polynomial/log
  saving.

Thus sharper constants or optimizing the two bounds cannot reach the bulk;
one needs genuine cancellation across variables/characters.

## 2. Possible ways to go further

### (a) Uniform slice Betti/vanishing
If the discriminant complement in the fixed-slice `D`-variable family had
uniform Betti bound `B(U_D,L_chi)<=d^C` (independent of D), then the trace
formula would give T2/T1 for all D,L.  Current generic bounds give `O(d^D)`
(Betti estimates are sharp for generic degree-`d` hypersurfaces in `D`
variables); no vanishing is known for this special discriminant slice.
This is the same bottleneck as Route 2 / T3.

### (b) Multivariate large sieve / higher moments over characters
Plancherel gives only the `L²` average over `R in U_L`:
\[
  \frac1{|U_L|}\sum_R |B_L(R)|^2
    =\frac1{|U_L|}\sum_\chi |c_d(\chi)|^2.
\]
To bound the maximum `max_R |B_L(R)|`, one could try a fourth-moment /
large-values bound over characters or residues, e.g.
`sum_R |B_L(R)|^4` or a large sieve for Witt characters.  No such uniform
fixed-`q` growing-`L` theorem is known.  Finite conductor probes show
max/RMS ratios around `1`--`2.4` for tested small boxes (consistent with
random behavior), and top conductor dominates; finite data cannot prove
uniformity.

### (c) Special discriminant geometry / monodromy
The discriminant hypersurface has special `S_d`/configuration-space
structure, but fixing the low `L` coefficients and varying the top `D`
coefficients breaks full `S_d` symmetry.  Representation-stability or exact
Betti computations for the discriminant complement could in principle
reduce the `d^D` prefactor; existing sharp generic hyperplane/discriminant
bounds do not give the required uniformity.  This would be a major new
algebraic-geometry theorem.

### (d) Hybrid average over Q/k in the transfer
T2 is a pointwise bound in `Q,k,R`; perhaps the FF transfer could use only
an average over `k` (or Q), and a large-sieve average could tolerate more.
However the current Lemma BC/dEH transfer uses a maximum/sum over moduli `k`
with Cauchy weights, not a smooth average over Q; converting it to an
average would require a new transfer argument (analogous to the unresolved
averaged AC2 pair-correlation issue).  No concrete reduction yet.

## 3. Finite max-ratio update

`scripts/ff_witt_conductor_probe.py` now also reports
`max_R |B_L(R)| / q^{(d-L)/2}`.  On `p=3, d<=7, L=2,3,4`:
- `L=2`: max ratio `<=1.0` and decreasing with `d`;
- `L=3`: max ratio `1.67`--`2.31`;
- `L=4`: max ratio `2.0`--`2.33`.
On `p=5, d<=4`: `L=2` max ratio `<=1.0`; `L=3` max ratio `2.68`--`4.0`.
No growth trend beyond small constants in these finite boxes, consistent
with T2 but not a proof.

## 4. Verdict

Route 1 can be pushed no further by the existing two proof mechanisms:
they exhaust the boundary axes `L=O(1)` and `D=O(1)` and leave an unavoidable
`d^{min(D,L)}q^{min(D,L)/2}` loss in the central regime.  Going further
requires at least one genuinely new ingredient:
- uniform slice Betti/vanishing;
- uniform fourth-moment/large-sieve bound for Witt characters;
- special discriminant-slice cohomology/compression;
- or an averaged transfer reformulation.
