# Sharper vanishing, Frobenius-weight cancellation, and Morse stratification

We attempt the three remaining ways to go beyond Artin vanishing:

## 1. Sharper perverse-sheaf vanishing for the discriminant/Kummer sheaf

### What already follows from Artin vanishing
On the affine slice `U_D` (dimension D) with lisse rank-one sheaf
`L_chi` (quadratic discriminant character), Artin vanishing gives
`H_c^i(U_D,L_chi)=0` for `i<D`, equivalently `H^j(U_D,L_chi)=0` for
`j>D`.  This leaves only `D+1` degrees `i=D,...,2D`.

### New observation: a subexponential Betti bound is enough
The full FF transfer does not require `d^C` Betti; any subexponential
bound in `d` suffices.  If
\[
  B(U_D,L_\chi):=\sum_i\dim H_c^i(U_D,L_\chi)
   \le \exp(o(d))
\]
uniformly in `D`, then Deligne's trace formula gives
\[
  |S_D|\le B(U_D,L_\chi)\,q^{D/2}
       \le q^{D/2+o(d)}.
\]
Summing over slices `D<d` and moduli `k` (degree `e<=theta'n`) still gives
a genuine power saving `q^{n-e/2+o(d)}` compared with `q^n` (for fixed
`theta'>0`, `e/2 >> o(d)`), enough for the FF boundary/dEH estimate.
Thus targeting `exp(O(sqrt d))` (the partition-number scale) is sufficient,
not polynomial Betti.

### Stratification by root multiplicity partitions
The discriminant stratification is indexed by partitions
`lambda=(lambda_1,...,lambda_k) of d`, representing root multiplicities;
there are `p(d)~exp(pi sqrt(2d/3)) = exp(o(d))` types.  On each stratum,
the roots split into `k` distinct clusters; the local monodromy of
`L_chi` at smooth strata is `-1` and vanishes on invariants.  A possible
inductive theorem would bound the cohomology of `j_! L[D]` by a sum over
partition strata, each contributing at most `poly(d)` classes times a
configuration-space cohomology of `k` distinct roots.
However:
- the cohomology of the stratum itself (configuration space of `k`
  distinct roots, with multiplicity-label local systems) can grow with
  `k`; no uniform `poly(d)` bound is known;
- the discriminant divisor is not a simple normal-crossing divisor at
  singular strata (higher multiplicities), so the local monodromy
  calculation is not just a product of `-1` signs;
- clean extension/Artin vanishing does not automatically kill
  middle/top degrees `D,...,2D` even if the smooth boundary has
  nontrivial monodromy.

**New target (V_subexp):**
\[
  B(U_D,L_\chi) \le C(q)\,p(d)\,d^C
  \quad\text{(uniform in D)},
\]
which would be enough for T2/T1 via Deligne.  Open.

## 2. Frobenius-weight cancellation across i=D,...,2D

Poincare duality with `L_chi^∨=L_chi` gives a pairing between
`H_c^i(U_D,L_chi)` and `H^{2D-i}(U_D,L_chi)` with a Tate twist `(-D)`:
\[
  H_c^i(U_D,L_\chi)
   \cong H^{2D-i}(U_D,L_\chi)^\vee(-D).
\]
By Deligne purity, `H_c^i` has weights `<=i` (and `H^j` weights `>=j`);
for `i>D` the corresponding trace terms carry larger Frobenius weights
`q^{i/2}` and cannot be bounded by the target `q^{D/2}` without actual
cancellation.

What duality does:
- pairs degrees `i` and `2D-i`, which have the same sign `(-1)^i` in
  the alternating sum (since `2D` even);
- relates Frobenius eigenvalues by `alpha -> q^D/alpha`, not by `-alpha`,
  so no automatic cancellation of traces;
- the discriminant double-cover involution splits cohomology into
  `+/-` eigenspaces; `L_chi` is the anti-invariant part, and the trace
  difference of the two eigenspaces is the original `S_D`, not zero.

No degree-pairing or deck-involution identity forces the alternating sum
to be `<<q^{D/2}`.  Finite data remain consistent with cancellation, but
a proof would require either vanishing of high-weight cohomology or a new
Frobenius-trace estimate on the middle/top degrees.  **Open.**

## 3. Coordinate-slice Morse/Lefschetz theorem

Attempt: use a Morse/Lefschetz stratification of the discriminant
complement to show a cell model with at most `poly(d)` (or at least
`exp(o(d))`) critical cells.

Findings:
- for the full coefficient space, the complement is the classifying
  space of the braid group `B_d`; the Fox--Neuwirth cell decomposition
  has cells indexed by permutations/compositions whose number is not
  polynomial in `d`;
- the fixed-low-coefficient slice is cut by coordinate hyperplanes, not
  generic linear hyperplanes, so standard affine Lefschetz hyperplane
  theorems do not apply;
- the multiplicity-partition stratification gives only
  `p(d)=exp(o(d))` stratum types, a natural candidate for an
  `exp(o(d))` cell count, but the cohomology/Morse complex inside each
  stratum (configuration space of distinct roots with multiplicity
  local systems) is not bounded polynomially;
- no explicit critical-point count or Morse matching reducing the
  `d^D` Betti prefactor to `poly(d)` or `exp(o(d))` is known.

**Possible formulation (Morse-subexp conjecture):** there is a
stratified Morse function on the coordinate slice with at most
`C(q) p(d) d^C` critical points/complexes of vanishing cycles; this
would imply `V_subexp` and hence T2/T1.  No proof yet.

## 4. Verdict

- **Sharper perverse vanishing:** Artin vanishing (`i<D`) is proved,
  but no further vanishing is known.  We isolated a weaker target
  `B(U_D,L_chi)<=exp(o(d))` (partition-number scale), which would already
  suffice for the FF transfer; this is the most promising weakened
  Betti target.
- **Frobenius-weight cancellation:** Poincare duality pairs complementary
  degrees with the same sign and reciprocal weights `q^D/alpha`; the
  double-cover involution splits but does not cancel the trace.  No new
  cancellation mechanism.
- **Coordinate-slice Morse/Lefschetz:** multiplicity-partition
  stratification has only `exp(o(d))` types, but the stratum cohomology
  and non-normal-crossing monodromy are uncontrolled; no cell bound.
