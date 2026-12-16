# Further attempts: uniform fourth-moment/large-values and uniform slice Betti

## 1. Uniform fourth-moment / large-values over U_L

### Exact algebra
With `B(R)=|U_L|^{-1} sum_chi \bar chi(R) c_d(chi)` and
`M_4 = sum_{R in U_L} |B(R)|^4`, Fourier expansion gives
\[
 M_4 = \frac{1}{|U_L|^3}
   \sum_{\chi_1\chi_2=\chi_3\chi_4} c_d(\chi_1)c_d(\chi_2)
      \overline{c_d(\chi_3)c_d(\chi_4)}
\]
(up to the standard group-Fourier normalization), i.e. a four-character
correlation of reciprocal L-coefficients.  Equivalently in residue space
it is an additive energy of the Mobius residue sums `a_d(r)` modulo
`t^L`.  Both are four-point Mobius correlations; no known growing-`L`
bound applies.

### Finite probe
`ff_witt_fourth_probe.py` now also reports tail counts
`#{R: |B(R)| > v q^{(d-L)/2}}` for `v=1,1.5,2,2.5`.

- `p=3`, `d<=7`:
  - `L=2`: max/rms `1.225`, kurtosis `1.50`, all tails zero.
  - `L=3,4`: max/rms `1.56-2.25`, kurtosis `1.73-3.31` (near
    Gaussian 3); only `0-19` points above `v=1` out of `|U)=3^{L-1}`,
    and at most `5` above `v=2`.
- `p=5`, `d<=4`:
  - `L=2`: max/rms `1.118`, kurtosis `1.25`, all tails zero.
  - `L=3`: max/rms `1.46-2.18`; at `d=3` five points above `v=2.5`
    out of 25, at `d=4` none above `v=2`.

Interpretation: consistent with flat/random `L^4` behavior and no heavy
peaks.  But a fourth-moment bound alone cannot yield `L^infinity` without
a maximal/high-moment argument: `max^4 <= sum |B|^4` would require M4
below the average scale, which is false.  One needs all moments or a
large-values theorem controlling exceptional R separately.  Open.

## 2. Uniform slice Betti vanishing

Let `U_D` be the fixed-low-coefficient slice of the discriminant
complement and `L_chi` the rank-one quadratic/Kummer sheaf.  The desired
bound is
\[
  B(U_D,L_\chi):=\sum_i \dim H_c^i(U_D,L_\chi)
    \le d^C \quad\text{uniformly in }D.
\]

### Structural analysis
- The full coefficient space of monic degree-`d` polynomials has
  discriminant complement homotopy equivalent to the unordered
  configuration space `Conf_d(C)` (braid group `B_d`); its cohomology
  (and the `S_d`-sign local system cohomology) is not known to be
  bounded independently of `d`.
- Fixing `L` low coefficients (or equivalently `D` free high
  coefficients) cuts this space by `d-D` coordinate hyperplanes, not
  generic hyperplanes.  Affine Lefschetz for complements requires generic
  hyperplanes; coordinate slices can have larger/special Betti behavior.
- Generic hypersurface/discriminant Betti bounds are `O(d^D)` (sharp for
  generic degree-`d` hypersurfaces in `D` variables); no vanishing range
  reaches `d^C`.
- The local system has rank one (`Z/2` monodromy); no nonabelian
  representation stability on the fixed slice is available to compress
  the cohomology.

### What would prove it
A new theorem giving either:
1. a Morse/Lefschetz stratification of the discriminant complement on
   the coordinate slice with at most `poly(d)` critical cells;
2. uniform vanishing of most `H_c^i(U_D,L_chi)` (Deligne/Katz-type
   vanishing beyond a small range), independent of `D`;
3. an arithmetic cancellation mechanism showing the alternating Euler
   trace is bounded despite large Betti numbers (even weaker than Betti
   vanishing, enough for T1/T2).

None is currently proved; finite sums remain consistent with square-root
behavior but cannot bound Betti numbers.

## Verdict

- Fourth-moment finite data look Gaussian/flat; the obstruction is lack
  of a four-point Mobius bound and a maximal inequality.
- Uniform slice Betti vanishing is a major new algebraic-geometry
  theorem; known generic bounds and coordinate-slice topology do not
  provide it.
- Both remain genuine open targets; the next realistic step is either a
  restricted-range theorem (e.g. bounded `D`/`L`, already proved) or a
  new high-moment/large-values bound with explicit exceptional sets.

## 3. Morse/Lefschetz stratification attempts

### What can be said
- The full discriminant complement of monic degree-`d` polynomials is the
  classifying space of the braid group `B_d` (unordered configuration
  space `Conf_d(C)`).  The sign/Kummer local system corresponds to the
  sign representation of `S_d`/braid parity.
- The fixed-low-coefficient slice is cut by `d-D` coordinate hyperplanes,
  not generic linear hyperplanes.  Generic affine Lefschetz for
  complements does not apply to coordinate slices; no uniform cell
  decomposition with `poly(d)` critical cells is known.
- Fox--Neuwirth cell decompositions of configuration spaces have cell
  counts growing with `d` (permutation/composition data), not
  polynomial; restricting to sign-isotypic cohomology may reduce ranks,
  but no theorem gives `poly(d)` critical cells on the coordinate slice.
- Generic discriminant/hypersurface Betti bounds remain `O(d^D)` and are
  sharp in generic families; special coordinate slices could in principle
  have smaller Betti numbers, but no Morse/Lefschetz calculation proves it.

**Verdict:** a polynomial stratification is not available from standard
Lefschetz/Morse results; it would require a new theorem about coordinate
slices of the discriminant complement.

## 4. Uniform vanishing beyond a small degree range: Artin vanishing

There is one rigorous, standard vanishing result that applies immediately:

For fixed `D`, `U_D` is a smooth affine `F_q`-scheme of dimension `D`
(an open subset of affine coefficient space) and `L_chi` is a lisse
rank-one sheaf on `U_D`.  The shifted sheaf `L_chi[D]` is perverse, so
Artin affine vanishing gives
\[
  H_c^i(U_D, L_\chi)=0 \qquad\text{for } i<D.
\]
Equivalently, by Poincaré duality (for lisse `L_chi`),
\[
  H^j(U_D, L_\chi)=0 \qquad\text{for } j>D.
\]
Thus only the **middle-to-top range**
\[
  D\le i\le 2D,\qquad 0\le j\le D
\]
can contribute to the trace.  This halves the cohomological degree range
uniformly for every `D`, with no Betti assumption.

It does **not** yet bound the dimensions in the remaining `D+1` degrees
`i=D,...,2D`; in particular high-degree groups carry Frobenius weight
`q^{i/2}`, and cancelling them requires stronger vanishing, purity/
self-duality pairing, or direct Euler-trace cancellation.

## 5. Direct cancellation of the alternating Euler trace

Even with huge Betti numbers, T1/T2 only needs the alternating Frobenius
trace
\[
  S_D = \sum_{i=D}^{2D} (-1)^i
    \operatorname{tr}\bigl(\Frob_q\mid H_c^i(U_D,L_\chi)\bigr)
\]
to be `<< q^{D/2} d^C`.  By Deligne purity the `i`-th term is bounded by
`b_i q^{i/2}`; for `i>D` this is larger than the target unless either:
- the `b_i` for high `i` are small (Betti decay/vanishing), or
- there is cancellation between different degrees and/or Frobenius
  eigenvalues.

Possible sources of cancellation:
- Poincaré duality relates `H_c^i` to `H^{2D-i}`; since `L_chi` is
  self-dual (quadratic), one can compare Frobenius traces in complementary
  degrees.  However over `F_q` the trace sum is not forced to vanish by
  duality alone; no degree-pairing identity gives `<< q^{D/2}`.
- The discriminant double cover has a deck involution; `L_chi` is the
  anti-invariant eigenspace, and the alternating trace equals the
  difference of traces on the double cover and base.  No vanishing beyond
  the standard Betti bounds follows.
- Lefschetz fixed-point/trace formula relates the sum to the point count
  of the discriminant cover; that is exactly the original `S_D` problem,
  not a simplification.

Thus direct Euler-trace cancellation is equivalent to the desired
analytic estimate; no new independent mechanism was found.

## 6. Updated verdict

- **Morse/Lefschetz polynomial stratification:** open, no standard theorem.
- **Uniform vanishing:** a real partial theorem is now recorded: Artin
  affine vanishing gives `H_c^i=0` for `i<D` (and `H^j=0` for `j>D`),
  leaving only `D+1` degrees `i=D,...,2D`.  No vanishing in the remaining
  middle/top range is known.
- **Direct alternating trace cancellation:** equivalent to T1/T2; possible
  duality/deck involution observations do not yet provide a bound.

The next meaningful steps would be either:
1. a sharper perverse-sheaf vanishing theorem for this specific
   discriminant/Kummer sheaf (e.g. vanishing of many middle groups);
2. a Frobenius weight cancellation theorem across `i=D,...,2D`;
3. a Morse/Lefschetz theorem for coordinate slices reducing Betti counts
   to polynomial in `d`.
