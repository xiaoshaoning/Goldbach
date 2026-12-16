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
