# D_q is dominated by the positive zero-pair diagonal

For offdiagonal character pairs,
\[
K_{i,j}=\sum_{\gamma\in Z_i,\delta\in Z_j}w(\gamma-\delta)
e^{iL(\gamma-\delta)},\qquad w(d)=\frac{4}{4+d^2}.
\]
Decompose
\[
 D_q:=\sum_{i\ne j}|K_{i,j}|^2
     = D_{\rm diag}+D_{\rm cross},
\]
where
\[
 D_{\rm diag}=\sum_{i\ne j}\sum_{\gamma\in Z_i,\delta\in Z_j}
              w(\gamma-\delta)^2
\]
is the diagonal in the zero-pair sum (phase-free, positive), and
`D_cross` contains distinct zero-pair interference.

`scripts/ac2_d_energy_probe.py` (cached q=43,47,53, T=100):

| logx | q | D/(phi^2 T) | Ddiag/(phi^2 T) | Ddiag/D |
|---:|---:|---:|---:|---:|
| 25 | 43 | 2.001 | 1.916 | 0.958 |
| 25 | 47 | 1.887 | 1.947 | 1.032 |
| 25 | 53 | 2.277 | 1.891 | 0.831 |
| 100 | 43 | 1.964 | 1.916 | 0.976 |
| 100 | 47 | 1.965 | 1.947 | 0.991 |
| 100 | 53 | 1.823 | 1.891 | 1.037 |

Findings:
- `Ddiag/D` is 0.83-1.04: the total Frobenius energy `D_q` is
  numerically almost entirely the positive zero-pair diagonal
  `Ddiag`; offdiagonal zero-pair interference is small (a few percent).
- `Ddiag` is phase-free and can be bounded by zero-counting:
  with `O(log(qT))` zeros per unit height interval,
  \[
   \sum_{\delta\in Z_j}w(\gamma-\delta)^2
   \ll \log(qT)\sum_{m\in\mathbb Z}\frac1{(1+m^2)^2}
   \ll \log(qT),
  \]
  and summing over `O(T log(qT))` zeros `gamma` in `Z_i` and over
  `phi(q)^2` character pairs gives
  \[
   D_{\rm diag}\ll \varphi(q)^2 T\log^2(qT).
  \]
  This is exactly at the scale `phi^2 T (log)^C` of the RMS target
  (and is << `phi^2 T` times `T>=x^eps` up to logs).
- The remaining obstruction for `D_q` is the zero-pair interference
  `D_cross`; the finite data suggest it is small but a proof requires
  oscillation/character-orthogonality control (or showing it is bounded by
  `Ddiag` up to signs).
- `C_q` (cross-shift interference) is still a separate issue for `E_q`.

## Dense-logx behavior of D_cross

`scripts/ac2_dcross_probe.py` scans q=43,47,53, T=100, logx in
{5,10,15,25,40,60,100,150,200}.  All values are normalized by `phi^2 T`;
`Ddiag` is independent of logx and equals ~1.89-1.95.

| q | logx range | D/(phi^2T) | Dcross/(phi^2T) | Dcross/D |
|---:|---:|---:|---:|---:|
| 43 | 5..200 | 1.56-2.98 | -0.35..+1.06 | -0.23..+0.36 |
| 47 | 5..200 | 1.35-3.02 | -0.60..+1.07 | -0.44..+0.36 |
| 53 | 5..200 | 1.44-2.70 | -0.45..+0.81 | -0.32..+0.30 |

Findings:
- `Ddiag` is logx-independent (phase-free); `D_cross` oscillates with
  logx, mostly of size `<=0.4 D`, with positive coherence at logx=5 and
  negative interference around logx=10; at large logx 100-200 it is
  smaller (~0.01-0.11 D) except isolated resonances.
- Thus `D_q` stays within a factor ~0.65-1.55 of the phase-free diagonal
  bound in the tested logx range, but the interference is not uniformly
  negligible and requires an oscillatory/character estimate.

## Empirical zero-density check for the D_diag bound

`scripts/ac2_zero_density_check.py` (cached q=29..53, T=100) bins zeros in
unit height intervals:

| q range | log(qT) | max zeros per unit interval | avg per occupied interval | max/log(qT) |
|---|---:|---:|---:|---:|
| 29..53 | 7.97-8.58 | 2 | 1.03-1.05 | 0.233-0.251 |

The empirical count per unit interval is far below the conservative
`O(log(qT))` bound (in fact max=2 in the tested range), confirming that the
zero-counting bound `Ddiag << phi^2 T log^2(qT)` has ample room.  (The
total zero count per character is ~T log(qT)/(2*pi)-type, as expected.)
