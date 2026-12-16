# Sub-Gaussian/exponential-moment target for the residue maximum

Let `Z_a=|F_{q,a}-A_0|/RMS_q` with `RMS_q^2=E_q=mean_a|F-A0|^2`.
A concrete form of the maximal/Gaussian-tail input (R3) is:

**(SG)** uniformly in q,T,x and for `0<=t<=t_max` (up to ~`log phi`),
\[
 \frac1{\varphi(q)}\sum_{a\bmod q} e^{t Z_a}
   \le e^{C t^2}
\]
with an absolute constant C.  Then Markov + union bound over phi(q)
residues gives
\[
 \max_a Z_a \le C'\sqrt{\log\varphi(q)},
\]
i.e. `max_a|F-A0| << sqrt(log phi) RMS_q`.

`scripts/ac2_mgf_probe.py` computes the empirical proxy
`log(mean exp(t Z))/t^2` for q=43,47,53, t=1..5:

| T | logx | max Z | t=1 | t=2 | t=3 | t=4 | t=5 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 | 25 | 4.04 | 1.16 | 0.98 | 0.84 | 0.71 | 0.61 |
| 5 | 100 | 5.52 | 1.47 | 1.54 | 1.29 | 1.07 | 0.91 |
| 25 | 25 | 3.82 | 1.07 | 0.82 | 0.74 | 0.65 | 0.57 |
| 25 | 100 | 3.43 | 1.04 | 0.73 | 0.63 | 0.56 | 0.49 |
| 100 | 25 | 4.40 | 1.16 | 1.04 | 0.92 | 0.79 | 0.68 |
| 100 | 100 | 2.79 | 1.01 | 0.63 | 0.51 | 0.44 | 0.39 |

Findings:
- The empirical proxy `log MGF/t^2` stays ~0.4-1.5 over T=5..100 and
  actually decreases with t (not increasing), consistent with a
  sub-Gaussian tail with C~1.5 in the tested range.
- The largest standardized deviations are ~2.8-5.5, consistent with a
  moderate Gaussian extreme.
- A proof of (SG) (or an equivalent exponential-moment bound for the
  character-residue values of F) together with the RMS target
  `E_q<<phi^2 T log^C` would yield R3 and hence AC2.
- (SG) is still an open arithmetic/analytic input, but it is a concrete
  formulation supported by the finite data and replaces vague "Gaussian
  behavior" assumptions.

## Lean-verified Markov/union-bound bridge

Added `ac2_mgf_max_bound` in `lean/Goldbach/AC2RatioBound.lean`:
if `sum_a exp(t z_a) <= N exp(C t^2)` and `t>0`, then for every residue
\[
 z_a \le \frac{\log N + C t^2}{t}.
\]
Choosing `t = sqrt(log N / C)` gives `z_a <= 2 sqrt(C log N)`.
This formally verifies the deterministic passage from the sub-Gaussian MGF
condition (SG) to the residue maximum bound; the MGF estimate itself remains
the external analytic input.
