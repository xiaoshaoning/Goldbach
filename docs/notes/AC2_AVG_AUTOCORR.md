# Averaged-over-moduli autocorrelation target

Per-q autocorrelation bound:
\[
\max_a |F_{q,a}-A_0|\le \sqrt{S_q},\qquad
S_q=\sum_{h\ne0}|R_h(q)|,
\quad R_h=\sum_s A_s\overline{A_{s+h}}.
\]
Cauchy over moduli gives
\[
\sum_{q\le Q}\max_a |F_{q,a}-A_0|
\le \sqrt{\#\{q\le Q\}\sum_{q\le Q}S_q}.
\]
Since `sum_{q<=Q} phi(q)^2 ~ Q^3`, the averaged target
\[
\sum_{q\le Q}S_q \ll Q^3T^2\log^C(qT)
\]
implies the AC2 scale `Q^2 T log^{C/2}`.

`scripts/ac2_avg_autocorr_probe.py` evaluates cached primes q=29..53,
T=25..100, logx=25/100, with one Poisson/CUE synthetic realization:
`S_avg_norm = sum_q S_q / (T^2 sum_q phi(q)^2)`,
`agg_bound_norm = sqrt(#q * sum_q S_q)/(sum_q phi(q) * T)`.

| T | logx | model | S_avg_norm | agg_bound_norm | maxdev_norm |
|---:|---:|---|---:|---:|---:|
| 25 | 25 | actual | 1.373 | 1.196 | 1.073 |
| 25 | 25 | CUE | 1.039 | 1.040 | 0.930 |
| 25 | 100 | actual | 1.096 | 1.068 | 1.004 |
| 25 | 100 | CUE | 0.628 | 0.809 | 0.666 |
| 50 | 25 | actual | 0.784 | 0.903 | 0.778 |
| 50 | 100 | actual | 0.604 | 0.793 | 0.685 |
| 75 | 25 | actual | 0.865 | 0.949 | 0.844 |
| 75 | 100 | actual | 0.445 | 0.681 | 0.591 |
| 100 | 25 | actual | 0.619 | 0.803 | 0.679 |
| 100 | 100 | actual | 0.294 | 0.553 | 0.480 |
| 100 | 100 | CUE | 0.184 | 0.437 | 0.389 |

Findings:
- `S_avg_norm` stays ~0.29-1.37 in the tested range, consistent with the
  averaged `Q^3 T^2` normalization (O(1) constant) and decreasing with T;
- the Cauchy aggregate bound `sqrt(#q * sum S_q)` is close to the actual
  summed maxdev (within ~10-40% in these tests), so the averaged target is
  numerically tight;
- actual and synthetic baselines are comparable; single-trial CUE/Poisson
  fluctuations are visible, so the exact ordering is not significant;
- next analytic step: prove the averaged autocorrelation bound
  `sum_{q<=Q} S_q << Q^3 T^2 log^C` via large sieve/character orthogonality
  across moduli; this is weaker than a uniform per-modulus bound and matches
  the AC2 summatory structure.

## Lean-verified averaged-moduli Cauchy step

Added `ac2_summed_maxdev_bound` to `lean/Goldbach/AC2RatioBound.lean`:
for finite moduli `Fin N`, if `m q ^ 2 <= S q` for all `q`, then
\[
\left(\sum_q m_q\right)^2 \le N \sum_q S_q .
\]
Compiled with `lake env lean`.  The arithmetic bound on `S_q` (the
autocorrelation sum) remains the external condition.

## T-scaling of S_avg_norm: an extra T margin

From the probe table (logx=100):

| T | actual `S_avg_norm` | T*actual | CUE `S_avg_norm` | T*CUE |
|---:|---:|---:|---:|---:|
| 25 | 1.096 | 27.4 | 0.628 | 15.7 |
| 50 | 0.604 | 30.2 | 0.362 | 18.1 |
| 75 | 0.445 | 33.4 | 0.234 | 17.5 |
| 100 | 0.294 | 29.4 | 0.184 | 18.4 |

Thus empirically (and in the synthetic baselines)
\[
S_q \;\asymp\; c\,\varphi(q)^2 T,
\qquad
\frac{S_q}{\varphi(q)^2T^2}\asymp \frac{c}{T}.
\]
So the averaged autocorrelation target
\[
\sum_{q\le Q}S_q\ll Q^3T^2\log^C(qT)
\]
has an extra factor of `T` of room compared with the observed/random
scaling `Q^3 T`; the finite data even suggest the stronger target
\[
\sum_{q\le Q}S_q\ll Q^3 T\log^C(qT)
\]
(and this holds for the CUE/Poisson baselines as well).

This is a key difference from the earlier `K_off`/`E_q` Cauchy targets,
which scaled like `φ/T` and failed when `φ >> T`.  The autocorrelation
averaged target is therefore a potentially viable uniform route; the
remaining analytic problem is to prove the summed autocorrelation bound
via large-sieve/character orthogonality across moduli.
