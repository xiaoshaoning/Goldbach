# Short-height `q >> T` probe for AC2 sufficient targets

`scripts/ac2_short_height_probe.py` uses cached zeros for q=29..53 at
T=5,10,15,20,35,50 and logx=25/100, testing the range q/T up to ~10
(relevant to T>=x^eps, q<=x^{1-eps}).  Finite diagnostic only; no proof.

| T | logx | avgE_norm | maxE_norm | avgS_norm | maxS_norm | maxMax_norm | max max|A_s|/(Tlog) | max D_s/T² |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 | 25 | 11.69 | 22.43 | 3.00 | 6.21 | 2.58 | 1.346 | 17.77 |
| 5 | 100 | 12.57 | 23.45 | 3.24 | 5.83 | 3.94 | 1.509 | 11.65 |
| 10 | 25 | 13.10 | 42.59 | 3.62 | 14.09 | 5.38 | 1.744 | 12.27 |
| 10 | 100 | 8.46 | 13.98 | 1.64 | 2.93 | 2.32 | 1.188 | 9.16 |
| 15 | 25 | 8.99 | 20.66 | 2.31 | 5.25 | 3.36 | 1.355 | 10.37 |
| 20 | 25 | 6.87 | 15.37 | 1.66 | 4.08 | 2.41 | 1.085 | 7.38 |
| 35 | 25 | 4.56 | 8.23 | 1.07 | 1.83 | 1.60 | 0.801 | 4.52 |
| 50 | 25 | 3.28 | 5.06 | 0.68 | 1.37 | 1.17 | 0.532 | 3.41 |
| 100 | 25 | 2.02 | 3.40 | 0.50 | 1.25 | 1.13 | 0.408 | ~1.2 |

Findings:
- `E_norm` grows roughly like `phi/T` for small T (up to 13-43 at T=5-10),
  confirming the earlier warning against the `E_q << phi T^2` Cauchy target
  in the short-height q>>T regime.
- `S_norm` stays ~1-3.6 even at T=5-10 (with max spikes up to 14 at T=10),
  consistent with `S_q ~ c phi^2 T` and the averaged `Q^3 T^2` target still
  having room (though finite max spikes need control).
- `D_s/T^2` grows up to ~18 at T=5, so the pointwise target
  `D_s << T^2 log^C` fails in the tested q>>T regime under the observed
  phi/T scaling.
- Nevertheless, the pointwise coefficient normalized as
  `max_s |A_s|/(T log(qT))` is at most ~1.5-1.7 down to T=5 (max 1.74 at
  T=10); the direct pointwise `A_s` bound is much healthier than the
  `D_s`/Cauchy route even when q>>T.
- Max deviation remains O(1-4)*phi*T.

Consequence:
- Short-height data rule out `D_s << T^2 polylog` as a uniform intermediate
  target if q>>T; the `sqrt(phi)` Cauchy decomposition via D_s is not the
  right route.
- The pointwise shift bound `|A_s| << T log^C` (or a direct maximal/Gaussian
  control of A_s across shifts) remains the more viable target, and the
  averaged autocorrelation S_q target retains its `T` margin.
