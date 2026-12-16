# Window/smoothing diagnostic for pointwise A_s

`scripts/ac2_shift_window_probe.py` scans cached q=43,47,53, T=100 over
logx={5,10,15,25,40,60,100,150,200} with sharp/Fejer/Gauss windows and
reports max_s |A_s|/(T log(qT)) and maxdev/(phi T).

| window | q | max |A_s|/(Tlog) | avg |A_s|/(Tlog) | max maxdev/(phiT) | avg maxdev/(phiT) |
|---|---:|---:|---:|---:|---:|
| sharp | 43 | 0.619 | 0.376 | 1.292 | 0.666 |
| sharp | 47 | 0.777 | 0.369 | 1.104 | 0.614 |
| sharp | 53 | 0.781 | 0.406 | 1.307 | 0.790 |
| Fejer | 43 | 0.240 | 0.154 | 0.544 | 0.286 |
| Fejer | 47 | 0.300 | 0.151 | 0.472 | 0.281 |
| Fejer | 53 | 0.296 | 0.164 | 0.508 | 0.309 |
| Gauss | 43 | 0.416 | 0.251 | 0.871 | 0.437 |
| Gauss | 47 | 0.514 | 0.238 | 0.792 | 0.427 |
| Gauss | 53 | 0.496 | 0.257 | 0.872 | 0.511 |

Observations:
- Sharp values are uniformly <=0.78 for max |A_s|/(Tlog) across the dense
  logx grid at T=100; no outlier above 1 in this range.
- Fejer/Gauss reduce absolute scale by roughly 2-3x (window weight), but
  the sharp-to-smoothed max/avg ratio pattern is similar; smoothing removes
  boundary spikes but not the need for a maximal-shift bound.
- The normalized pointwise target `|A_s| << T log^C` remains numerically
  well supported in the T=100, logx>=5 scanned range.

Finite diagnostic only; no proof.
