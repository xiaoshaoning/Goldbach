# Pointwise shift coefficient vs its Cauchy scale D_s

For each shift s,
\[
A_s=\sum_i K_{i,i+s},\qquad
D_s=\sum_i |K_{i,i+s}|^2.
\]
Cauchy gives `|A_s| <= sqrt(phi) sqrt(D_s)`; a random-complex sum has
typical variance D_s and maximum over phi shifts ~sqrt(2 log phi) sqrt(D_s).

`scripts/ac2_shift_gaussian_probe.py` checks cached q=29..53, T=100:

| logx | q | avg |A|^2/D | max |A|/sqrt(D) | max/ sqrt(2 log(phi-1)) | mean ratio |
|---:|---:|---:|---:|---:|---:|
| 25 | 29 | 2.99 | 2.87 | 1.12 | 1.56 |
| 25 | 31 | 2.05 | 2.54 | 0.98 | 1.29 |
| 25 | 37 | 2.90 | 3.21 | 1.20 | 1.56 |
| 25 | 41 | 1.87 | 2.10 | 0.78 | 1.25 |
| 25 | 43 | 2.67 | 2.92 | 1.07 | 1.52 |
| 25 | 47 | 2.49 | 2.97 | 1.08 | 1.44 |
| 25 | 53 | 2.72 | 2.96 | 1.06 | 1.50 |
| 100 | 29 | 2.14 | 3.13 | 1.22 | 1.28 |
| 100 | 31 | 1.84 | 2.56 | 0.99 | 1.17 |
| 100 | 37 | 1.86 | 2.63 | 0.96 | 1.25 |
| 100 | 41 | 1.63 | 2.17 | 0.80 | 1.14 |
| 100 | 43 | 2.24 | 2.32 | 0.85 | 1.39 |
| 100 | 47 | 1.48 | 2.29 | 0.83 | 1.11 |
| 100 | 53 | 2.14 | 2.73 | 0.98 | 1.30 |

Findings:
- `avg |A_s|^2 / D_s` is ~1.5-3 (not exactly 1; positive correlation
  across i relative to independent terms), but still O(1);
- `max_s |A_s|/sqrt(D_s)` is ~2.1-3.2 and tracks
  `sqrt(2 log(phi-1))` within 0.8-1.2;
- so the pointwise shift bound `|A_s| << T log^C` splits into:
  1. a diagonal/scale bound `D_s = sum_i |K_{i,i+s}|^2 << T^2 log^C`
     (candidate easier first target);
  2. a maximal incoherence bound over shifts
     `max_s |A_s|^2 / D_s << log(qT)` (finite data support
     `~2 log phi`), which replaces the too-lossy Cauchy factor phi.

Cauchy `sqrt(phi)*sqrt(D_s)` is much larger than the observed maximal
coefficient and remains insufficient for the pointwise target; a maximal
inequality/random-like cancellation across i is needed.
