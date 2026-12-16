# Pointwise ratio-shift coefficient target

A_s(q)=sum_i K_{i,i+s}.  If the pointwise bound
\[
|A_s(q)| \ll T\log^C(qT)
\qquad\text{uniformly in }s\bmod\varphi(q)\text{ and }q,
\]
holds, then the triangle inequality gives
\[
\max_a|F_{q,a}-A_0|
 \le \sum_{s\ne0}|A_s(q)|
 \ll \varphi(q)T\log^C(qT),
\]
so the per-q AC2 bound follows immediately (and summing q<=Q gives Q^2 T
log^C).

Finite cached probe (`scripts/ac2_shift_max_probe.py`, q=29..53):

| T | logx | avg max|A|/(Tlog) | max max|A|/(Tlog) | avg max|A|/T |
|---:|---:|---:|---:|---:|
| 25 | 25 | 0.587 | 1.044 | 4.06 |
| 25 | 100 | 0.605 | 0.850 | 4.19 |
| 50 | 25 | 0.438 | 0.532 | 3.33 |
| 50 | 100 | 0.417 | 0.575 | 3.18 |
| 75 | 25 | 0.385 | 0.467 | 3.08 |
| 75 | 100 | 0.339 | 0.398 | 2.72 |
| 100 | 25 | 0.309 | 0.408 | 2.57 |
| 100 | 100 | 0.275 | 0.345 | 2.28 |

Findings:
- Even `max_s |A_s|/T` is of order 2-4 and decreases with T; the
  logarithmic normalization `T log(qT)` gives O(0.3-0.6), max 1.04 in the
  tested range.
- The pointwise target is clean and strong enough for the L1/triangle
  route; it is a single-shift bound rather than an l1 sum over shifts.
- Analytic obstruction: `A_s=sum_i K_{i,i+s}` still has a Cauchy loss
  `sqrt(phi)` over character index i; finite `D_s` scale suggests
  `sqrt(D_s)` is larger than actual |A_s|, so cancellation across i remains
  necessary.  Nevertheless this isolates the smallest sufficient object:
  an individual ratio-shift coefficient, with no sum over s or q.
