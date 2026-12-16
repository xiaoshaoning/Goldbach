# Short-height Gaussian-extreme test for direct AC2 maximum

`scripts/ac2_short_height_gaussian_probe.py` computes for cached q=29..53,
T=5..100, logx=25/100:
\[
 R = \frac{\max_a |F_{q,a}-A_0|}
          {\sqrt{2\log\varphi(q)}\,\mathrm{RMS}(F-A_0)},
 \qquad
 M = \frac{\max_a |F_{q,a}-A_0|}{\varphi(q)T}.
\]
Finite diagnostic only; no proof.

| T | logx | avg R | max R | avg M | max M |
|---:|---:|---:|---:|---:|---:|
| 5 | 25 | 1.298 | 1.811 | 1.865 | 2.576 |
| 5 | 100 | 1.243 | 1.996 | 1.937 | 3.944 |
| 10 | 25 | 1.216 | 1.955 | 1.877 | 5.382 |
| 10 | 100 | 1.010 | 1.521 | 1.263 | 2.319 |
| 15 | 100 | 1.215 | 1.758 | 1.401 | 2.009 |
| 20 | 100 | 1.141 | 1.592 | 1.232 | 1.698 |
| 35 | 100 | 0.920 | 1.300 | 0.829 | 1.180 |
| 50 | 100 | 0.935 | 1.136 | 0.674 | 0.943 |
| 100 | 100 | 0.917 | 1.010 | 0.479 | 0.557 |

Findings:
- The Gaussian-extreme ratio `R` remains ~0.9-1.3 on average and at most
  ~2.0 even in the short-height q>>T regime (down to T=5).  There is no
  visible growing outlier factor as q/T increases up to ~10.
- `M=maxdev/(phi T)` remains bounded by ~2-5 across all T>=5; the largest
  values are rare spikes at T=10, logx=25, while at T=100 it is <=1.13
  across q.
- This directly supports the **direct maximal/Gaussian-extreme target**
  \[
    \max_a |F_{q,a}-A_0|
      \ll \sqrt{\log\varphi(q)}\,\mathrm{RMS}(F-A_0)
      \ll \varphi(q)T x^\varepsilon,
  \]
  in preference to the l1/l2/A_s/S_q sufficient targets which fail
  asymptotically in the q>>T^2 regime (see AC2_SUFFICIENT_TARGET_LIMITS.md).
