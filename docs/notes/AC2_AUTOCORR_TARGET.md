# Autocorrelation/DFT maximal target for AC2

For prime q and cyclic character index s mod n=q-1, write
\[
A_s=\sum_i K_{i,i+s},\qquad
F_{q,a}-A_0=\sum_{s\ne0}\chi_s(a)A_s.
\]
The exact identity
\[
|F_{q,a}-A_0|^2
 =\sum_{h\bmod n}\chi_h(a)R_h,
\qquad
R_h=\sum_{s\ne0}A_s\overline{A_{s+h}}
\]
(with cyclic indices) gives the deterministic bound
\[
\max_a |F_{q,a}-A_0|
 \le \left(\sum_{h\ne0}|R_h|\right)^{1/2}.
\]
Thus a sufficient arithmetic target is
\[
\sum_{h\ne0}|R_h|\;\ll\;\varphi(q)^2T^2\log^C(qT)
\quad\Longrightarrow\quad
\max_a|F_{q,a}-A_0|\ll\varphi(q)T\log^{C/2}(qT).
\]

## Finite scaling (`scripts/ac2_autocorr_bound_probe.py`)

Cached q=29..53, T=25..100, logx=25/100:
- `B = sqrt(sum|R_h|)` and `maxdev` are almost equal numerically:
  `maxdev/B` average 0.89-0.98, max 1.01-1.29;
- normalized `B/(phi T)` decreases with T and is ~0.53-1.10;
- `sum|R_h|/(phi^2 T^2)` max is 1.29 at T=25 and 1.25 at T=100
  (q=53), 0.36 at q range logx=100 T=100; average 0.29-1.29.

| T | logx | avg B_norm | max maxdev_norm | avg maxdev/B | max maxdev/B | avg sumR_norm | max sumR_norm |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 25 | 25 | 1.105 | 2.037 | 0.937 | 1.211 | 1.290 | 2.830 |
| 25 | 100 | 1.007 | 1.297 | 0.973 | 1.290 | 1.037 | 1.449 |
| 50 | 25 | 0.803 | 1.173 | 0.932 | 1.068 | 0.680 | 1.368 |
| 50 | 100 | 0.738 | 0.943 | 0.913 | 1.019 | 0.568 | 0.924 |
| 75 | 25 | 0.826 | 1.262 | 0.981 | 1.031 | 0.726 | 1.549 |
| 75 | 100 | 0.656 | 0.732 | 0.894 | 1.010 | 0.434 | 0.564 |
| 100 | 25 | 0.679 | 1.125 | 0.942 | 1.008 | 0.504 | 1.247 |
| 100 | 100 | 0.534 | 0.557 | 0.898 | 0.989 | 0.286 | 0.358 |

## Interpretation

- The autocorrelation/DFT bound is much tighter numerically than the
  Cauchy/l2 or l1 bounds: maxdev/B ~ 1 (whereas maxdev/L1 ~ 0.4-0.8,
  maxdev/(sqrt(phi)*RMS) much looser).
- Proving `sum_h |R_h| << phi^2 T^2 log^C` would be a clean sufficient
  route; it is still an arithmetic autocorrelation/additive-energy bound
  on the character-shift coefficients A_s.
- Finite data support the `phi^2 T^2` normalization with O(1) constant
  at T=100, but the asymptotic q<=x^{1-eps}, T small regime remains open.
- Next analytic step: expand R_h in terms of K and zeros and try to bound
  `sum_h |R_h|` (or its square / additive energy) via character
  orthogonality/Type III; this is equivalent to controlling the DFT max
  of A_s without losing the sqrt(phi) Cauchy factor.
