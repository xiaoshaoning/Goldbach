# AC2 q-growth: actual q=19,23,29,31 vs random/CUE baselines (T=100)

`scripts/ac2_qgrowth_baseline.py` computes actual primitive-character zeros
for q=19,23,29,31 at Tmax=100 (T=100), then constructs independent random
baseline zero sets for each character with the same per-character zero count
and the pooled empirical height distribution:
- `poisson`: independent uniform quantile points;
- `cue`: independent Haar/CUE eigenangle sets (level repulsion), mapped
  through the same empirical height distribution.
Run with workers=12, trials=3, logx=10/100, windows sharp/Fejer/Gauss:
~7.2 min (actual zero computation 361 s, baseline negligible).  q list has
98 chars / 95 primitive chars.  Finite numerical diagnostic only; zeros
assumed on Re(s)=1/2.

## Sharp window, T=100

| q | logx | actual offdiag | Poisson | CUE | actual max/(phiT) | Pois max/(phiT) | CUE max/(phiT) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 19 | 10  | 0.0910 | 0.1274 | 0.1341 | 1.490 | 2.081 | 1.955 |
| 23 | 10  | 0.1444 | 0.1464 | 0.1527 | 1.381 | 1.481 | 1.752 |
| 29 | 10  | 0.1507 | 0.2692 | 0.2217 | 1.194 | 1.910 | 1.836 |
| 31 | 10  | 0.2044 | 0.2815 | 0.2770 | 1.424 | 2.072 | 2.004 |
| 19 | 100 | 0.1451 | 0.1087 | 0.1053 | 1.559 | 1.460 | 1.364 |
| 23 | 100 | 0.1828 | 0.1413 | 0.1464 | 1.673 | 1.420 | 1.400 |
| 29 | 100 | 0.2243 | 0.2436 | 0.2325 | 1.550 | 1.436 | 1.393 |
| 31 | 100 | 0.2673 | 0.2854 | 0.2826 | 1.551 | 1.601 | 1.485 |

## Findings

1. **Actual sharp off-diagonal energy grows roughly like the random
   independent-character baseline.**
   - logx=10: actual ratio rises 0.091 -> 0.144 -> 0.151 -> 0.204 for
     q=19,23,29,31; Poisson/CUE rise 0.13 -> 0.15 -> 0.22-0.27 -> 0.28.
   - logx=100: actual rises 0.145 -> 0.183 -> 0.224 -> 0.267, essentially
     tracking Poisson/CUE (0.11 -> 0.14 -> 0.23-0.24 -> 0.28).
   - Actual is sometimes below the random baseline (especially q=29,
     logx=10) and sometimes above (q=19/23, logx=100), but there is no
     order-of-magnitude arithmetic cancellation.

2. **Dangerous implication for the uniform target.**
   - The target needed from the ratio-character reduction is
     `||K_off(q,T,L)||_F^2 << T^2 log^C(qT)` uniformly in growing q.
   - The random/CUE baseline itself grows roughly like `q^2/T` (total
     off-diagonal pairs `phi(q)^2`), and actual data follow it.  At q~31,
     T=100 the normalized ratio is already ~0.2-0.27; extrapolating the
     random trend reaches O(1) around q~60-70.
   - Hence the uniform off-diagonal target cannot be obtained from GRH,
     individual zero statistics, or generic (CUE/Poisson) pair correlation.
     It requires genuine **cross-character arithmetic cancellation** (or a
     different normalization/weighting of the off-diagonal sum).

3. **Smoothing windows track the same baseline.**
   - Fejer/Gauss actual ratios also remain comparable to Poisson/CUE
     (e.g. sharp q=31 logx=10: actual 0.204, Poisson 0.282, CUE 0.277;
     Fejer actual 0.0445 vs 0.0507/0.0510; Gauss 0.106 vs 0.125/0.113).
   - Smoothing lowers absolute boundary contribution but does not change
     the conclusion that generic random cross-character pairs produce the
     observed q-growth.

4. **`max_a/(phi T)` also of the same order as baseline**, mostly ~1-2,
   with actual max/avg ~1.2-1.7; no dramatic arithmetic improvement.

## Caveat

Tmax=T=100 may miss zeros very near |gamma|=100; all q/models share that
truncation, and the relative comparison remains meaningful.  A cleaner
follow-up would use Tmax=120 for T=100 and larger prime q (37,41,43) to
confirm the `q^2/T` trend; finite evidence already points strongly to
generic pair-count growth rather than arithmetic cancellation.
