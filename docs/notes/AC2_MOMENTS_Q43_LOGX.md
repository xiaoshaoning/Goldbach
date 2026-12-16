# AC2 direct max/moments up to q=43, T=100, dense logx

Extended `scripts/ac2_qgrowth_baseline.py`:
- caches actual zeros in `data/ac2_zeros_cache.pkl` (ignored);
- generates Poisson/CUE synthetic zero sets once per q/model/trial and reuses
  them over windows/logx;
- reports `max/(phi*T)`, `max/avg`, `max/RMS`,
  `mean|F|^2/(phi*T)^2`, `mean|F|^4/(phi*T)^4`,
  `mean|F-avg|^2/(phi*T^2)` (ratio-Fourier deviations), and offdiag energy;
- ran q=29,31,37,41,43, Tmax=110 (margin for T=100), T=100,
  sharp window, logx={0,10,25,50,75,100,150,200}, trials=3, workers=18.
  Runtime ~15.3 min, mostly actual zeros (794.6 s for 89 primitive tasks).
  Finite numerical diagnostic only; zeros assumed on Re(s)=1/2.

`logx=0` (x=1) is coherent (`e^{iL(g1-g2)}=1`) and gives huge coherent
values; it is not the large-x regime and is excluded below.

## Maxima over logx in {10,25,50,75,100,150,200}, T=100

| q | model | max max/(phiT) [logx] | avg max/RMS | avg F2/(phiT)^2 | avg F4/(phiT)^4 | avg Anon/(phiT^2) | avg offdiag |
|---:|---|---:|---:|---:|---:|---:|---:|
| 29 | actual | 1.6775 [25] | 1.460 | 1.218 | 1.685 | 0.9927 | 0.2228 |
| 29 | CUE | 1.9967 [25] | 1.750 | 1.287 | 1.840 | 0.7832 | 0.2400 |
| 29 | Poisson | 1.8288 [25] | 1.570 | 1.311 | 1.898 | 0.7918 | 0.2422 |
| 31 | actual | 1.8800 [75] | 1.675 | 1.239 | 1.768 | 1.2383 | 0.2550 |
| 31 | CUE | 2.2804 [10] | 1.971 | 1.285 | 1.896 | 0.9895 | 0.2728 |
| 31 | Poisson | 2.1984 [25] | 1.866 | 1.337 | 2.048 | 1.0065 | 0.2807 |
| 37 | actual | 1.6365 [100] | 1.441 | 1.266 | 1.817 | 1.2876 | 0.3746 |
| 37 | CUE | 2.1616 [25] | 1.896 | 1.260 | 1.799 | 1.0874 | 0.3711 |
| 37 | Poisson | 2.0754 [10] | 1.782 | 1.295 | 1.858 | 0.9822 | 0.3827 |
| 41 | actual | 1.6738 [100] | 1.432 | 1.218 | 1.646 | 1.2166 | 0.4215 |
| 41 | CUE | 2.2513 [10] | 2.007 | 1.279 | 1.855 | 1.2555 | 0.4505 |
| 41 | Poisson | 2.3404 [10] | 2.028 | 1.299 | 1.945 | 1.3088 | 0.4593 |
| 43 | actual | 1.8226 [25] | 1.616 | 1.245 | 1.793 | 1.7318 | 0.4950 |
| 43 | CUE | 2.2889 [25] | 1.976 | 1.277 | 1.817 | 1.1361 | 0.4880 |
| 43 | Poisson | 2.2712 [25] | 1.960 | 1.316 | 1.947 | 1.2447 | 0.4982 |

## Findings

1. **Direct max observable stays O(1) up to q=43**
   - Actual `max_a F/(phi*T)` across dense logx: 1.68, 1.88, 1.64, 1.67,
     1.82 for q=29..43.  Random/CUE baselines are 2.0-2.34, i.e. actual
     is comparable/slightly lower.  No q-explosion of the actual AC2
     observable in this range.

2. **Second and fourth moments are stable in q**
   - Actual `mean|F|^2/(phi*T)^2` ~1.22-1.27, `mean|F|^4/(phi*T)^4`
     ~1.65-1.82; baselines similar (~1.26-1.34, ~1.80-2.05).
   - Ratio `F4/(F2)^2` ~1.1 (near Gaussian).  `max/RMS` ~1.4-1.68,
     and `max/avg` ~1.4-1.7: the maximum over residues behaves like a
     Gaussian extreme over ~phi(q) residues (sqrt(log q) above RMS),
     consistent with random/CUE.

3. **`Anon` (deviation second moment) grows with q, but relative deviation
   stays moderate**
   - `mean|F-avg|^2/(phi*T^2)`: actual 0.99,1.24,1.29,1.22,1.73 for
     q=29..43; baselines 0.78-1.31, also growing.
   - This is the same generic pair-count/character-number growth seen in
     offdiag energy; relative to mean square it is only a ~10-20% RMS
     deviation, not a failure of the max bound.

4. **Dense logx shows phase variation but no coherent blow-up beyond logx=0**
   - Worst logx moves with q (25,75,100) at values 1.6-1.9; no growth
     with logx up to 200.  The coherent x=1 (logx=0) point is huge and
     must be treated separately.

5. **Revised sufficient target**
   - The natural finite-data scale is the direct bound
     `max_a |F_{q,a}| ~ phi(q) T * constant/polylog`, with the maximum
     behaving like a fourth-moment/Gaussian extreme (`max/RMS ~ sqrt(log phi)`).
   - The older target `||K_off||_F^2 << T^2 log^C` uniform in q is
     unnecessarily strong (loses a factor ~q via Cauchy); it is expected to
     fail even for random zero models while the actual max stays O(phi T).
   - A viable analytic route should prove a fourth-moment/maximal inequality
     or a direct bound on `max_a |F_{q,a}|` using the ratio-character
     expansion, not a q-uniform Frobenius norm of K_off.

## Fluctuation / extreme-value analysis (cached zeros)

Added `scripts/ac2_moment_analysis.py` (reads `data/ac2_zeros_cache.pkl`)
to analyze `F_a`, fluctuation `F_a-A0`, kurtosis, and fourth-moment
extreme envelope over the cached q=29..43, T=100, logx grid.

Summary over q=29..43 and logx in {10..200}:
- mean `avg/(phi*T)` ~0.94-1.15;
- fluctuation `maxdev/(phi*T)` ~0.24-0.78;
- `maxdev/RMS` ~1.85-3.32 (avg ~2.3), and
  `maxdev/(sqrt(2 log phi)*RMS)` averages ~0.90: the maximum fluctuation
  tracks a Gaussian extreme over ~phi residues;
- kurtosis `mean|F-A0|^4/RMS^4` averages 2.75 (range ~2.0-5.1, with
  spikes at the worst logx), close to Gaussian order;
- simple fourth-moment envelope
  `phi^{1/4} (mean|F|^4)^{1/4} / (phi*T)` is ~2.4-3.1, only ~1.7x the
  actual max here but has an asymptotic `phi^{1/4}` loss, so it cannot
  by itself give the uniform `q<=x^{1-eps}` bound;
- raw `F2/(phi*T)^2` remains ~0.93-1.38.

Consequence: the data strongly support a Gaussian-extreme picture for the
residue fluctuation (max ~ sqrt(log phi) * RMS around an O(phi*T) mean),
not a coherent worst-case sum. A proof needs a high-moment/exponential-tail
bound or arithmetic cancellation across residues/characters; a single
fourth-moment bound loses `phi^{1/4}` and is insufficient for uniform q.
