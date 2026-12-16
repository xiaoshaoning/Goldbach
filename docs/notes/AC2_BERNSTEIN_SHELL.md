# Local Bernstein-type control for dyadic shell kernels

For a dyadic shell `d in (a,b]`, K_shell(L) is an exponential polynomial in
`L` with frequencies `|d|<=b`.  A bandlimited function should obey a local
maximal inequality of the form
\[
 |K_{\rm shell}(L)|^2 \lesssim b \int_{L-1/b}^{L+1/b}|K_{\rm shell}(u)|^2\,du .
\]

`scripts/ac2_bernstein_shell_probe.py` tests this numerically for q=43,
T=100, L in [0,20] step 0.1:

| shell | Ddiag | max D_shell | avg D_shell (L<=20) | max local ratio | max/(b*local) | max/Ddiag |
|---|---:|---:|---:|---:|---:|---:|
| (0.5,1] | 8.35e4 | 5.40e6 | 8.64e5 | 3.01 | 3.01 | 64.7 |
| (1,2] | 9.09e4 | 1.13e7 | 9.87e5 | 2.23 | 1.11 | 124.6 |
| (2,4] | 4.75e4 | 1.12e7 | 5.34e5 | 1.91 | 0.48 | 235.1 |

Findings:
- The local average over a window of length ~1/b controls pointwise spikes
  with constant ~1-3 (`max/(b*local)` <=3.01 in the tested range),
  supporting a local Bernstein/Sobolev-type maximal inequality for shell
  kernels.
- However the average over L in [0,20] is still ~10x Ddiag, and pointwise
  shell norms can exceed Ddiag by factors 65-235 in coherent short-L
  windows.  Long-L averaging/equidistribution is needed to relate local
  averages to the phase-free diagonal Ddiag; a bounded L window does not
  give it.
- This local Bernstein tool may help handle oscillatory shell coherence in
  a proof, provided one can additionally average over a sufficiently long L
  interval or control near-resonant differences of zero-pair separations.
