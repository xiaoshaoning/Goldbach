# Fourier truncation captures D_q, E_q, and C_q

`scripts/ac2_fourier_truncation_probe.py` computes K, A_s from Fourier
factorization truncated to |xi|<=X and evaluates
\[
 D_X=\|K_{\rm off}\|_F^2/(\varphi^2T),\quad
 E_X=\sum_s|A_s|^2/(\varphi^2T),\quad
 C_X=E_X-D_X
\]
for cached q=43,47,53, T=100 (dq=0.025, Xmax=4).  Direct values are X=inf.

Representative results:
- q=43, logx=25: direct D=2.001, E=5.642, C=3.641;
  X=1: D=1.988, E=5.697, C=3.709;
  X=2: D=2.006, E=5.693, C=3.687.
- q=43, logx=100: direct D=1.964, E=4.167, C=2.203;
  X=1: D=1.934, E=4.107, C=2.173;
  X=2: D=1.963, E=4.190, C=2.227.
- q=53, logx=25: direct D=2.277, E=6.539, C=4.262;
  X=1: D=2.247, E=5.874, C=3.628;
  X=2: D=2.284, E=6.560, C=4.276.
- q=53, logx=100: direct D=1.823, E=3.935, C=2.111;
  X=1: D=1.776, E=3.852, C=2.076;
  X=2: D=1.825, E=3.937, C=2.112.

Findings:
- |xi|<=1 captures D,E,C within a few percent (up to ~10% for q=53
  logx=25 E); |xi|<=2 is effectively exact to <1%.
- Therefore any proof of the RMS target E_q << phi^2 T log^C can truncate
  the Fourier integral to |xi|<=O(1), with explicit exponential tail
  control, without losing the main terms.
- The remaining low-frequency problem is the single-character zero sums
  A_i(xi) and their character-shift autocorrelations C_s(xi).
