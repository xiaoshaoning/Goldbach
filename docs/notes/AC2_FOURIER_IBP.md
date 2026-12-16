# Integration-by-parts diagnostic for Fourier-factorized AC2

`scripts/ac2_fourier_ibp_probe.py` computes, for cached q=43,47,53, T=100,
logx=25/100, |xi|<=2, dq=0.05:
\[
 \int e^{-2|\xi|}C_s(\xi)d\xi,\quad
 \int e^{-2|\xi|}|C_s(\xi)|d\xi,\quad
 \int e^{-2|\xi|}|C_s'(\xi)|d\xi .
\]
Results:

| q | logx | max |Int C| | max Abs C | ratio signed/abs | Der/Abs at sbest |
|---:|---:|---:|---:|---:|---:|
| 43 | 25 | 2.91e2 | 9.78e2 | 0.297 | 7.88e1 |
| 43 | 100 | 3.36e2 | 9.98e2 | 0.337 | 7.29e1 |
| 47 | 25 | 2.70e2 | 9.57e2 | 0.282 | 8.56e1 |
| 47 | 100 | 3.43e2 | 1.06e3 | 0.323 | 8.16e1 |
| 53 | 25 | 5.28e2 | 1.33e3 | 0.398 | 6.08e1 |
| 53 | 100 | 3.92e2 | 1.17e3 | 0.336 | 7.11e1 |

Findings:
- Oscillatory cancellation in xi gives a factor ~2.5-3.5 between signed
  integral and absolute integral.
- However `|C_s'|` is ~60-85 times larger than `|C_s|` (derivative brings
  down zero ordinates ~T~100).  Naive integration by parts therefore loses
  a factor ~T/2, far larger than the cancellation gain, and cannot recover
  the signed integral from pointwise/absolute bounds.
- A smoothing/window argument over xi without derivative control is also
  insufficient for uniform pointwise `A_s`.
- This reinforces that the remaining issue is arithmetic cancellation across
  characters/shifts, not just analytic oscillatory integration in xi.
