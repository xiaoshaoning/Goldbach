# Frequency-dependent autocorrelation after Fourier factorization

At fixed frequency xi:
\[
 A_i(\xi)=\sum_{\gamma\in Z_i}e^{i(L-\xi)\gamma},\quad
 E(\xi)=\sum_i|A_i(\xi)|^2,\quad
 C_s(\xi)=\sum_i A_i(\xi)\overline{A_{i+s}(\xi)}.
\]
Then `A_s=int e^{-2|xi|} C_s(xi) dxi`.

`scripts/ac2_fourier_autocorr_probe.py` (cached q=43,47,53, T=100,
logx=25/100, grid dq=0.05, |xi|<=3) gives:

| q | logx | max |A_s|/(Tlog) | max Int |C_s|/(Tlog) | max|C|/E | max|C|/(sqrt(phi)E) |
|---:|---:|---:|---:|---:|---:|
| 43 | 25 | 0.346 | 1.187 | 0.563 | 0.087 |
| 43 | 100 | 0.399 | 1.207 | 0.632 | 0.098 |
| 47 | 25 | 0.317 | 1.149 | 0.570 | 0.084 |
| 47 | 100 | 0.409 | 1.276 | 0.604 | 0.089 |
| 53 | 25 | 0.617 | 1.563 | 0.544 | 0.075 |
| 53 | 100 | 0.462 | 1.377 | 0.513 | 0.071 |

Findings:
- At fixed xi, `|C_s(xi)|/E(xi)` is typically up to ~0.5-0.6 (not tiny),
  while `|C_s|/(sqrt(phi) E)` is ~0.07-0.10, i.e. substantially below the
  crude Cauchy/trace factor.
- Replacing the signed integral by the absolute integral over xi loses a
  factor ~2-3: `max Int|C_s|` ~1.15-1.56 Tlog vs actual `max|A_s|`
  ~0.32-0.62 Tlog.
- Therefore Fourier factorization localizes the problem in xi but does not
  remove the need to control `C_s(xi)` across character shifts and/or
  cancellations in the xi integral.  A useful next step is to combine the
  fixed-xi large-sieve/orthogonality bound with an oscillatory integration-
  by-parts or smoothed xi argument.
