# Positive L2-in-xi bound for E_q is too lossy

Since `int exp(-2|xi|) dxi = 1`, Cauchy-Schwarz in xi gives
\[
 |A_s|^2\le \int e^{-2|\xi|}|C_s(\xi)|^2\,d\xi,\qquad
 E_q\le \int e^{-2|\xi|}\sum_{s\ne0}|C_s(\xi)|^2\,d\xi.
\]
This bound is positive (no oscillatory cancellation) but loses the signed
integral.

`scripts/ac2_fourier_l2_bound_probe.py` (cached q=43,47,53, T=100,
|xi|<=4, dq=0.025):

| q | logx | direct E/(phi^2T) | L2 bound/(phi^2T) | bound/E |
|---:|---:|---:|---:|---:|
| 43 | 25 | 5.642 | 288.84 | 51.2 |
| 43 | 100 | 4.167 | 248.58 | 59.7 |
| 47 | 25 | 4.440 | 243.66 | 54.9 |
| 47 | 100 | 2.893 | 247.64 | 85.6 |
| 53 | 25 | 6.539 | 289.30 | 44.2 |
| 53 | 100 | 3.935 | 239.04 | 60.8 |

The positive bound is 44-86 times larger than E_q; summed over s it is
dominated by high-variance frequency modes and loses a factor of order
phi/2.  Thus discarding oscillatory cancellation in xi is not viable;
the signed xi integral (with cancellation factor ~2-3 in amplitude) is
essential.
