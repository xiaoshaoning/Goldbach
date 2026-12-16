# Direct-max / RMS scaling target for AC2

Let
\[
 E_q=\frac1{\varphi(q)}\sum_a|F_{q,a}-A_0|^2
     =\sum_{s\ne0}|A_s|^2,\qquad
 \mathrm{RMS}_q=\sqrt{E_q}.
\]
Random/Gaussian-extreme behavior over `phi(q)` residues predicts
\[
 \max_a|F_{q,a}-A_0|
 \;\sim\; \sqrt{2\log\varphi(q)}\;\mathrm{RMS}_q .
\]
This suggests the sufficient chain:
1. second-moment bound
   \[
   E_q \ll \varphi(q)^2 T\log^C(qT);
   \]
2. maximal/Gaussian-tail bound
   \[
   \max_a|F_{q,a}-A_0|
    \ll \sqrt{\log\varphi(q)}\,\mathrm{RMS}_q\,x^\varepsilon .
   \]
Then for `T >= x^eps` and `phi <= x^{1-eps}`,
\[
 \frac{\max_a|F-A_0|}{\varphi T}
 \;\ll\; \sqrt{\frac{\log\varphi\,\log^C}{T}}\,x^\varepsilon
 \ll x^{\varepsilon'},
\]
which gives the per-q AC2 bound and summing over q gives `Q^2 T`.

`scripts/ac2_rms_target_probe.py` (cached q=29..53):

| T | logx | avg E/(phi^2 T) | max E/(phi^2 T) | avg G/(phiT) | max G/(phiT) | avg maxdev/(phiT) | max maxdev/(phiT) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 25 | 25 | 3.60 | 7.10 | 1.008 | 1.457 | 1.056 | 2.037 |
| 25 | 100 | 3.34 | 4.91 | 0.977 | 1.204 | 0.988 | 1.297 |
| 50 | 25 | 4.16 | 6.02 | 0.774 | 0.949 | 0.753 | 1.173 |
| 50 | 100 | 3.64 | 5.54 | 0.718 | 0.904 | 0.674 | 0.943 |
| 75 | 25 | 5.22 | 6.77 | 0.708 | 0.791 | 0.809 | 1.262 |
| 75 | 100 | 3.97 | 5.52 | 0.620 | 0.737 | 0.589 | 0.732 |
| 100 | 25 | 5.15 | 6.54 | 0.609 | 0.719 | 0.643 | 1.125 |
| 100 | 100 | 3.77 | 4.17 | 0.523 | 0.558 | 0.479 | 0.557 |

Here
`G = sqrt(2 log phi) sqrt(E_q)` is the Gaussian envelope.

Findings:
- `E_q/(phi^2 T)` stays 3.3-5.2 on average and <=7.1 max across the
  tested range; no `phi/T` obstruction.  This is the correct second-moment
  scaling, replacing the too-strong `E_q << phi T^2` Cauchy target.
- The Gaussian envelope `G/(phiT)` decreases like `1/sqrt(T)` (1.0 at
  T=25 to 0.52 at T=100, logx=100) and tracks actual `maxdev/(phiT)`
  within factors ~1-2 (rare spikes up to 2.0 at T=25).
- If the arithmetic second-moment bound and a Gaussian/maximal-tail bound
  can be proved, they yield the uniform AC2 range including short heights
  T>=x^eps.

Next analytic target:
\[
 \boxed{\ E_q=\sum_{s\ne0}|A_s|^2\ll \varphi(q)^2 T\log^C(qT)\ }
\]
together with a residue-maximal/Gaussian-tail inequality
`max_a|F-A0| << sqrt(log phi) RMS x^eps`.

## Per-q scaling and shift decomposition of E_q

`scripts/ac2_rms_decomp_probe.py` (cached q=29..53, T=100):

| logx | q range | E/(φ²T) | D/(φ²T) | C/(φ²T) | top1 frac | top5 frac | effective shifts |
|---:|---|---:|---:|---:|---:|---:|---:|
| 25 | 29..53 | 3.45-6.54 | 1.81-2.28 | 1.64-4.39 | 0.057-0.115 | 0.268-0.484 | 14.7-29.3 |
| 100 | 29..53 | 2.89-4.17 | 1.81-2.22 | 0.93-2.21 | 0.059-0.170 | 0.277-0.579 | 11.8-27.2 |

Findings:
- `D_q/(φ²T)` is nearly constant ~1.8-2.3 across q and logx;
- `C_q/(φ²T)` varies 0.9-4.4 (positive/negative interference), O(1);
- `E_q` is spread over many shifts: top shift 6-17%, top 5 shifts
  27-58%, effective number of shifts ~half of φ(q);
- no few-shift reduction is possible; proving
  `E_q << φ² T log^C` requires controlling both D_q and the collective
  cross-shift term C_q.
