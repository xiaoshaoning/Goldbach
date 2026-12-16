# Ratio-Fourier second-moment target for AC2

## Deterministic reduction (Lean-verified)

Write
\[
F_{q,a}=A_0+\sum_{s\ne0}\chi_s(a)A_s,
\qquad
A_0=\frac1{\varphi(q)}\sum_{a\bmod q}F_{q,a},
\]
with
\[
E_q:=\frac1{\varphi(q)}\sum_{a\bmod q}|F_{q,a}-A_0|^2
=\sum_{s\ne0}|A_s|^2
\]
by Parseval.  The deterministic bound `normSq(F a-A0) <= sum_b
normSq(F b-A0) = phi(q) E_q` gives
\[
\max_a |F_{q,a}-A_0|^2 \le \varphi(q) E_q,
\qquad
\max_a |F_{q,a}-A_0| \le \sqrt{\varphi(q) E_q}.
\]
Thus the sufficient target is
\[
E_q \ll \varphi(q)\,T^2\log^C(qT)
\quad\Longrightarrow\quad
\max_a |F_{q,a}-A_0| \ll \varphi(q)T\log^{C/2}(qT),
\]
and adding the diagonal bound
\[
A_0=\frac1{\varphi(q)}\sum_{a\bmod q}F_{q,a}=\sum_i K_{i,i}\ll \varphi(q)T\log^{O(1)}(qT)
\]
gives `max_a F_{q,a} << phi(q) T x^eps`.

Lean theorem added in `lean/Goldbach/AC2RatioBound.lean`:
`ac2_deviation_normSq_le_sum` (compiled).

## Finite scaling from cached zeros

Cache `scripts/data/ac2_zeros_cache.pkl` (gitignored); actual zeros up to
q<=53, Tmax=110.  `scripts/ac2_a_norm_summary.py` gives:

T=100, q=29..53:
- `logx=25`: avg `E_q/(phi T^2)` = 2.02, max 3.40 (q=53);
- `logx=100`: avg 1.47, max 2.05.
- `max_a |F|/(phi T)` at q=47,53 remains 1.26-2.28 across logx in
  {10..200}, comparable to/below Poisson/CUE baselines.

T-scaling (averaged over q=29..53):

| T | logx=25 avg E_norm | max E_norm | logx=100 avg E_norm | max E_norm |
|---:|---:|---:|---:|---:|
| 25 | 5.77 | 11.93 | 5.33 | 7.86 |
| 50 | 3.28 | 5.06 | 2.86 | 4.43 |
| 75 | 2.72 | 4.11 | 2.09 | 2.95 |
| 100 | 2.02 | 3.40 | 1.47 | 2.05 |

So `E_q/(phi T^2)` decreases with T and stays moderate (`<=3.4`) in the
tested range; no polynomial q growth is visible in this normalization up
to q=53.

## Caveats and next analytic step

- Finite numerical diagnostic only; zeros assumed on Re(s)=1/2.
- The arithmetic input `E_q << phi(q) T^2 log^C(qT)` remains open.
- Expand
  `E_q = sum_{s != 0} |sum_i K_{i,i+s}|^2`; unlike the `K_off` Frobenius
  norm it retains cancellation in the character-shift sum `i`.
- Analytic route: try to prove this averaged second-moment bound via
  character orthogonality / large sieve / Type III estimates on the four-prime
  product-congruence core.  The finite data support the `phi(q) T^2`
  normalization (with polylog room), unlike the false q-independent Koff norm.

## Diagonal/cross decomposition of E_q

Added `scripts/ac2_emoment_decomposition.py`.  With
\[
E_q = D_q + C_q,\qquad
D_q=\|K_{\rm off}\|_F^2=\sum_{i\ne j}|K_{i,j}|^2,
\]
cached q=29..53, T cuts 25..100, logx 25/100 give:

| T | logx | avg D_norm | max D_norm | avg C_norm | avg E_norm | max E_norm | avg C/D |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 25 | 25 | 2.782 | 4.165 | 2.983 | 5.765 | 11.931 | 1.063 |
| 25 | 100 | 2.596 | 3.260 | 2.738 | 5.334 | 7.857 | 1.083 |
| 50 | 25 | 1.531 | 2.231 | 1.745 | 3.276 | 5.057 | 1.132 |
| 50 | 100 | 1.456 | 1.871 | 1.403 | 2.859 | 4.428 | 0.957 |
| 75 | 25 | 1.055 | 1.584 | 1.663 | 2.718 | 4.114 | 1.589 |
| 75 | 100 | 0.996 | 1.229 | 1.090 | 2.086 | 2.946 | 1.081 |
| 100 | 25 | 0.775 | 1.184 | 1.249 | 2.024 | 3.400 | 1.597 |
| 100 | 100 | 0.766 | 0.948 | 0.702 | 1.468 | 2.046 | 0.941 |

Here all norms are divided by `phi(q) T^2`.

Findings:
- both D_q and C_q are of order `phi(q) T^2` at T=100;
- C_q is comparable to D_q (`C/D` around 0.9-1.6 on average), mostly
  positive at the tested phases, so D_q alone does not bound E_q; cross
  character interference must also be controlled;
- both decrease with T (roughly like `1/T`), and the average/max values
  stay moderate up to q=53.

Next analytic target: bound both D_q and C_q (or directly E_q) at scale
`phi(q) T^2 polylog(qT)`.  A proof of the weaker Frobenius bound
`D_q << phi(q) T^2 log^C` would handle the diagonal part; the cross part
still requires a character-shift cancellation / Type III argument.
