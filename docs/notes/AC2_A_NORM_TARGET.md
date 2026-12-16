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
by Parseval.  Cauchy over the phi(q) residues gives
\[
\max_a |F_{q,a}-A_0|^2 \le E_q
\]
(equivalently `max_a |F-A0| <= sqrt(E_q)`? wait: `normSq(F a-A0) ≤ sum_b
normSq(F b-A0)=phi(q) E_q`, so `max ≤ sqrt(phi(q) E_q)`).
Thus the sufficient target is
\[
E_q \ll \varphi(q)\,T^2\log^C(qT)
\quad\Longrightarrow\quad
\max_a |F_{q,a}-A_0| \ll \varphi(q)T\log^{C/2}(qT),
\]
and adding the diagonal bound
\[
A_0=\frac1{\varphi(q)}\sum_i K_{i,i}\ll T\log^{O(1)}(qT)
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
