# Fourier l1 ratio target for AC2

For prime/cyclic character indexing and nonprincipal coefficients
`A_s = sum_i K_{i,i+s}`, the deterministic triangle inequality gives
\[
\max_a |F_{q,a}-A_0|
 \le \sum_{s\ne0}|A_s| =: L_1(q,T,L).
\]
Lean theorem added in `lean/Goldbach/AC2RatioBound.lean`:
`ac2_ratio_l1_bound` (unit character values imply `norm(sum z_s A_s) <=
sum norm(A_s)`; compiled).  Thus the sufficient arithmetic target is
\[
L_1(q,T,L) \ll \varphi(q)T\log^C(qT)
\quad\Longrightarrow\quad
\max_a |F_{q,a}-A_0|\ll\varphi(q)T\log^C(qT).
\]
Adding the diagonal constant `A_0=sum_i K_{i,i}` gives the AC2 per-q bound.

Finite cached data (`scripts/ac2_a_norm_summary.py`, q=29..53,
T=25..100, logx=25/100):

| T | logx | avg E_norm | avg L1_norm | max L1_norm | avg Max_norm | max Max_norm |
|---:|---:|---:|---:|---:|---:|---:|
| 25 | 25 | 5.765 | 2.092 | 3.008 | 2.103 | 3.104 |
| 25 | 100 | 5.334 | 1.994 | 2.506 | 2.021 | 2.313 |
| 50 | 25 | 3.276 | 1.584 | 1.982 | 1.865 | 2.316 |
| 50 | 100 | 2.859 | 1.460 | 1.882 | 1.769 | 2.101 |
| 75 | 25 | 2.718 | 1.422 | 1.769 | 1.939 | 2.434 |
| 75 | 100 | 2.086 | 1.267 | 1.487 | 1.699 | 1.898 |
| 100 | 25 | 2.024 | 1.251 | 1.636 | 1.763 | 2.277 |
| 100 | 100 | 1.468 | 1.060 | 1.256 | 1.582 | 1.674 |

Observations:
- L1/(phi*T) is O(1)-O(3) in the tested range and decreases with T;
- deterministic Cauchy `L1 <= sqrt(phi*sum|A_s|^2)` gives
  L1_norm <= sqrt(E_norm); observed L1_norm is close to but below this;
- `maxdev/L1 <= 0.79` in the dense-logx scan, so the l1 route is tight
  numerically;
- analytic difficulty: bounding a sum of absolute values of character-shift
  sums loses phase cancellation; this is at least as hard as the l2/E_q
  target and requires controlling signs across all shifts (or averaging
  over shifts/characters via character orthogonality/Type III).
