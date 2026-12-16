# Decomposition of C_q by character-pair offset

Write `C_q=E_q-D_q` and group terms by offset `d=j-i` in the character
index:
\[
 C_q=\sum_{d\ne0}T_d,\qquad
 T_d=\sum_{s\ne0}\sum_i K_{i,i+s}\overline{K_{i+d,i+d+s}} .
\]
`T_{-d}=\overline{T_d}`; the table reports the real sum `C_q` and
concentration of `Re(T_d)`.

`scripts/ac2_c_interference_probe.py` (cached q=43,47,53, T=100):

| logx | q | C/(phi^2 T) | top1 d frac | top5 d frac | effective d |
|---:|---:|---:|---:|---:|---:|
| 25 | 43 | 3.641 | 0.044 | 0.211 | 32.6 |
| 25 | 47 | 2.553 | 0.062 | 0.259 | 29.0 |
| 25 | 53 | 4.262 | 0.046 | 0.225 | 33.8 |
| 100 | 43 | 2.203 | 0.071 | 0.319 | 25.2 |
| 100 | 47 | 0.928 | 0.073 | 0.270 | 29.2 |
| 100 | 53 | 2.111 | 0.037 | 0.175 | 39.0 |

Findings:
- C_q is spread across many character-pair offsets: top single offset
  contributes only 4-7%, top five 18-32%, effective offsets ~25-39
  (about 60-75% of phi(q)-1).
- No sparse-offset or special-conjugate-pair reduction is available.
- The cross-shift interference C_q is genuinely collective; proving
  E_q << phi^2 T log^C requires an averaged multi-offset/character
  orthogonality estimate, analogous to the Type III core.
