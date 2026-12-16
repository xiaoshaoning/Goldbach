# Larger uniform AC2 finite diagnostic: q <= 12, T <= 100

`scripts/ac2_uniform_probe.py` extends the AC2 finite checks to
- every modulus q=2..12 (prime and composite),
- all phi(q) Dirichlet characters modulo q (generated from the unit-group
  decomposition of (Z/q)^x; 45 characters total),
- zero heights |Im s| <= T with T cuts 25, 50, 100,
- log x in {10, 100}.

It evaluates
\[
 F_{q,a}(x,T)=\sum_{\chi_1,\chi_2\bmod q}
 \overline{\chi_1(a)}\chi_2(a)\sum_{\gamma_1,\gamma_2,|\gamma|\le T}
 \frac{4}{4+(\gamma_1-\gamma_2)^2}x^{i(\gamma_1-\gamma_2)} .
\]
Zeros on Re(s)=1/2 are located by mpmath (dps=10, step=0.5, findroot
tol=1e-7); real characters use positive zeros mirrored, conjugate
characters reuse negation symmetry.  Runtime ~4 min.  Finite diagnostic
only; zeros are assumed/numerically found on the critical line, no proof.

## Results at T=100

| q | phi | max/(phi*T), logx=10 | max/(phi*T), logx=100 | offF2/(T^2 log^2(qT)), logx=10 | logx=100 |
|---|---:|---:|---:|---:|---:|
| 2  | 1  | 0.630 | 0.677 | 0.00000 | 0.00000 |
| 3  | 2  | 0.917 | 0.956 | 0.00048 | 0.00037 |
| 4  | 2  | 0.891 | 0.839 | 0.00052 | 0.00011 |
| 5  | 4  | 1.190 | 1.112 | 0.00292 | 0.00486 |
| 6  | 2  | 0.917 | 0.956 | 0.00038 | 0.00029 |
| 7  | 6  | 1.391 | 1.521 | 0.01443 | 0.01739 |
| 8  | 4  | 1.141 | 1.036 | 0.00217 | 0.00215 |
| 9  | 6  | 1.294 | 1.231 | 0.01252 | 0.02092 |
| 10 | 4  | 1.162 | 1.158 | 0.00230 | 0.00449 |
| 11 | 10 | 1.324 | 1.268 | 0.02471 | 0.02773 |
| 12 | 4  | 1.051 | 1.266 | 0.00134 | 0.00850 |

Sums over q<=12 at T=100:
- logx=10:  sum_max=5361.15, sum_avgabs=4326.31, Q^2 T=14400,
  sum_max/(Q^2T)=0.3723, sum_avgabs/(Q^2T)=0.3004;
- logx=100: sum_max=5366.19, sum_avgabs=4436.35,
  sum_max/(Q^2T)=0.3727, sum_avgabs/(Q^2T)=0.3081.

Other normalized quantities:
- max/avg at T=100 stays <=1.40 (largest q=7, 1.398 for logx=10; q=3,
  1.417 at T=25 logx=100; q=11, 2.175 at T=25 logx=100, decreasing to
  1.232 at T=100);
- off-diagonal Frobenius energy ratio stays <=0.028 over q<=12, T<=100;
- crude unit-interval zero count would give a factor phi(q)^2, consistent
  with the fixed/small-q special case; the observed normalized max stays
  O(1) in this range.

## Caveats

- Not a uniform proof: q<=12 is far below x^{1-eps}, T=100 finite, zeros
  computed numerically, mpmath Dirichlet L evaluation for nonprimitive
  characters may use conductor q; critical-line zeros for characters
  induced by lower conductor coincide up to off-line Euler factors
  (e.g. q=6 matches q=3).
- Does not test growing Q, composite q beyond 12, or the full
  q<=Q<=x^{1-eps}/max_a theorem.
