# Local Bernstein inequality and local averages at large L

`scripts/ac2_local_bernstein_longL.py` (q=43, T=100) evaluates shell kernels
on a local L-window of width `1/b` around centers L0 in
{1000, 10000, 50000, 100000}, and compares the local average with Ddiag.

| shell | Ddiag | worst max/(b*localavg) | localavg/Ddiag min | max |
|---|---:|---:|---:|---:|
| (0.5,1] | 8.35e4 | 1.031 | 0.967 | 1.066 |
| (1,2] | 9.09e4 | 0.523 | 0.965 | 1.047 |
| (2,4] | 4.75e4 | 0.257 | 0.983 | 1.072 |

Findings:
- The local Bernstein inequality
  `max_L |K_shell(L)|^2 <= ~1.03*b*localavg` holds with a small constant
  at large L for all tested shells.
- The local average (window width ~1/b) is within 7% of the phase-free
  zero-pair diagonal Ddiag at every tested large-L center.
- Combined with the earlier long-L random average (D_shell ~Ddiag within
  2.6%), the finite data support a proof architecture:
  1. shell K is bandlimited to |d|<=b;
  2. local Bernstein controls pointwise shell size by a local L2 average;
  3. local/Long-L averaging/equidistribution identifies the average with
     Ddiag, which zero-counting bounds by phi^2 T log^2.
- Remaining analytic gap: deterministic long-L equidistribution/local
  average bounds for zero-pair frequencies (including near-coincident
  differences) and uniformity in q/T.

Finite diagnostic only; no proof.
