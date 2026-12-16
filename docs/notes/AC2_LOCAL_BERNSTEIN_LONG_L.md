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

## Random-center local-average distribution (20 centers)

Extended `scripts/ac2_local_bernstein_longL.py` with `--nrandom`;
q=43, T=100, 20 centers uniform in [1000,100000], dl=0.05:

| shell | worst max/(b*localavg) | localavg/Ddiag min | max |
|---|---:|---:|---:|
| (0.5,1] | 1.068 | 0.967 | 1.222 |
| (1,2] | 0.523 | 0.944 | 1.113 |
| (2,4] | 0.263 | 0.929 | 1.098 |

The local Bernstein constant remains <=1.07, and local averages vary by
about -7% to +22% relative to Ddiag across large-L centers.  No large
sporadic local-average spike appears among 20 random centers; deterministic
uniform control of local averages remains the analytic gap.

## Moduli q=47,53

Same centers {1000,10000,50000,100000}, dl=0.05, shell (0.5,1]:
- q=47: worst max/(b*localavg)=1.041, localavg/Ddiag=0.969-1.025;
- q=53: worst max/(b*localavg)=1.039, localavg/Ddiag=1.016-1.072.

The local Bernstein constant and local-average/Ddiag stability persist
for q=47,53.

## q=53 shells (1,2] and (2,4]

Same large-L centers, dl=0.05:
- shell (1,2]: worst max/(b*localavg)=0.524, localavg/Ddiag=0.935-1.076;
- shell (2,4]: worst max/(b*localavg)=0.256, localavg/Ddiag=1.015-1.086.

All shells q=43,47,53 show Bernstein ratios <=~1.07 and local
averages within ~14% of Ddiag at large L.
