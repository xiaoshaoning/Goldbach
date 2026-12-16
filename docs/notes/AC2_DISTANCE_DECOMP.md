# Zero-height separation decomposition of D_q and E_q

`scripts/ac2_distance_decomp_probe.py` truncates K to zero-pair separations
`|gamma-delta| <= d` and reports captured fractions of D_q and E_q (cached
q=43,47,53, T=100, logx=25/100).

| logx | q | D<=0.5 | D<=1 | D<=2 | D<=4 | D<=10 | E<=1 | E<=2 | E<=4 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 25 | 43 | .287 | .550 | .800 | .954 | 1.001 | .401 | .550 | .740 |
| 25 | 47 | .322 | .606 | .877 | .966 | .988 | .592 | .879 | 1.007 |
| 25 | 53 | .248 | .471 | .757 | .933 | .990 | .359 | .561 | .679 |
| 100 | 43 | .302 | .529 | .804 | .967 | 1.003 | .566 | .990 | .967 |
| 100 | 47 | .297 | .577 | .834 | .960 | 1.000 | .829 | .873 | .948 |
| 100 | 53 | .307 | .569 | .891 | .991 | .996 | .582 | .842 | 1.031 |

Findings:
- D and E are predominantly from nearby zero pairs: `d<=2` captures
  76-89% of D and 55-99% of E; `d<=4` captures 93-99% of D and 68-100% of E.
- A nontrivial 10-30% tail remains at distances 4-10 (kernel tail and many
  pairs), so one cannot truncate at a single fixed microscopic separation
  without a tail estimate; the Lorentzian decay `w(d)=4/(4+d²)` supplies
  summable tail weights.
- This is consistent with the kernel's positive-definiteness/Fourier
  localization and suggests a dyadic distance decomposition may be useful in
  a proof (near field by zero-counting/local statistics, far field by
  kernel decay and averaged pair counts).
