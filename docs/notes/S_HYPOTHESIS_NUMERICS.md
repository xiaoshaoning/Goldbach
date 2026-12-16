# Li--Liu S-side numerics: ||T_N|| / S(N) (recorded 2026-12-15)

Since R is claimed false at arbitrary large N (docs/notes/LITERATURE_2026.md), the
relevant spectral quantity is the S-side one.  Finite-model values of ||T_N||
(Nystrom on the two boundary lines; scripts settle6006.py / a1_ops.py):

| N | grid (T,dt) | S(N) | ||T_N|| | Lambda_N | ||T||/Lambda_N | ||T||/S(N) | Lambda_N/S(N) |
|---|---|---|---|---|---|---|---|
| 210 | 10, 1/2 | 4.2250 | 1.4300 | 1.7538 | 0.815 | 0.3385 | 0.4151 |
| 2310 | 10, 1/4 | 4.6945 | 0.7420 | 0.9717 | 0.764 | 0.1581 | 0.2070 |
| 6006 | 20, 1/16 (settled) | 3.8409 | 0.6605 | 0.6490 | 1.018 | 0.1720 | 0.1690 |
| 30030 | 10, 1/4 | 5.1213 | 0.3350 | 0.4323 | 0.775 | 0.0654 | 0.0844 |
| 39270 | 10, 1/4 | 5.0074 | 0.3703 | 0.3885 | 0.953 | 0.0739 | 0.0776 |
| 43890 | 8, 1/2 | 4.9706 | 0.2816 | 0.3719 | 0.757 | 0.0567 | 0.0748 |
| 46410 | 10, 1/4 | 4.9164 | 0.2871 | 0.3625 | 0.792 | 0.0584 | 0.0737 |
| 510510 | 20, 1/8 | 5.4627 | 0.1225 | 0.1559 | 0.786 | 0.0224 | 0.0285 |

Definitions: S(N) = singular_series(N); Lambda_N = sqrt(S(N) log^3 N / N).

New runs: N=39270, 43890, 46410 via `scripts/settle6006.py N T dt PL` (N=43890
with coarse T=8, dt=1/2; the others T=10, dt=1/4, PL=5e5).  N=60060 fails because
60060 = 2^2 * 15015 is not squarefree (znchars raises ValueError, as designed).

N=510510 (squarefree = 2*3*5*7*11*13*17, phi=92160, |E|=46080): now runnable
after replacing the explicit |E| x phi character table in `gram_z.OddChars`
(~68 GB) by a multidimensional FFT over prod_p Z/(p-1) (same g values checked
against the old table for N=30,210).  Results (PL=300000, accurate E1 tail):

| T | dt | S(N) | ||T_N|| | Lambda_N | ||T||/Lambda_N | ||T||/S(N) |
|---|---|---|---|---|---|---|
| 8 | 1/2 | 5.4627 | 0.16156 | 0.15587 | 1.037 | 0.0296 |
| 8 | 1/4 | 5.4627 | 0.13538 | 0.15587 | 0.869 | 0.0248 |
| 20 | 1/4 | 5.4627 | 0.13839 | 0.15587 | 0.888 | 0.0253 |
| 20 | 1/8 | 5.4627 | 0.12248 | 0.15587 | 0.786 | 0.0224 |
| 20 | 1/16 | 5.4627 | 0.12235 | 0.15587 | 0.785 | 0.0224 |

The grid is dt-converged at T=20: dt=1/8 gives ratio 0.78578 and dt=1/16
gives 0.78495 (||P|| 16.8833 vs 16.8807, ||T|| 0.12248 vs 0.12235), so the
earlier drift was a dt artifact; T=40 was not run for 510510 (for N=30030
the paper's fine grid T=40, dt=1/16 was needed).  Consistent with the pattern
above: coarse dt=1/2 overestimates, and refined grids sit below the threshold
(0.785-0.89).  ||T||/S(N) at 510510 is 0.0224, continuing the decrease;
Lambda_N/S(N)=0.0285.

Observations:
- ||T_N||/Lambda_N stays in 0.76--1.02; no decay with N; 6006 is isolated above 1
  but 39270 comes close (0.953).  R is numerically tight/failing, consistent with
  the 2026 claim that R fails at arbitrarily large even N.
- ||T_N||/S(N) decreases from 0.34 to about 0.06 over N=210..46410, tracking
  Lambda_N/S(N) = sqrt(log^3 N/(N S(N))) within a factor 0.75--1.02.
- So these finite models are consistent with an S-type statement
  ||T_N|| = o(S(N)); they give no evidence for or against the claimed equivalence
  "S for some h <=> ||T_N||/S(N) -> 0".  A proof of ||T_N|| <= Lambda_N (R) is
  dead in view of the 2026 counterexample claims; the surviving analytic target
  is S.
- Cross-check with the 2026 literature (LITERATURE_2026.md): Meng certifies with
  interval arithmetic ||T_N|| > delta_N at N=2^15..2^18 (our 39270 is between
  those scales and has ratio 0.953), and proves that S implies the Hardy--Littlewood
  asymptotic for prime pairs (p,p+N).  Thus S is not a weaker goal than Goldbach;
  it also implies a parity-barrier problem.
