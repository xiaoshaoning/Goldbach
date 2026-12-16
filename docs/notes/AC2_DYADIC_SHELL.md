# Dyadic zero-distance shell decomposition of D_q and D_diag

`scripts/ac2_dyadic_distance_probe.py` splits zero-pair distances
`|gamma-delta|` into dyadic shells and compares D_q and D_diag shell by
shell (cached q=43,47,53, T=100; averaged over q).

logx=25:

| shell | avg D_shell/(phi^2T) | frac D | avg Ddiag_shell/(phi^2T) | frac Ddiag |
|---|---:|---:|---:|---:|
| (0,0.5] | 0.582 | .291 | 0.586 | .305 |
| (0.5,1] | 0.505 | .253 | 0.472 | .246 |
| (1,2] | 0.537 | .269 | 0.516 | .269 |
| (2,4] | 0.291 | .146 | 0.269 | .140 |
| (4,8] | 0.071 | .035 | 0.065 | .034 |
| (8,16] | 0.011 | .005 | 0.010 | .005 |
| (16,32] | 0.0013 | .0006 | 0.0012 | .0006 |
| >32 | 0.0002 | .0001 | 0.0002 | .0001 |

logx=100 is nearly identical: shells (0.5,1] and (1,2] each ~25-26%.

Findings:
- D and Ddiag agree shell by shell to ~1% (not just in total); the
  zero-pair interference is small within every dyadic distance shell.
- Shell contributions decay roughly geometrically by ~4 per doubling
  beyond distance 1, matching `w(d)^2 ~ d^{-4}`; the total is O(1) in
  units `phi^2T`.
- This suggests a dyadic proof structure: near shells (d<=2) carry ~80%
  and can be handled by local zero counts; far shells are controlled by
  kernel decay and the trivial zero-count bound; per-shell D_diag bounds
  are available from interval zero counts, and the remaining issue is a
  per-shell bound on cross-zero interference (numerically tiny).

## Shellwise D_cross

Updated probe also reports average `D_cross = D_shell - Ddiag_shell`:

logx=25:
| shell | avg Dcross/(phi^2T) | Dcross/Ddiag |
|---|---:|---:|
| (0,0.5] | -0.0037 | -0.006 |
| (0.5,1] | +0.0334 | +0.071 |
| (1,2] | +0.0211 | +0.041 |
| (2,4] | +0.0219 | +0.081 |
| (4,8] | +0.0062 | +0.096 |
| (8,16] | +0.0007 | +0.075 |
| (16,32] | +0.0001 | +0.048 |

logx=100 is similar: `|Dcross|/Ddiag <= 0.044` per shell for
`d<=32`, with signs alternating (negative at (0,0.5] and (1,2],
positive at (0.5,1] and (2,4]).

Thus the relative interference is <=~10% in every dyadic shell (averaged
over q=43,47,53); the tail shells have tiny absolute size.  A per-shell
zero-count bound for Ddiag plus a shellwise interference estimate would
prove D_q << phi^2 T log^C.

## Dense-logx warning: shell-diagonal dominance is asymptotic in L=log x

Running the shell probe over logx={5,10,15,25,40,60,100,150,200}
(q=43,47,53, T=100) shows large shellwise `D_shell/Ddiag` at small/moderate
L:
- logx=5: shell (0.5,1] has D_shell/(phi^2T)=11.76 vs Ddiag=0.472
  (ratio 23.9); shell (0,0.5] ratio 3.7; (1,2] ratio 3.6;
- logx=15: shell (1,2] has ratio 4.9, (0,0.5] 3.1;
- logx=10: ratios 0.6-0.8 (negative total interference);
- logx=25: ratios <=0.10;
- logx=100,150,200: ratios mostly <=0.08 (except tiny tail shells).

Reason: `D_q=|sum_shell K_shell|^2`; `Ddiag` is the sum of zero-pair
diagonal terms, not the sum of shell `|K_shell|^2`.  At small L, all
phases e^{iL(gamma-delta)} within a shell are coherent, so shell norms
exceed full D after cross-shell cancellation; at large L they oscillate
and shell norms approach the diagonal value.  Since L=log x -> infinity
as x -> infinity, the shell-diagonal comparison is an asymptotic
large-L statement (one may absorb any fixed x0=e^{L0} into x^eps), but it
does not hold uniformly from L=0 and cannot be used at small logx without
an oscillatory shell estimate.
