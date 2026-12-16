# Note: N=6006 finite-model ratio settled; FF boundary-case test  (2026-12-15)

Scripts: `settle6006.py`, `ff_boundary_test.py`.  Also in `NOTES.md` §9.4.

## 1. `||T_N|| / Lambda_N` at N=6006 -> 1.017 (robust)

Finite model of the Li-Liu operator on the boundary lines; D via zeta-derivative formula,
K via `K_N(s,zbar)=S(N)(pi/N)^{s+zbar} P_N^Euler(s+zbar) zeta(1-s-zbar) X1(s) X1(zbar)`;
LP tail now `E1(w log P)` instead of the crude asymptotic (PL=5e5 matches PL=2e6 to 4
digits of the ratio: 1.0186 vs 1.0188).

| T | dt | \|\|T\|\| | ratio |
|---|---|---|
| 16 | 1/8  | 0.65848 | 1.0146 |
| 16 | 1/16 | 0.65784 | 1.0136 |
| 20 | 1/8  | 0.66122 | 1.0188 |
| 20 | 1/16 | 0.66046 | 1.0177 |

So ||T_6006|| = 0.660, Lambda_6006 = 0.649, ratio = 1.017 +/- 0.003.
Hypothesis R (`||T_N|| <= Lambda_N`) fails numerically at N=6006 by ~1.7%.
N=6006 < e^10 ~ 22026 is below the range where Li-Liu assert their theorem, so this
is not a contradiction; but R cannot be assumed to hold at every N.

## 2. FF boundary case of Sawin-Shusterman Cor. 6.1 - test (q=3, favourable)

Boundary case: `S = sum_{z in M_d} Lambda(F - k z) mu(z)` with `deg F = n`,
`deg k = e`, `d = n - e`;  then `a = F` has `deg a = m+d` (leading terms cancel), i.e.
exactly the case Cor. 6.1 (`deg a < m+d`) does not cover.

Mean `|S| / q^d` over 8 random coprime pairs `(F,k)`:

| d | e=1 | e=2 | e=3 | e=4 | e=5 |
|---|---|---|---|---|---|
| 5 | -- | 0.068 | 0.084 | -- | -- |
| 4 | 0.100 | 0.065 | 0.139 | 0.181 | -- |
| 3 | -- | 0.116 | 0.194 | 0.301 | 0.389 |

Clear cancellation in the boundary case: ratio shrinks with d, grows with e.
Numerically consistent with a boundary version of Cor. 6.1 (deg a <= m+d).
UPDATE (later 2026-12-15): the boundary case is now PROVED by the degree-slice
lemma (`BOUNDARY_GAP.md`, `scripts/bc_lemma_check.py`); this numerical test is
kept as an independent sanity check.
