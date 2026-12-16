# The OpenAI two-point threshold: is A >= 1000 structural?

Source read: `refs/openai_two_point/final.pdf` (= `preprints/
Ordinary-two-point-correlations-of-multiplicative-functions-September-24-2026/
final.pdf` from github.com/openai/math, commit fd4aeeb2, 2026-09-24; text in
`refs/openai_two_point/final.txt`).  Section/equation numbers below are the
ones in the PDF.

Question: can the restriction `log h < 3 (log X)^{1/A}`, with `A >= 1000`
absolute, be improved (or bypassed) so as to cover the growing shift
`h = N` and growing modulus `k <= N^{theta'}` needed for the twisted
`EH_mu` input of Huang--Li/Cantarini?

**Verdict: no -- it is structural to this proof architecture.**  The
exponent `A` is pinned to be an absolute constant noticeably larger than 1
by the finite-residue-comparison step (Lemma 3.1), and the block-averaging
step (Proposition 8.4) turns `A` into the shift cap
`log h < 3(log X)^{1/A}`.  Even at the most optimistic value consistent with
the printed proof (`A > 22`), any shift growing polynomially in `X`
(`h = X^{theta'}`, in particular the target shift `h = N` with cutoff `X = N`)
is excluded; `A = 1`, the only exponent compatible with polynomial shifts, is
impossible inside the bounded-independence comparison because the `t`-wise
uniformity requirement `t ~ L^{C_1}` would demand an interval of length
`>= exp(t log X) >> X`.

## 1 Where the parameters come from

Fix `h, l >= 1`, `b in Z` (Section 2, p. 7).  The proof uses:

    A >= 1000,  L = (log X)^{1/A},  delta = 1/200,
    W >= 10 (chosen after C_3),  J = delta^{-1} log L/(6W),
    H_0 = e^{L^{1-delta}},  kappa = e^{-J},  K = e^{4J},
    Y_i = L^{1 - delta e^{-6W i}}  (0 <= i <= J),                 (2.1)

and the final saving is `e^{-J} <= exp(-(log X)^c)` with
`c = delta/(6 W A) > 0`, which beats every negative power of `log X`
(pp. 42-43, (8.14) and the display after it).

### 1.1 Lemma 3.1 (finite residue comparison) -- the source of A

The trace expansion produces a Boolean circuit of depth at most 20 and size
at most `exp(L^6)` in residue equalities (p. 26; Lemma 3.1 statement, p. 10).
Encoding a residue equality modulo `s <= e^L` by the first `B = L^{15}`
binary digits of `R_s/s + U_s`, and substituting truth-table DNFs, gives
depth at most 22 and size at most `exp(L^17)` (p. 11).  Braverman's theorem
[Bra10, Cor. 2] then needs `t`-wise independence with

    t >= (log(m/eps))^{C(d_0)},    d_0 = 22,  m = e^{L^{17}}, eps = e^{-L^{11}},
    i.e.   t = L^{C_1},  C_1 >= 17 C(22)  (an absolute constant).

Equidistribution of `t` selected residue coordinates over an interval `I`
is controlled by their product modulus `D <= l e^{tL}` (p. 8: each modulus is
`<= e^L`; the fixed modulus `l` contributes one more coordinate).  With
`|I| >= exp(L^{A/2})` the total-variation bound (3.3) is

    exp(2tL - L^{A/2}),                                           (3.3)

and summing the Fourier coefficients over the at most `(t+1) n_bit^t <=
exp(O(tL))` sets of size `<= t` gives the error quantity (3.4)

    q <= 2(t+1) exp(O(tL) - L^{A/2}),   required <= e^{-L^{11}}.   (3.4)

Since `L^{A/2} = (log X)^{1/2}` and `tL = L^{C_1+1} = (log X)^{(C_1+1)/A}`,
the condition is

    (C_1 + 1)/A < 1/2,   i.e.  A > 2(C_1 + 1),                    (3.4')

and also `A/2 > 11` from the target error `e^{-L^{11}}`.  The paper quotes
`A > C_1 + 20` (Lemma 3.1, p. 10-11) and `A >= 1000` (p. 42); our reading of
(3.3)-(3.4) gives `A > 2C_1 + 2`, so either a factor 2 is absorbed into their
`C_1` or the printed condition is slightly loose.  Either way `A` is an
absolute constant `>> 1`: even if `t` were bounded (impossible for bounded
independence at size `e^{L^{17}}` and error `e^{-L^{11}}`, which needs `t`
growing), requiring `q <= e^{-L^{11}}` in (3.4) already forces `A > 22`.

Modulus cap from the same lemma: `I` must beat `l e^{tL}`, so
`log l <= c L^{A/2}`, and the decoding error `2^{1-B} l <= e^{-L^{11}}`
(B = L^{15}, p. 10, (3.2)) forces `log l <= (log 2) L^{15} - L^{11}`.
For `A > 30`, `15/A < 1/2`, so the decoding bound dominates:

    log l <= O(L^{15}) = O((log X)^{15/A})   (sub-polynomial modulus).  (M)

### 1.2 Proposition 8.4 (block averaging) -- the source of the h cap

Blocks have `M = e^{103L}` sites; every edge displacement is
`r = h q d` with `log(qd) <= 100L + O(1)` by the bin definition (2.5), so

    R_L = h e^{100L+1}.                                            (p. 41)

The averaging argument needs `N = T_j >= M > R_L` (p. 42).  Now
`N = T_j ≍ X e^{-1}`, so:

    N >= M:  L^A - 1 >= 103 L  -- automatic for large L (all A >= 1);
    M > R_L: 103L > log h + 100L + 1

    <=>  log h < 3L - 1 = 3 (log X)^{1/A} - 1
    <=>  log X > ((log h + 1)/3)^A.                                  (H)

The constants 100 and 103 are arbitrary generous absolute numbers; the form
`log h < c L` with an absolute `c > 0` is what the method gives.

Other `h, l` dependences in Part I (PNT (2.2), thresholds "may depend on
fixed h, l, W") only require `log(lh)` to be tiny compared with
`exp(c L^{1-delta})`, which is weaker than (H) and (M).

## 2 What (H) and (M) allow

With `A >= 1000` literally:

| log X  | cap `3 (log X)^{1/1000} - 1` (so `log h < ...`) |
|---|---|
| 10^6   | 2.04  -> `h < 7.7` |
| 10^12  | 2.08  -> `h < 8.0` |
| 10^100 | 2.78  -> `h < 16.1` |

Equivalently, (H) says the threshold in `X` is doubly exponential in
`log h`:

| h | required `log X > ((log h + 1)/3)^A`, `A = 1000` |
|---|---|
| 2   | 10^-248 (vacuous) |
| 10  | 10^42 |
| 100 | 10^272 |
| 10^6 | 10^694 |
| 10^12 | 10^980 |

At the weakest value the printed proof permits (`A > 22`, from `q <=
e^{-L^{11}}` alone), at `log X = 10^100` one gets
`3 (log X)^{1/22} - 1 ~ 1.05e5`, still `h < exp(1.05e5)` versus `X = exp(10^100)`:
any polynomial shift `h = X^{theta'}` fails.

Admissible, by contrast: `h` fixed, `h = (log X)^M`, or any
`h <= exp(c (log X)^{1/A}) = exp(o(log X))` -- i.e. **sub-polynomial**
shifts only.  Likewise, by (M), admissible moduli are at most
`exp(O((log X)^{15/A})) = exp(o(log X))` -- sub-polynomial in `X`.

## 3 Why it is structural (not a constant to optimise)

1. **Polynomial shift needs `A = 1`.**  (H) reads
   `log h < 3 (log X)^{1/A}`.  For `h = X^{theta'}` this is
   `theta' log X < 3 (log X)^{1/A}`, i.e. `(log X)^{1 - 1/A} < 3/theta'`,
   impossible for `A > 1` as `X -> infinity`; only `A = 1` (`L = log X`)
   could work.
2. **`A = 1` breaks Lemma 3.1 regardless of constants.**  With `L = log X`
   and `t = L^{C_1}`, the product of `t` moduli is
   `e^{tL} = exp((log X)^{C_1+1}) >> X >= |I|`, so the total-variation
   bound (3.3) is `exp(2tL - L^{1/2}) = exp((log X)^{C_1+1} - ...)`, far
   larger than 1.  No choice of interval inside `[1, X]` can fix this;
   `t`-wise independence cannot be compared to integer averages at the
   cutoff scale when the moduli are polynomially large.
3. **Even ignoring Braverman, `A > 22` is forced** by the error target
   `q <= e^{-L^{11}}` in (3.4) (the marginal bound itself is
   `exp(2tL - L^{A/2})`), so `A` cannot be pushed down to 1+eps by a
   sharper bounded-independence exponent alone.
4. **Error-budget relaxation does not help.**  The `e^{-L^{11}}` target is
   very generous (final target is only `e^{-O(L^delta)}`), but relaxing it
   to `e^{-L^nu}` still leaves the `tL` factor in (3.4): one needs
   `L^{A/2} > 2tL = L^{C_1+1}` for any `nu`, i.e. `A > 2(C_1+1) >> 1`.
   The obstruction is the `tL` term versus `L^{A/2}`, not the size of `11`.
5. **The `h` cap is intrinsic to the block-edge geometry.**  Edges have
   displacement `h q d` with `log(qd)` up to `100L`, and the minimum block
   length `M = e^{103L}` is what absorbs the boundary/floor error (8.13).
   So the method can only see `h e^{O(L)} <= e^{O(L)}`, i.e. `log h = O(L)`.

This is the same shape as the other square-root/sub-polynomial barriers
recorded for this project (tensor cap `m <= X^{1/2-eps}` in
`BIG_THEOREM_TENSOR.md`, and the `phi(q)^alpha` loss in the pair-correlation
route): the architecture caps a growing parameter at `exp(o(log X))`.

## 4 Consequence for the Z-side target (twisted EH_mu)

The Huang--Li/Cantarini input needs, at scale `N`,

    sum_{k <= N^{theta'}} max_a | sum_{x == N mod k} Lambda(x) mu(N-x)
        - (1/phi(k)) sum_x Lambda(x) mu(N-x) | << N / log^A N.

Even the `k = 1` average term `T_F = sum_{x<N} Lambda(x) mu(N-x)` has
shift `h = N` at cutoff `X = N` (so `log h = log X`), violating (H) for
every `A > 1`; the `k`-sum has modulus up to `N^{theta'}` with
`log k = theta' log X`, violating (M).  Both are excluded structurally, not
because of ineffective constants.

What would be needed to go beyond:
- a way to compare integer and product residue laws without `t`-wise
  independence (e.g. a long-interval equidistribution/ergodic input), which
  would reduce `A` toward 1 but is not available; or
- a completely different architecture for the growing-shift correlation.

The only cited route that allows growing coefficients at all is
Tao--Teräväinen [TT26] (arXiv:2512.01739v2), cited on p. 5 of the OpenAI
paper as giving logarithmic savings "with coefficients allowed to grow
slowly, outside a quantitatively controlled exceptional set of scales".
It is not a substitute for our transfer: Huang--Li/Cantarini need the bound
at **every** cutoff `N` (every sufficiently large even `N`), whereas an
exceptional set of scales leaves Goldbach open on that set.

## 5 Status

- The `A >= 1000` / `log h < e^{3L-1}` obstruction of
  `LITERATURE_2026.md` sec. 5 is structural for the OpenAI Part I
  architecture; recorded here as a closed sub-question.
- The numerical and Lean baselines are unchanged; no enforcer script is
  affected.
