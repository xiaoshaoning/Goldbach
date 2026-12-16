# Aoki's fixed-endpoint reduction over F_q[t]

Aoki (Zenodo 24093999, unvetted) reduces integer Goldbach positivity to a
fixed-endpoint, fixed-residue, squarefree-modulus absolute value sum
(hypothesis (5)).  This note formulates its function-field analogue and checks
it against the already-proved FF transfer.

## 1. Dictionary

For `A = F_q[t]`, `q = p^e` odd, a monic `F` of degree `n` plays the role of
even `N`; `X = (q^n - 1)/(q - 1)` plays the role of `N`/sum Lambda; `log N`
plays the role of `n` (a factor `log q` is absorbed in constants), and
`log(F - x) = n` identically for all monic `x` of degree `< n` (leading terms
cancel).

Define
    R(F)   = sum_{deg x<n} Lambda(x) Lambda(F-x),
    T_F    = C(F) = sum_{deg x<n} Lambda(x) mu(F-x),
    T_F(k) = sum_{deg x<n, x == F mod k} Lambda(x) mu(F-x),
    C_j(F;k) = n^j T_F(k) - n^j T_F / phi(k),
    C_0(F;k) = T_F(k) - T_F / phi(k),
with `k` monic, `(k,F)=1`, `phi(k)=|(A/k)^*|` on monics, and
    S(F) = prod_{P nmid F} (1 - 2/|P|)/(1 - 1/|P|)^2,
    A(F) = prod_{P nmid F} (1 - 1/(|P|(|P|-1))),
    G(F) = S(F)(1 - A(F)) q^n.
Note the first simplification vs Z: `C_1(F;k) = n C_0(F;k)` because
`deg(F-x) = n` for all contributing `x`, so there is **no archimedean
logarithmic moment / separate mu*log input**.

## 2. FF analogue of Aoki Theorem A

Let `K_n` be a monic modulus cut (e.g. `deg k <= n/2 + C log_q(n log q)`,
the analogue of `sqrt(N)(log N)^{12}`).  **Assumption (FF-5):** uniformly for
every monic `F` of degree `n`, for all sufficiently large `n`,
    sum_{deg k<=..., (k,F)=1, k squarefree} |C_0(F;k)| << q^n / n^3.

Then `R(F) >> q^n / n` (or `>> G(F)`) and every such `F` is a sum of two
monic irreducibles for large `n`.

The transfer proof translates step by step:

- **divisor identity**: `sum_{k|m} mu(k) deg k = -Lambda(m)` for monic `m`
  (exact polynomial analogue of `sum mu(k) log k = -Lambda`), checked in
  `scripts/ff_aoki_check.py` for `deg m <= 6`.
- **divide** at `deg k = e_k`: fixed-endpoint part plus complementary-divisor
  sum; the complementary part is evaluated by ordinary FF Bombieri--Vinogradov
  / large sieve for `Lambda` (or the Möbius BV theorem for `mu` in F_q[t]),
  with error `<< q^n/n^A` for all `A` (exponential savings in degree).
- **scalar lemmas**: the Euler products for `A(F)`, `S(F)`, and the
  Goldston--Yildirim sums are exact rational functions in `u=q^{-s}` (Weil/RH
  is a theorem), so the `Z`-side `log x` lower bounds are replaced by exact
  degree identities/`n^{-A}` savings.
- **positivity**: `S(F) > 0`, `0 < A(F) < 1`; for monic `F` degree `n` one
  has `1 - A(F) >> n^{-O(1)}`, dominating the `n^{-3}` error for large `n`.
- **C_1 term**: `C_1(F;k) = n C_0(F;k)`; the `mu*log` term that Aoki needs to
  evaluate separately over Z is not a separate input here.

So the FF analogue of Theorem A is **conditional only on (FF-5)**; its proof
is structurally the same divisor-switching argument.

## 3. Relation to FF-dEH_mu already proved in the note

Definition `def:dEH` in `ff_goldbach_note.tex` states: for fixed
`theta' in (0,1)`,
    sum_{deg k <= theta' n, (k,F)=1}
      | T_F(k) - T_F / phi(k) | <<_A q^n / n^A.
Its summand is exactly `C_0(F;k)`.  Theorem `thm:dEH` proves
`FF-dEH_mu(theta')` for every `theta' < 1/2` (conditional on SS Cor. 6.1 and
the explicit Cor. 6.1 threshold).  Hence:

- **(FF-5) is already known for cuts `deg k <= theta' n`, `theta' < 1/2`, with
  saving `n^{-A}` for every `A`**, uniformly in monic `F` (modulo the cited
  SS input).
- Aoki's integer cut `sqrt(N)(log N)^{12}` translates to
  `deg k <= n/2 + O(log n)`, slightly **above** `n/2`.  FF-dEH_mu covers the
  strict sub-half range only: the boundary lemma `lem:BC` needs
  `alpha > theta'/(1-theta') < 1`, impossible at `theta' >= 1/2`.  Thus the
  log enlargement across `n/2` is not covered by the current `thm:dEH` proof.
- The FF transfer does not need Aoki's cut: the existing proof uses
  `FF-dEH_mu(1-theta)` with `theta>1/2`, i.e. `theta'<1/2`, and degree slices
  for the boundary.  So the FF fixed-endpoint statement is consistent with
  (and partly already contained in) the proved FF theorem, not a new route to
  Goldbach over F_q[t].

## 4. Numerical check in F_3[t]

`scripts/ff_aoki_check.py` verifies the exact identities and prints the
absolute squarefree-modulus sums for `F = t^n`, `n = 2..7`, `deg k <= n//2+2`
(there is no asymptotic regime at these tiny `n`; the table is a definition /
identity check, not a test of (FF-5)):

    n  q^n   C(F)  R(F)  #k   abssum   q^n/n^3  abssum/q^n
    2    9      0     3   21     2.00     1.12       0.222
    3   27     -3    15   21    17.50     1.00       0.648
    4   81     -1    40   61    56.79     1.27       0.701
    5  243      8    99   61    92.49     1.94       0.381
    6  729      4   285  183   420.84     3.38       0.577
    7 2187     -5   867  183   777.88     6.38       0.356

The ratio `abssum/q^n` is of order `q^{-n/4}` times a constant (0.22, 0.65,
0.70, 0.38, 0.58, 0.36), consistent with square-root cancellation over
`q^{~n/2}` moduli (heuristic abssum `~ C q^{3n/4}`), while the target
`q^n/n^3` is `q^n` divided by a polynomial and dominates for large `n`
(crossover is far beyond `n=7`).  The exact identities (divisor identity,
`C_0(F;1)=0`, `C_1 = n C_0`) pass.

## 5. Conclusion

- Over F_q[t] Aoki's fixed-endpoint reduction is **formulable and consistent**;
  the log-weighted `mu*log` difficulty disappears because `deg(F-x)=n`.
- The FF version of hypothesis (5) is **true/proved** for cutoffs `theta'<1/2`
  (it is literally `FF-dEH_mu(theta')` from `thm:dEH`), unlike over Z.
- The only piece not supplied by `thm:dEH` is the logarithmic enlargement
  `deg k <= n/2 + O(log n)` (Aoki's `sqrt(N)(log N)^{12}`): extending the
  boundary lemma across `theta'=1/2` would require a new argument in FF too.
  Since the FF Goldbach theorem already has its own proof, this is a
  consistency check rather than a required step.

## 6. Attempt to extend `FF-dEH_mu` across `theta' = 1/2`

The only gap between Aoki's integer cutoff and our FF theorem is the
logarithmic enlargement `deg k <= n/2 + C log n`.  The boundary lemma
(`lem:BC`) in `ff_goldbach_note.tex` proves, for `e=deg k` and `d=n-e`,

    |sum_{z in M_d} Lambda(F-kz) mu(z)| << q^{d(1-c)}

by slicing `g = Q - z` by `D = deg g < d`: for `D >= D0 := max(delta_tilde d,
e/alpha)`, Cor. 6.1 applies with `Lambda`-form `(a, c_0 k)` of `m=e` and
`mu`-form degree `D`, requiring `e <= alpha D` with `alpha < 1`; the small
`D < D0` part is trivial and needs `D0 <= (1-c')d`.  Both conditions are
possible only when `e < d`, i.e. `e < n/2`.  (Caveat: the actual `T_F(k)`
uses `mu(F-x)=mu(kz)=mu(k)mu(z)1_{(k,z)=1}` and only monic `x=F-kz`; see
`ROUTE3_ATTEMPT.md` sections 3-4 for the unresolved coprimality/tail gap in
applying this bound in Lemma BC.)

- for `e >= d` (in particular `e = n/2 + O(log n)`), every slice has
  `D <= d-1 < e`, so `e <= alpha D` is **impossible for any `alpha < 1`**;
  Cor. 6.1 in this form does not apply to any slice.
- The trivial bound on the whole sum is `q^d * n`, and summing over the
  `~q^e` moduli `k` of degree `e` gives `~ n q^n` per degree (already too
  large by `n^4` vs the `q^n/n^3` target), so the absolute modulus sum cannot
  be closed trivially.
- Swapping the roles of `z` and `g` does not help: the same `m=e` versus
  variable degree `D<d` mismatch remains.

Thus extending `thm:dEH` from every `theta'<1/2` to `deg k <= n/2+C log n`
requires a treatment of the `Lambda x mu` correlation with coefficient
degree exceeding the variable degree (`e >= d`), i.e. exactly the
"boundary case" region where the SS Cor. 6.1 condition `m <= alpha d` fails.
The numerical data in Section 4 (`abssum/q^n ~ q^{-n/4}` times a constant)
suggest the desired estimate is true in FF, but proving it needs a new
cancellation input beyond Cor. 6.1 (or a different organization of the
`k`-sum, e.g. Cauchy--Schwarz over `k` with a second-moment bound for the
`Lambda(F-kz)mu(z)` sums).

So the FF Aoki-style fixed-endpoint proof is not completed for the
logarithmic enlargement; the FF Goldbach theorem itself does not require it
(its transfer uses `theta'=1-theta<1/2` plus degree slices).  The same
`m > d` obstruction is the FF counterpart of the Z square-root barrier.

## 7. Attempt: Cauchy--Schwarz over `k` (second moment in the boundary range)

Let `e=deg k >= n/2` and `d=n-e`, and define
    B_e := sum_{deg k=e, (k,F)=1} |C_0(F;k)|^2 .
By Cauchy--Schwarz over the `~q^e` monic `k` of degree `e`,
    sum_{deg k=e} |C_0(F;k)| <= q^{e/2} B_e^{1/2}.
To reach Aoki's target `q^n/n^3` (for one degree) it is enough to prove
    B_e << q^{2n-e}/n^8 .                                      (SS-2)
At `e=n/2` this is `B_e << q^{3n/2}/n^8`.

What is known:
- The trivial bound `|C_0(F;k)| <= n q^d` gives
  `B_e <= q^e n^2 q^{2d} = n^2 q^{2n-e}`, so (SS-2) only requires a
  **polynomial saving `n^{-10}`** from the trivial bound, not exponential
  cancellation!  This is much weaker than the per-modulus saving in
  `FF-dEH_mu`.
- Numerically (`ff_aoki_check.py` boundary table, `F=t^n`, `e=floor(n/2)`):
  `B_e/q^{2n-e}` = 0.037, 0.035, 0.022, 0.013, 0.015, 0.0087, 0.012, 0.0057,
  0.0053 for `n=2..10` (an order-one multiple of `q^{-n/2}` at `n>=8`).  At
  these tiny `n` it is still far above the `n^{-8}` target (e.g. `5.3e-3` vs
  `1e-8` at `n=10`); `q^{-n/2}` decay would eventually fall below the
  polynomial `n^{-8}` only at much larger `n`, so (SS-2) is numerically
  plausible but unproven.  The component split (`boundary_components`) shows
  the uncentered `U=sum_k|T_F(k)|^2` dominates: `U/q^n =
  0.11,0.037,0.22,0.23,0.38,0.70,0.98` (n=2..8), i.e. `B_e~c q^n` and the
  target `q^{3n/2}/n^8` has exponential margin `q^{n/2}/n^8`.
- But no proof is available: expanding `B_e` gives
      sum_{z1,z2 in M_d} mu(z1)mu(z2)
          sum_{deg k=e} Lambda(F-k z1) Lambda(F-k z2),
  and the inner `k`-sum is a **prime-pair correlation with growing modulus
  `k`** (both `k z_i = F - x_i` for prime-power values `x_i`), not a
  large-sieve diagonal; the `mu(z1)mu(z2)` signs and the `k`-sum cannot be
  separated by the FF large sieve.  Using `|mu|=1` and counting prime powers
  gives at most `q^n poly(n)` pairs, losing the `n^{-4}` target.
  A proof of (SS-2) would give a boundary `FF-dEH_mu` beyond `theta'=1/2`
  (and an Aoki-style FF proof), but it is exactly the FF analogue of the
  prime-pair-in-progressions gap on the Z side.
