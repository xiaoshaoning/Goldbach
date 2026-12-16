# The common analytic blocker: second-moment / absolute-value sums over
# growing moduli of prime–Möbius correlations

Both remaining Z-side gaps and the FF boundary gap reduce to variants of one
estimate.  This note records the precise formulations, what divisor switching
gives, and why the absolute-value / second-moment versions are open.

## 1. The estimates

### Z side (Aoki's fixed-endpoint reduction)

For even `N`, `L=log N`, `C(N)=sum_{n<N} Lambda(n)mu(N-n)`, set
    C_0(N;k) = sum_{n<N, n==N (k)} Lambda(n)mu(N-n) - C(N)/phi(k).
Aoki (Zenodo 24093999, unvetted, audited conditionally) reduces Goldbach
positivity to either
    (Z1)  sum_{k<K, (k,N)=1, k squarefree} |C_0(N;k)| << N/L^3,
          K = sqrt(N) L^{12},
or its weaker variants:
    (Z2)  sup_{1<=t<=K} |sum_{k<t,(k,N)=1} mu(k) C_0(N;k)| << N/L^2,
    (Z3)  B_0(N,Q) := sum_{Q<k<=2Q, k<K} mu^2(k)|C_0(N;k)|^2
                        << N^2/(Q L^8)   (uniform dyadic Q<K).
Lee's manuscripts give only the **signed** sum `sum mu(k) C_0(N;k)` (E4) and a
no-go for low-support termwise BV extraction; (Z1)-(Z3) are open.

### FF side (Aoki cutoff beyond theta'=1/2)

For monic `F` of degree `n`, monic squarefree `k` of degree `e >= n/2`,
    C_0(F;k) = sum_{deg x<n, x==F(k)} Lambda(x)mu(F-x) - T_F/phi(k)
             = T_F(k) - T_F/phi(k).
For `theta'<1/2` this is exactly `FF-dEH_mu(theta')` (proved in
`ff_goldbach_note.tex` via SS Cor. 6.1).  The remaining boundary range needs
    (F1)  sum_{deg k=e} |C_0(F;k)| << q^n/n^3   (e <= n/2 + O(log n)),
or its Cauchy--Schwarz consequence
    (F2)  B_e := sum_{deg k=e} |C_0(F;k)|^2 << q^{2n-e}/n^8
for `e >= n/2`; trivial bound gives `n^2 q^{2n-e}`, so (F2) only needs a
polynomial saving `n^{-10}` over the trivial bound (no exponential
per-modulus cancellation).

## 2. Algebraic reduction (common form)

For `k` squarefree and `(k,F)=1`, with `x=F-kz` (FF) or `n=N-km` (Z),
    C_0 = sum_z Lambda(F-kz) mu(kz) - T_F/phi(k)  (FF),
    C_0 = sum_m Lambda(N-km) mu(km) - C(N)/phi(k)  (Z).
The divisor identities are
    sum_{k|m} mu(k) deg k = -Lambda(m)      (F_q[t]),
    sum_{k|m} mu(k) log k = -Lambda(m)      (Z).
Summing `C_0` against `mu(k) w(k)` **without absolute values** (divisor
switching) lets one interchange sums and replace the `k`-sum by the
complementary-divisor sum; this is Lee's E4 identity / Aoki Theorem 4.1 and
our FF Aoki proof.  The factorized identity works only because the weight
`mu(k)w(k)` is multiplicative/signed and the sum over `k` is linear.

The obstructions appear as soon as one takes:

- **Absolute values first**, as in (Z1)/(F1): the `mu(k)` sign is destroyed,
  so the divisor-switching identity `sum_{k|m}mu(k)deg k=-Lambda(m)` cannot be
  applied inside `|C_0|`.
- **Second moment / Cauchy--Schwarz**, as in (Z3)/(F2): expanding
  `|C_0|^2` gives
      sum_{z_1,z_2} mu(z_1)mu(z_2) sum_k Lambda(F-k z_1) Lambda(F-k z_2)
  (with distinct `mu(k)` conventions for Z/FF); the inner `k`-sum is a
  **prime-pair correlation with growing modulus `k`** (both `k z_i = F-x_i`
  or `N - n_i`).  The large sieve for primes in AP controls
  `sum_q |sum_{n==a}Lambda(n)|^2` (a diagonal), but the extra
  `mu(z_1)mu(z_2)` weights destroy the diagonal; no BDHT-type estimate is
  known for this twisted second moment.

## 3. Why the known tools stop at the halfway line

- **Sawin--Shusterman Cor. 6.1** (FF) applies to a `Lambda`-form
  `(a, c_0 k)` of degree `m=e` and `mu`-form degree `D`, requiring
  `m <= alpha D` (`alpha<1`).  For `e >= d=n-e`, every slice has `D<d<=e`,
  so the condition fails; there is no boundary version for `m >= D`.
- **Divisor switching** handles signed `sum mu(k)C_0(k)` but not
  `sum |C_0(k)|` or `sum |C_0|^2`.
- **Hughes/LWW** handle fixed-shift `Lambda x mu`/`mu x mu` correlations for
  fixed affine forms, not growing modulus `k ~ sqrt(N)` / coefficient degree
  `e ~ n/2`; the growing shift/orientation issue (`mu(N-p)`) and fixed-form
  normalisation remain.
- **GRH/Weil** gives individual square-root (or `q^{n/2}`) bounds; summing
  over the `q^e` / `N^{1/2}` moduli loses the required log saving (in Z)
  or the polynomial saving `n^{-10}` over trivial (i.e. `n^{-8}` in (F2)).

## 4. Numerical evidence (not proof)

`scripts/ff_aoki_check.py` for `F_3[t]`, `F=t^n`, `e=floor(n/2)`,
`n=2..10`:
    B_e/q^{2n-e} = 3.70e-2, 3.50e-2, 2.18e-2, 1.28e-2, 1.48e-2,
                   8.72e-3, 1.24e-2, 5.69e-3, 5.33e-3
(an order-one multiple of `q^{-n/2}` at `n>=8`).  The normalized target is
`n^{-8}` (a `n^{-10}` saving over the trivial `n^2 q^{2n-e}`), far smaller at
these small `n` (1e-8 at n=10), but `q^{-n/2}` decay would eventually beat it.
More precisely, `ff_aoki_check.py` decomposes `B_e = U + cross + cent`:
the uncentered piece `U = sum_k |T_F(k)|^2` dominates (`cent` is tiny;
`cross` modest), and `U/q^n = 0.11,0.037,0.22,0.23,0.38,0.70,0.98` for
`n=2..8` — i.e. `B_e ~ c q^n` with `c` of order one, far below the required
`q^{3n/2}/n^8`.  So (F2) has an enormous margin asymptotically; the issue is
not centering but proving any polynomial/exponential saving in the
growing-modulus prime-Möbius second moment `U`.

### Universality across q and F (`scripts/ff_universality.py`)

For `p=3` (`n<=8`) and `p=5` (`n<=7`), comparing `F=t^n`, `F=t^n+1` and 3
random monic `F` at each `n`, both `B_e/q^n` and `U_e/q^n` stay `O(1)`:
- `F_3`: `B/q^n` ranges roughly 0.11-1.58 across `n=2..8` samples
  (`n=8`: base 1.000, random 0.998-1.384; `U/q^n` 0.979, 0.985-1.246);
- `F_5`: `B/q^n` ranges roughly 0.04-0.81 (`n=7`: base 0.633, random
  0.567-0.806; `U/q^n` 0.621, 0.564-0.806).
Thus `B_e ~ c q^n` with `c` of order one is not an artifact of `F=t^n` or
of `q=3`; it persists across primes and monic endpoints.  Evidence only.

## 5. Routes one could try next

1. **Second moment with additive characters over `k`**: write
   `1_{k | (x-F)}` via divisors / use large sieve over `k`, and expand
   `Lambda = mu * deg`; check whether the `mu(z_i)` sums can be handled by
   the polynomial large sieve or by BV on the `mu` variable rather than the
   `Lambda` variable.
2. **Bilinear/Type I--II decomposition of `Lambda`** in (F1)/(Z1): after
   Mellin/Vaughan, the `k`-sum becomes a bilinear form in `z_1,z_2`; test
   whether the `k`-average of the bilinear phases has a diagonal main term.
3. **Function-field analogue of the `Z` second moment (Z3)**: attempted in
   `ROUTE3_ATTEMPT.md`.  The exact expansion leaves a degree-`e` divisor
   count of simultaneous congruences (no sign on `k`), so divisor switching
   does not apply; no factorisation found.  The attempt also exposed the
   monic-`x`/coprimality caveat in Lemma BC recorded there.
4. **New input beyond SS Cor. 6.1** for `m > D` (a boundary `Lambda x mu`
   linear-forms theorem); equivalently a "large-coefficient" version of
   Cor. 6.1.  This is the exact common blocker; no known mechanism.

No route above is currently proved.
