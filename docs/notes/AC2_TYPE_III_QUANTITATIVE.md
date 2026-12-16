# Quantitative Type III estimate needed for AC2

## 1. Low-frequency Fourier + explicit formula

From the Fourier factorization (validated numerically to `<1e-3`):
\[
 K_{i,j}=\int_{\mathbb R}e^{-2|\xi|}
     A_i(\xi)\overline{A_j(\xi)}\,d\xi,
 \qquad
 A_i(\xi)=\sum_{\gamma\in Z_i}e^{i(L-\xi)\gamma},
\quad L=\log x.
\]
Only `|xi|<=O(1)` contributes (finite tail `e^{-2|xi|}`).

For a smooth cutoff in zero height (or after a Fejer/Gallagher smoothing
of the sharp T cutoff), the Weil explicit formula expresses `A_i(xi)` as
a weighted short prime sum near `n ~ e^L=x`, with character `chi_i` and
the Fourier transform of the zero cutoff truncated to width `~1/T` in
`log n`.  Thus at fixed `xi`:
\[
 A_i(\xi) = \text{archimedean/trivial terms}
   - \frac{1}{2\pi}\sum_{n\sim x}
       \frac{\Lambda(n)\chi_i(n)}{\sqrt n}
       W_\xi(\log n),
\]
where `W_xi` is supported in a window of width `O(1/T)` around `L-xi`.

Then
\[
 C_s(\xi)=\sum_i A_i(\xi)\overline{A_{i+s}(\xi)}
\]
expands into products of two prime sums.  Character orthogonality over `i`
imposes residue congruences; integrating `xi` and summing `s` (for `E_q`)
produces the usual four-prime product-congruence core with both prime
variables at comparable length and no smooth/short variable.

## 2. The needed quantitative estimate

A sufficient averaged Type III target is:

**(TIII-RMS)** uniformly for `Q<=x^{1-eps}`, `T>=x^{eps}`,
\[
 \sum_{q\le Q} E_q
  = \sum_{q\le Q}\sum_{s\ne0}|A_s(q)|^2
  \ll Q^3 T\log^C(qT).
\]
(Equivalently, per modulus `E_q<<phi(q)^2 T log^C(qT)` would suffice.)

After expanding `E_q` and applying character orthogonality, this is a
sum over four prime/`Lambda` variables constrained by the multiplicative
congruence `mr == ns (mod q)` (or the two-prime-pair form with residue
equality plus character twist), with both sides prime-weighted and a
short logarithmic window of width `O(1/T)`.

## 3. What standard tools lose

- **Large sieve/Bombieri-Vinogradov** for prime-character sums: bounds
  Type I/II sums (one smooth/short variable), but the symmetric four-prime
  Type III core has no smooth side.  Using Cauchy/large sieve in the
  character index loses a factor `~q` (or `Q` after summing moduli),
  giving `Q^3 T` instead of `Q^2 T` in the final AC2 sum.
- **Kuznetsov/spectral** can handle bilinear forms with Kloosterman
  phase `m+n` or `m+a^{-1}`; here the phase is the flat multiplicative
  congruence `mr==ns mod q`; converting to additive phase requires additive
  characters and leaves a two-prime bilinear Type III sum.
- **Vaughan identity** splits `Lambda` into Type I/II pieces plus a
  residual Type III piece with both variables prime-weighted; the residual
  is the same core.
- **Selberg/GPY/Maynard** gives upper bounds/averaged tuples; it does not
  control the fixed multiplicative congruence with a sign-sensitive
  fourth moment.
- **PSD/positivity** of K gives only trace bounds losing `phi`.
- **Random/CUE** predicts the correct scaling (`E/(phi^2 T)=O(1)`) and
  matches finite data, but does not prove a deterministic bound.
- **Function-field geometric Type III** is proven over `F_q[t]` via
  Frobenius/cohomology, but there is no corresponding finite-conductor
  trace for integer `Lambda`.
- **GRH/single-character zero bounds** control individual L-functions,
  not the averaged four-character product congruence.

## 4. Finite check of the needed scale

Cached data (q=29..53, T=5..100) give:
- `E_q/(phi^2 T)` average 1.4-5.2 (max <=10.1 even at T=5);
- `D_q` dominated by phase-free zero-pair diagonal `Ddiag`, which
  zero-counting bounds by `phi^2 T log^2`;
- the residual cross-zero/cross-shift terms are `O(phi^2 T)` in tested
  range but collective across dense frequencies/offsets.

Thus the exact quantitative gap is a proof of (TIII-RMS) / the shellwise
maximal estimate; no known analytic tool closes it, and the missing loss
is a polynomial factor of `q`/`Q` or lack of parity-breaking/cancellation
in the four-prime Type III congruence.

## Lean-verified conditional endpoint algebra

Added `ac2_conditional_endpoint_bound` in
`lean/Goldbach/AC2RatioBound.lean`: if
`E <= N^2 T L`, `M^2 <= K E`, and `K L <= T X^2` with `K,T,X>=0`, then
`M <= N T X`.  This formalizes the final algebraic combination of the RMS
target (`E ≤ φ² T L`) and the MGF/Gaussian maximum bound (`M² ≤ K E`,
`K=4C log φ`), leaving only the analytic inequalities `E≤...` and `KL≤TX²`
as external conditions.  Compiled successfully.

## Full conditional pointwise Lean theorem

Added `ac2_conditional_pointwise_bound` in `AC2RatioBound.lean`:
for `F : Fin N -> C`, `A0 : C`, nonnegative `K,T,L,X`, if
- `sum_a normSq(F a - A0) <= N^3 T L` (i.e. `E_q <= N^2 T L`),
- `N * normSq(F a - A0) <= K * sum_b normSq(F b - A0)` for all a
  (pointwise Gaussian/MGF bound `maxdev^2 <= K E_q`),
- `K * L <= T * X^2`,

then for every residue a,
\[
 \operatorname{normSq}(F_a-A_0) \le (N T X)^2 .
\]
Compiled successfully.  The two analytic inequalities (RMS sum bound and
MGF pointwise bound) remain external conditions; all algebraic combination
and parameter absorption are Lean-verified.
