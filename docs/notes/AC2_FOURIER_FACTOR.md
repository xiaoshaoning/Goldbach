# Fourier factorization of the AC2 kernel: low-frequency localization

Exact identity (no 2pi factor):
\[
 w(d)=\frac{4}{4+d^2}
     =\int_{-\infty}^{\infty} e^{-2|\xi|}e^{i\xi d}\,d\xi .
\]
Define single-character zero sums
\[
 A_i(\xi)=\sum_{\gamma\in Z(\chi_i)}e^{i(L-\xi)\gamma}.
\]
Then
\[
 K_{i,j}=\int_{\mathbb R}e^{-2|\xi|}
          A_i(\xi)\overline{A_j(\xi)}\,d\xi,
\]
and
\[
 A_s=2\pi?\quad\text{(exact)}
 =\int_{\mathbb R}e^{-2|\xi|}
   \sum_i A_i(\xi)\overline{A_{i+s}(\xi)}\,d\xi,
\]
where the second formula has no extra factor (just the integral).

`scripts/ac2_fourier_factor_probe.py` validates the quadrature against
direct zero-pair K and tests frequency truncation `|xi|<=X`:
(cached q=43,47,53, T=100; logx=25/100; quadrature `dq=0.025`, Xmax=4)

- Direct vs quadrature relative error in K: ~6e-4 to 1.5e-3.
- `|xi|<=1` already gives `maxdev/(phiT)` within ~0-5% and `E_norm`
  within ~1%; `|xi|<=2` is effectively exact (e.g. q=53 logx=25:
  direct 1.125, X=1 1.001, X=2 1.119, X=4 1.124; E 3.409 vs 3.409).
- The tail `|xi|>2` is negligible numerically, reflecting the exponential
  weight `e^{-2|xi|}`.

Consequences:
- The four-zero pair kernel factorizes into an integral of products of
  **single-character zero sums** `A_i(xi)`.
- Only low frequencies `|xi| <= O(1)` contribute significantly; a rigorous
  proof needs explicit tail bounds for `|xi|>X` (trivially suppressed by
  `e^{-2X}` times zero counts).
- Potential analytic route: at fixed xi, `A_i(xi)` is a zero-weighted
  exponential sum for one character; try a large-sieve/character-
  orthogonality bound on `sum_i A_i(xi) conj(A_{i+s}(xi))`, then integrate
  against `e^{-2|xi|}` over |xi|<=O(1).

Correction: the Fourier weight is `e^{-2|xi|}` (integral equals
`4/(4+d^2)`), not `2*pi*e^{-2|xi|}`.

Finite diagnostic only; no proof.
