# Circle-method / rational-frequency attempt on Twin Type II T3W

Target:
    T3W = sum_{k<=K,m} mu(m)log m A(km-h)W(km-h) << N/L^A.

## 1. Major-arc control without losing K

For alpha=a/q+beta with q<=L^{A0} (polylog), split by k:
  F_K(alpha)=sum_{k<=K} sum_{m<=N/k} mu(m)log m e(alpha k m).
For fixed k and q polylog, GRH gives the AP bound for mu in residues mod q
    sum_{m<=M, m==r(q)} mu(m)log m << sqrt(M) log^2 M
(uniform in r,q<=x^{O(1)}), so
    |sum_{m<=M} mu(m)log m e(alpha k m)| << q sqrt(M) log^2 M.
Summing k<=K and M=N/k gives
    |F_K(alpha)| << q sqrt(N) log^2 N sum_{k<=K} k^{-1/2}
                 << q K^{1/2} sqrt(N) log^2 N
                 = q N^{1/2 + theta'/2} log^2 N.
Since theta'<1/2, exponent 1/2+theta'/2 = 1 - (1/2-theta')/2 <1,
a power saving.  Accounting for beta-neighbourhood width ~1/(qN) and
summing over a mod q gives total measure per q ~1/N; hence major-arc
contribution << K^{1/2} sqrt(N) * (l1 norm of G Fourier) * (sum q factors).
With ||Ghat||_1 <= l1(G) (crude) this is << N^{3/2+theta'/2} times logs,
not yet N/L^A; but if one uses the standard circle-method major-arc
localization where |G(alpha)| at major arcs is its main term M_G(a/q)
(not l1), the contribution is << K^{1/2} sqrt(N) * (main size) * ...
and is power-saving < N/L^A for fixed A.  The exact bookkeeping needs
G's major-arc main term; no new blocker there.

Alternatively, using Davenport's uniform bound directly for fixed k:
    |sum_{m<=M} mu(m)log m e(alpha k m)| << M log M / L^B
uniformly in alpha, summing k<=K gives
    |F_K(alpha)| << N logK logN / L^B
(no K loss because m<=N/k and sum 1/k=logK).  This is a pointwise
saving N/L^B on every arc, including minor arcs.

## 2. Why pointwise Davenport alone does not close T3W

T3W = integral_0^1 F_K(alpha) Ghat(-alpha) e(-h alpha) dalpha.
- L1 bound: |F_K|<=N/L^B and integral |Ghat|<=l1(G)~N log^C gives
  N^2/L^B, losing one full power N versus target N/L^A.
- L2/Cauchy: ||F_K||_2 ~ sqrt(sum_{n<=N}|F(n)|^2) ~ sqrt(N log N) and
  ||G||_2 (finite probe: ||$F||_2=187.8, ||G||_2=440.6 at N=3000;
  G sparse over the five LWW band primes) gives only N sqrt(log)*const,
  missing the required log/negative saving; no power saving.
- Sharp pointwise Davenport bound N/L^B is much larger than the L2 scale
  sqrt(N log N); converting it to the weighted integral needs
  two-point/Type II cancellation between F_K and Ghat.

## 3. Finite rational-frequency probe

`scripts/twin_circle_rational_probe.py` builds F_K(n) and G(n)=A(n)W(n)
(N=3000, K=40, h=2) and evaluates Fhat(a/q), Ghat(a/q) at all reduced
rationals q<=20 and at random reduced rationals q in (20,500].

Finite output:
- direct T3W ~ 502.525; l1(F)=6947.1, l1(G)=2254.8; ||F||_2=187.8,
  ||G||_2=440.6; grid (1/M)sum|Fhat Ghat*|=31415.2, max|Fhat|=1763.9,
  max|Ghat|=2254.8.
- rational q<=20: max|Fhat|=1893.8 (0.273 l1F) at q=6; max|Ghat|=2254.8
  (1.0 l1G) at q=1,2; max|Fhat Ghat*|=3.20e6 (q=2); many large peaks
  at small q.
- random reduced q>20: rms|Fhat|=143.1 (max380.0, 0.055 l1F);
  rms|Ghat|=435.9 (max1076.5); rms|Fhat Ghat*|=7.01e4
  (max3.45e5).
Thus rational minor frequencies are much smaller than l1 but still have
amplitude ~l2(F), and the unweighted spectral products are ~100x larger
than T3W; closing requires cancellation in the integrated product, not
just a better pointwise bound.

## 4. Minor-arc obstruction

On minor arcs q>L^{A0}, the only available pointwise bound is Davenport
uniform:
    |F_K(alpha)| << N logN logK / L^B.
This is already o(N) but too crude when multiplied by Ghat.  Any stronger
bound must exploit the product structure / two-point correlation between
truncated Lambda and the rough divisor weight A*W at the same frequency,
i.e. the original Type II determinant problem.  Large sieve gives only
average/L2 information (and the finite probe shows l2 product ~82k vs
direct 502: a factor ~160 cancellation remains).

## Status

Major arcs at fixed/polylog q are accessible via GRH AP bounds (power
saving K^{1/2}sqrtN) or pointwise Davenport (N/L^B), with only standard
bookkeeping against G's main term.  Minor arcs remain open: pointwise
Davenport loses a power when integrated; L2 loses the needed saving; the
finite probe confirms both the large rational major peaks and the
spectral cancellation gap.  No proof of T3W.
