# Farey-averaged second moment of twisted Möbius sums

## Target and finite probe

For rational frequencies `a/q`, define
`S_mu(a/q;Y)=sum_{n<=Y} mu(n) e(a n/q)`.
`twisted_mu_farey_moment_probe.py` computes via FFT, for `Y=20000`,
\[
  A(Q)=\sum_{q\le Q}\sum_{\substack{1\le a\le q\\(a,q)=1}}
        |S_\mu(a/q;Y)|^2 .
\]
Finite results:
```
Q    A(Q)          A/(Q^2 Y)   #fractions
 50   9.6148e6      0.1923       773
100   3.6376e7      0.1819      3043
200   1.4847e8      0.1856     12231
400   5.9665e8      0.1865     48677
```
`A(Q)/(Q^2 Y)` stabilizes near `0.185-0.186`.

## Diagonal main term

Averaging over reduced residues modulo `q` gives Ramanujan sums:
\[
  A(Q)=\sum_{n,m\le Y}\mu(n)\mu(m)
       \sum_{q\le Q} c_q(n-m).
\]
The diagonal `n=m` contribution is
\[
  D(Q)= \sum_{n\le Y}\mu(n)^2 \sum_{q\le Q}\varphi(q)
  \sim \Bigl(\frac{6}{\pi^2}Y\Bigr)
          \Bigl(\frac{3}{\pi^2}Q^2\Bigr)
  = \frac{18}{\pi^4}\,Q^2 Y.
\]
Numerically `18/pi^4 = 0.184779...`, matching the observed
`A/(Q^2 Y)≈0.182-0.187` within finite-size/error effects!  Thus the
Farey-averaged second moment is essentially **diagonal** in the tested
range; off-diagonal terms are tiny.

## What this suggests for the minor-arc / averaged route

The finite data support the averaged asymptotic
\[
  A(Q)=\frac{18}{\pi^4}Q^2Y + \operatorname{Err}(Q,Y),
\]
with an off-diagonal error that is very small empirically.  An averaged
minor-arc theorem would need a bound
\[
  |\operatorname{Err}(Q,Y)|
    \ll \frac{Q^2 Y}{(\log Y)^A}
\]
uniformly for `Q <= Y^{θ'}` (and with the relevant test weights).
This is a **Barban–Davenport–Halberstam/Farey large-sieve type**
second-moment statement for Möbius additive twists, not a pointwise
Davenport bound.  If proved, it can replace pointwise twisted-mu bounds
in the circle-method major/minor arc decomposition and feed the QY
residual estimate.

## Obstruction

The off-diagonal expansion
\[
  \operatorname{Err}(Q,Y)
  =\sum_{n\ne m\le Y}\mu(n)\mu(m)
    \sum_{q\le Q} c_q(n-m)
\]
still involves Möbius correlations and Ramanujan sums over growing
moduli.  Standard Farey large sieve / BDHT controls only diagonal/
variance terms or requires a prime/μ correlation input.  No proof of the
uniform `Q<=Y^{θ'}` error bound is available; this is the concrete
analytic target identified by the finite Farey probe.
