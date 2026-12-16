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

## Exact diagonal error probe (steps 1-5)

`twisted_mu_farey_error_probe.py` computes
`D(Q)=(sum mu^2)(sum_{q=2..Q} phi(q))` and `Err=A(Q)-D(Q)`:
- Y=10000, Q=39 (~Y^0.40): Err/D=0.0022; Q=83 (~Y^0.48): 0.0360;
- Y=20000, Q=52: Err/D=-0.0026; Q=116: -0.0012;
- Y=40000, Q=69: Err/D=-0.0592; Q=161: -0.0363.
`|Err|/(Q^2Y)` is 0.0002-0.011; sign varies with Y,Q.
Thus diagonal `D(Q)~18/pi^4 Q^2 Y` is robust up to a few percent in this
finite range, but the data do not yet establish a `log^{-A}` error
decay; the bounded relative error is at the percent level.

**Comparison with classical Farey large sieve.**
The standard large-sieve inequality gives
`A(Q) <= (Y + Q^2) sum mu(n)^2 ~ (Y+Q^2)Y`, which is only an
`O(Q^2Y)` upper bound and does not isolate or improve the diagonal
constant `18/pi^4 Q^2Y`.  It cannot produce the required
`Q^2Y/log^A Y` error without extra cancellation.

**Ramanujan-sum expansion.**
Expanding `A(Q)` in Ramanujan sums gives
\[
  \mathrm{Err}(Q,Y)
  =\sum_{h\ne0}\Bigl(\sum_{n\le Y}\mu(n)\mu(n+h)\Bigr)
    \Bigl(\sum_{q\le Q}c_q(h)\Bigr)
\]
(with boundary truncation).  Thus a uniform error bound would control
two-point Möbius correlations with Ramanujan weights over growing
moduli; this is a parity-sensitive object related to Chowla/BDHT for μ.
Elementary bounds on `c_q(h)` plus the large sieve give only the
constant-order `Q^2Y` bound; no log-saving proof is available.

**Connection to Twin Type II.**
If one proved
`Err(Q,Y)<<Q^2Y/log^A Y` uniformly for `Q<=Y^{θ'}` (`θ'<1/2`), it could
be inserted as the averaged minor-arc second moment in the circle-method
decomposition of `T3W`; combined with the explicit `S` main subspace and
residual signed cancellation it would bypass the pointwise Davenport/
`q^{1/2}` obstruction.  Still needed: the actual weighted test-function
form of the minor-arc sum and the parity-sensitive off-diagonal bound.

**Status / pivot.**  The finite Farey moment strongly supports diagonal
dominance, but proving the required off-diagonal error appears to
require a μ×μ Chowla/parity input (or stronger BDHT for μ).  We record
this as an obstruction and pivot away from finite Farey tuning unless a
new parity-breaking analytic idea is available.

## Averaged-Chowla applicability and Ramanujan weight bounds (steps 1-4)

**Step 1 (averaged two-point Chowla).**  The Farey error is
\[
  \mathrm{Err}(Q,Y)=\sum_{h\ne0} w_Q(h) C(h),\qquad
  C(h)=\sum_{n\le Y}\mu(n)\mu(n+h),
\]
with Ramanujan weight `w_Q(h)=sum_{q=2..Q} c_q(h)`.
Matomäki--Radziwiłł--Tao/Tao averaged Chowla gives bounds on
`sum_{h<=H}|C(h)|` (qualitative/logarithmic, or with some rate).
Even using the absolute bound with `sum_{h<=Y}|C(h)| <= Y^2/L^C` and
`mean |w_Q| ~ Q/3`, one gets only `~ Q Y^2/L^C`, whereas the target is
`Q^2 Y/L^A`.  Since `Q~Y^{0.48}`, the absolute bound loses an extra
factor `Y/Q ~ Y^{0.52}`; no fixed logarithmic power `C` can absorb it.
Averaged absolute Chowla therefore does not suffice; one needs
cancellation between `w_Q(h)` and `C(h)` (or a second-moment/weighted
Chowla estimate).

**Step 2 (Ramanujan weights).**  `farey_ramanujan_weight_probe.py`
computes for `Y=20000,Q=161`:
- `max |w_Q(h)| = 419` at `h=18720`, `max/Q = 2.602`;
- `rms |w_Q| = 80.29` (~0.50 Q), `mean |w_Q| = 55.79` (~0.35 Q).
Thus the weights are of typical size `Q` (not polynomial in Q), and
`max |w_Q| <= ~3Q` in this range.  The trivial triangle bound is
`Err <= max|w| * sum|C| ~ Q Y^2/L^C`, again short of `Q^2Y/L^A` by
`Y/Q`.

**Step 3 (truncation/short intervals).**  Splitting `h` into short
intervals does not change the dimensional shortfall: the absolute
averaged-Chowla bound over any `h`-range is still `~#h * Y /L^C` times
`w~Q`, while the required bound has an extra `1/Y`?  A Cauchy over `h`
would need a second moment `sum |C(h)|^2` (four-point Möbius
correlation), which is not available.  No proof obtained.

**Step 4 (decision).**  The averaged-Chowla route to the Farey error is
blocked by the weight-vs-error dimensional mismatch (`Y/Q` factor) and
the need for a second-moment/parity-sensitive estimate.  Record this
obstruction; pivot away from further Farey tuning unless a weighted
averaged-Chowla / four-point correlation theorem becomes available.
