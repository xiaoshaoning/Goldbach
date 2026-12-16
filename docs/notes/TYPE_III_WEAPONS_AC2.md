# Weapons for the primitive four-prime product-congruence core

After decomposition the core is a **Type III bilinear sum with both
prime/Λ variables of comparable length**:
\[
  \sum_{m\sim X,r\sim X}\Lambda(m)\Lambda(r)e(hmr/q)
\]
(or the four-variable version with a product congruence), with both
sides carrying prime weights and no short/smooth side.

## 1. Type I--II--III classification (historical sieve theory)

Apply a Vaughan identity to one of the `Lambda` factors.  The resulting
sums split into:
- Type I: one variable summed over a long interval with smooth/divisor
  coefficient;
- Type II: one variable has a short/smooth coefficient (bilinear
  structure);
- Type III: both variables carry non-smooth prime weights of comparable
  length.

Historical bounds (Bombieri--Vinogradov, BDHT, BFI, Fouvry--Iwaniec,
Zhang) control Type I and Type II (or averaged over moduli); the
remaining Type III sum is precisely where the parity barrier lives.
Our primitive core is Type III with no smooth/short side, so Vaughan
identity merely reproduces a residual Type III core.

## 2. Green--Tao--Ziegler linear equations in primes

Green--Tao/Green--Tao--Ziegler count solutions to systems of **additive
linear forms in the prime integer variables** using higher-order Fourier
analysis and pseudorandom majorants.  Our equation
\[
  mr\equiv ns\pmod q
\]
is multiplicative modulo `q`.  It becomes a linear equation only after
choosing discrete logs in `(Z/q)^x`, but the prime weights `Lambda(m)`
live on the integer `m`, not on its discrete-log exponent; the map
`m -> log_g m mod q-1` is not linear in `m`.  Thus Green--Tao linear
forms theory does not apply.

## 3. GPY/Maynard multidimensional sieve

GPY/Maynard weights give upper bounds for prime tuples/bounded gaps by
averaging over shifts and multidimensional sieve weights.  They can
handle averaged Type III patterns, but:
- our congruence is a fixed multiplicative relation `mr≡ns mod q`, not
  an averaged additive shift pattern;
- the product congruence couples all four variables multiplicatively;
- fixed `h`/two-prime parity remains for the primitive core.
No fixed-core bound results.

## 4. Circle method / Vinogradov mean value / decoupling

The core's additive-character expansion has phase `e(hmr/q)`, which is
bilinear with constant mixed Hessian; Vinogradov mean-value/decoupling
applies to one-variable polynomial moment curves, not this flat bilinear
phase.  Standard circle-method minor arcs reduce to the same Type III
bilinear prime sum; no minor-arc bound.

## 5. BFI/Fouvry--Iwaniec/Zhang dispersion

BFI/dispersion needs either:
- a Kloosterman phase `a+a^{-1}` (absent; product phase has no inverse),
- or one smooth/short variable to create bilinear separation (absent;
  both prime variables have comparable length),
- or averaging over an extra parameter/moduli (AC2 needs uniform
  `q≤x^{1-eps}`; only q-average might help, but the primitive core still
  has four prime weights and product congruence).
No direct Type III estimate.

## 6. Selberg/GPY parity barrier / parity-breaking

Selberg sieve gives upper bounds but loses oscillation; Chen-type
almost-prime weights break parity only when replacing one prime by a
product; Friedlander--Iwaniec parity-breaking uses special polynomial/
bilinear sequence structure absent here.  No weapon for a symmetric
four-prime Type III congruence.

## 7. Function-field / geometric

Over `F_q[t]`, Deligne/Weil/Katz--Laumon/Sawin--Shusterman do bound
polynomial/linear-form Type III sums via Frobenius cohomology.  Over
`Z`, there is no Frobenius trace for `Lambda` on integers; no transfer.

## Verdict

The primitive core is algebraically a **Type III bilinear sum** with
both sides prime-weighted and no inverse-Kloosterman/smooth variable.
Historical Type I--II methods do not touch it; Green--Tao linear-forms
theory kills only additive linear equations in the integer prime
variables (not multiplicative congruences); GPY/Maynard handles averaged
shift patterns but not the fixed product congruence; decoupling sees a
flat bilinear phase; BFI/dispersion needs a missing structural input.

Thus there is no known "weapon" for the primitive core; it is the
symmetric Type III parity barrier in another form.  The only proven
analogue remains the function-field geometric Type III bound, which does
not transfer to integer `Lambda`.
