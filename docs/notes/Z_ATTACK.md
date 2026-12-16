# Attacking EH_Λ(θ>1/2) / linear-forms-in-μ / twisted-EH_μ over Z
# by following the function-field proofs (2026-12-15)

## 1. EH_Λ(θ > 1/2) over Z <- FF: Bagshaw Thm 2.6 / Sawin Thm 1.9

FF ingredients, as used in Sawin-Shusterman Sec. 5-6 and Bagshaw:
 (i)   algebraic model of mu in char p: mu(f) for f squarefree is the sign of the
       Frobenius permutation on the roots; by discriminant it equals a quadratic
       character of the discriminant.  For f = r + s^p the derivative is the
       derivative of r (independent of s), so s -> mu(r + s^p) is (up to a unit)
       an additive shift of a Dirichlet character in s (SS Lemma 3.2).
       "mimicking mu by a Dirichlet character on translation subspaces".
 (ii)  short character sums: Thm 1.4 / Cor 2.7  sum_{d(h)<t} chi(f+h) << q^{(1-beta)t}
       for t >= eta d(g), via vanishing cycles + Deligne (etale cohomology).
 (iii) mu-weighted inverse-character (Kloosterman) sums: Thm 1.8:
       sum mu(f) psi(f^-1) << |M|^{3/16+eps} X^{25/32}   (fct-field Fouvry-Michel;
       Vaughan identity + bilinear Kloosterman sums).
 (iv)  from (ii),(iii): large-sieve/level of distribution for mu to level ~1, and
       convolution Lambda = -1*(mu deg) -> Lambda in AP beyond 1/2 (Thm 1.9),
       averaged beyond 1/2 for all moduli (Bagshaw Thm 2.6).

What cannot follow over Z:
 (i)  There is no translation-invariant derivation on Z: the substitution
      f = r + s^p and "derivative independent of s" has no analogue.  In char 0 the
      arithmetic derivative / Buium delta_p does not commute with translation
      (examined in the 2026 "parity wall" note; Pellet-type formulas require a
      field of char p, or at least a derivation).
 (ii) no etale cohomology / Deligne weight bounds; the Z substitutes (Burgess,
      Weil's classical character sum bounds) have exponent 1/4, not close to 1/2 - c.
 (iii) Fouvry-Michel over Z gives weaker results; Bourgain-Garaev bilinear
      Kloosterman sums exist but only for restricted moduli.
 (iv) would be the Elliott-Halberstam conjecture itself -> circular.

What might still be attempted over Z: the Fourier-analytic half of Sawin-Shusterman
(Vaughan identity + large sieve) is formal; the missing ingredient is exactly the
"short character sum" bound (ii), which over Z is the parity barrier problem.
Alpoege's Stepanov-theta-lift mechanism is a single-sum (one variable) technology
and has not been extended to correlations of two multiplicative functions.

## 2. Linear-forms-in-mu over Z <- FF: SS Thm 4.5 / Cor 6.1

FF proof uses (i) Lemma 3.2 (mu on the subspace r+s^p = character), (ii) distribution
of derivatives: Prop 4.1 (fibre size of g', bound q^{-min{m, floor((d-1)/p)}}),
Prop 4.2-4.3 (counting g with a + gM = lambda A B^2), and Cor 2.7 short character sums.
Over Z nothing corresponds: the statement is a Chowla-type 2-point correlation of
mu with affine-linear forms.  Status update (2026): the ordinary two-point
Chowla conjecture for FIXED affine forms and fixed coefficients is now
resolved by OpenAI (2026-09-24) with an absolute log saving, and Lichtman
(arXiv:2611.28392) improves fixed shifts to X/(log X)^{1-eps}; but our input needs
Lambda x mu with GROWING shift and modulus and arbitrary log powers.  For the
shift and modulus caps of the OpenAI method (structural, A >= 1000) see
LITERATURE_2026.md sec. 5 and OPENAI_THRESHOLD.md.

## 3. Twisted EH_mu over Z <- FF-dEH_mu / dEH_mu^h

FF proof: algebraic substitution x = F - k z (diagonal) or x = a + k y (shift h)
followed by summing Cor 6.1 over degrees and moduli.  Formal part would transfer to
Z given 1 and 2; so its status over Z equals the status of 1 and 2 (open).

## Summary table

| Z input needed | FF counterpart | FF status | why it cannot transfer |
|---|---|---|---|
| EH_Λ(θ>1/2) | Bagshaw Thm 2.6, Sawin Thm 1.9 | theorem | needs mu->character on r+s^p, etale cohomology, FM-type mu-Kloosterman |
| linear forms in mu | SS Thm 4.5 / Cor 6.1 | theorem | needs derivative distribution + short char sums; over Z it is Chowla 2-point |
| twisted EH_mu (dEH, shifted) | FF-dEH_mu, FF-EH_mu^h | asymptotic Goldbach theorem; exact 75353 p^2 conditional (Lemma BC gap); twin 211540 p^2 | reduces to the two rows above |


## 4. Could the Alpoge/theta-lift mechanism be extended to products (Lambda*mu, mu*mu)?

What Alpoge's argument gives (from the 2026 expositions):
  one-sided bounds of square-root quality, on windows of scales, for Riesz means of
  von Mangoldt sums twisted by characters, via a Stepanov-type auxiliary determinant
  in which the "multiplicity" of the auxiliary function is supplied by a chain of
  ~sqrt(X) theta lifts between totally definite unitary groups over a CM field;
  the divisibility at inert primes comes from an invariant derivative D on CM
  elliptic curves (D^a theta(0)/Omega^a divisible by p^{...}); Landau's theorem turns
  it into a zero-free half-plane.

What our Z-side needs instead of a single Lambda-sum:
  a) averaged over moduli (Elliott-Halberstam beyond 1/2),
  b) two-point correlations like sum Lambda(n) mu(n+h) or mu(n) mu(n+h) (Chowla type),
  c) both are "products of two arithmetic functions", not a single sum.

What would have to be added to the theta-lift scheme:
 - an automorphic model whose period equals a TWO-point average: a lift carrying two
   insertions (or an L-value of a Rankin-Selberg type), not the single-variable
   von Mangoldt weight; no such construction is known over Z (in FF the two-point
   case is done via the Pellet/discriminant-character identity, which is what is
   missing over Z);
 - the Stepanov multiplicity argument produces a ONE-SIDED bound; correlations need
   two-sided cancellation (absolute values), so a sign control - the analogue of
   "Parseval iterated k times" in Alpoge's footnote - would need a new positivity or
   twist-reversal mechanism;
 - for EH (average over moduli) one would need uniform control of the auxiliary
   determinants as the modulus varies in a range of size N^{theta}, theta>1/2; the
   Alpoge proof is uniform only in the character/modulus range its window
   criterion handles (GRH-quality, not averaging).

Partial feasibility: the Alpoge method DOES produce individual (per-character)
bounds with power savings of square-root scale, hence a GRH-strength input - but
even GRH does not imply EH(theta>1/2) nor any two-point Chowla-type correlation,
so the missing averaging/correlation input would remain.
