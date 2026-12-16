# Operations to remove the AC2 incidence-complex obstructions

We attempt algebraic operations to eliminate the four obstructions:
degree shift +2, nonzero Euler characteristic, truncation boundary, and
prime-power nilpotence.

## 1. Koszul differential: degree +1 and prime powers

Replace the exterior generator `e_p` (with `T_p^2=0`) by a Koszul pair
`(e_p, x_p)` with `x_p` representing the valuation/prime-power variable
and differential
\[
  d(e_p)=(1-\chi(p)x_p)\,1,\qquad d(x_p)=0 .
\]
Then `d^2=0` by construction, degree increases by 1 (the `T_p` degree
problem is removed), and powers `x_p^k` represent prime powers `p^k`
with multiplicities (the exterior-square-zero obstruction is removed).
Locally, the twisted Euler factor is encoded by
`1-\chi(p)x_p p^{-s}`.

Limitations:
- The polynomial ring `Q[x_p]` is infinite-rank in each `x_p`; exterior
  `Lambda` is replaced by a symmetric/Koszul sector, still infinite.
- For a finite valuation cutoff `x_p^{M+1}=0`, multiplication by
  `1-\chi(p)x_p` is invertible on `Q[x]/(x^{M+1})`, so local homology
  vanishes while truncation introduces boundary classes at `x_p^{M+1}`.
- The Koszul differential acts prime-by-prime; it does not couple the
  four-prime product congruence `mr≡ns mod q` or introduce the
  zero-pair additive phase `e^{iL(gamma-gamma')}`.

## 2. Degree +2 regrading for simultaneous scaling

The congruence-preserving scaling `(m,n,r,s)->(pm,pn,r,s)` shifts the
Künneth degree by +2.  One can regrade by pairing variables (define
`deg' = (ω(m)+ω(n)+ω(r)+ω(s))/2` on the even parity subsector), or use
a `Z/2`-graded differential.  This eliminates the formal degree issue on
the even subsector, but:
- odd-parity tuple sectors must be handled separately and scaling mixes
  parity;
- the Koszul differential above is degree +1 already, so the scaling
  differential is no longer compatible with it without an extra
  homological perturbation.

## 3. Truncation boundary and relative complex

To remove `m,n,r,s>X` boundary terms, form the relative complex
`C_AC2(≤X, boundary)` or add `infty`/boundary vertices.  The connecting
map of the relative long exact sequence involves counts of tuples with
a variable at the cutoff `X`; bounding those boundary terms is exactly a
prime/Λ correlation estimate.  No algebraic compactification removes the
analytic boundary without reintroducing the missing estimate.

## 4. Euler characteristic correction via degree/log operator

The ordinary Euler characteristic of the incidence tuple complex is
`~X^4/q` (positive squarefree quadruple count).  To encode `Lambda`
weights one applies a degree/log operator `D` (or a derivative of the
Euler product) whose weighted trace gives
`Lambda(m)Lambda(n)Lambda(r)Lambda(s)`.  This weighted Euler trace is
exactly the target analytic sum (up to signs/kernel), so it cannot be
used as an independent bound; the underlying Betti rank remains
`~X^4/q` before cancellation.  The weighted trace can cancel
algebraically, but the cancellation is the analytic quantity we need to
estimate.

## 5. Combined operation attempt

Combining Koszul `x_p` variables, `Z/2` regrading, relative boundary,
and weighted trace gives a formal twisted Koszul-symmetric complex
whose differential is degree +1 and `d^2=0`.  However:
- its chain modules are infinite-rank over primes/valuations;
- finite truncation reinstates boundary homology classes;
- it has no Frobenius purity/Weil weight or zero-pair spectral eigen-
  values;
- the product-congruence coupling still has `~X^4/q` arithmetic labels
  and no compressed quotient;
- the weighted Euler trace equals the AC2 four-Λ sum by construction.

Thus the operations can eliminate the formal degree and square-zero
obstructions, but cannot eliminate the Euler/truncation/analytic ones.
The missing input remains a zero-pair/off-diagonal fourth-moment estimate
or a genuinely finite Frobenius-weight model.
