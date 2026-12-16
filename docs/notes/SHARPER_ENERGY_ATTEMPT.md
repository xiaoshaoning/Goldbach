# Attempt to prove a sharper averaged inversion-energy or small-j bound

Goal: improve Bagshaw's Theorem 2.4 exponent 9/10 below 0.8898 (needed to
allow omega'=0.1101 in Bagshaw Theorem 2.6 and close the exact threshold
jointly with Route 3).  We examined both lemmas used in the proof.

## 1. Averaged inversion energy: exact k=1 and k=2 comparison

Lemma `add_energy_average` in Bagshaw:
    sum_{deg F=r} E_{F,k}^{inv}(m) << q^{r+m(k+eps)} + q^{m(2k+eps)}.
For k=2, the second term q^{4m} arises from counting tuples x1,...,x4
with P(x) = x3x4(x1+x2)-x1x2(x3+x4) != 0 and F | P(x).  For a random
nonzero P of degree <=3m, the expected number of monic degree-r divisors
is O(1); hence the total number of pairs (x,F) is expected to be
q^{4m+o(m)}.  Thus q^{4m} is sharp for general polynomials and cannot be
improved by the divisor bound; a genuine improvement would require
cancellation in the distribution of P(x) divisors (a new bilinear
Kloosterman/energy theorem).

The special pointwise energy bound Lemma `inverse_energy_k=2`
    E_{F,2}^{inv}(m) << q^{2m+eps m}+q^{7m/2-r/2+eps m}
summed over F gives
    q^{r+2m} + q^{7m/2+r/2}.
Compared with the average bound q^{r+2m}+q^{4m}, the second term is
smaller only when 7m/2+r/2 < 4m, i.e. r < m.  In the bottleneck region of
Theorem 2.4 we have r ~ N and m=n-v ~0.6N < r, so the average bound wins
(numerically min(4m, 7m/2+r/2)=4m=2.4N vs 2.6N).  No improvement here.

For k=1 we can prove an exact bound.  If m<=r, then x -> x^{-1} mod F is
injective on polynomials of degree<m, so I_a <=1 and
    E_{F,1}^{inv}(m) <= q^m.
If m>r, each residue class mod F has q^{o(m)}? more precisely at most
q^{m-r+o(1)} representatives, so
    E_{F,1}^{inv}(m) <= q^{2m-r+o(m)}.
Thus E_{F,1} <= q^{min(m,2m-r)+o(m)}.  Summing over F degree r and using
`garaev_average` with k=1 gives the T2 bound
    j + (v+r-j)/2 + max(v,r-j)/2
      + (r-j + min(m,2m-(r-j)))/2 + eps N,   m=N-v.
Evaluating the minimax over the regions in IrvingProof shows this does
not lower the worst exponent: at r=N and v=0.4N, k=1 gives exponent 2N
(the first term is trivial), while the optimum remains the k=2 value
r+9N/10.  Adding exact k=1 to the numerical minimax leaves the minimax
value at 1.9N unchanged.

## 2. Small-j bound

The 9/10 family balances:
- small-j term (j>r-alpha n): using Lemma `smallr0`
      sum_F max_a |sum_{deg x<n,(x,F)=1} mu(x)e_F(a/x)| << q^{r0+n/2+eps n}
  with r0=r-j<alpha n, plus outer q^j and q^{r0} choices of F, gives
      exponent r + r0 + omega n/2 <= r + (alpha+1/2)n;
- Case 3 T2 term: r+n-(r-j)/4 <= r +(1-alpha/4)n.
At alpha=2/5 both equal r+9n/10.

Attempts to sharpen the small-j term:
- Parseval/Cauchy over a mod F:
      max_a |S_F(a)|^2 <= sum_a |S_F(a)|^2 = phi(F) sum_{x equiv y modF} mu(x)mu(y).
  Bounding the latter requires cancellation in a two-point Mobius
  correlation in AP (Chowla over arithmetic progressions), not available
  at fixed q with n>r (would be a new theorem stronger than the target).
  Using only |sum_{x equiv y} mu| <= q^{n/2+eps n} recovers q^{r0+n/2}.
- Pointwise Theorem 2.3 gives q^{15n/16}+q^{2n/3+r0/4}; multiplying by
  outer q^{r-r0} and summing over F (factor q^{r0}) yields exponent
  r+15n/16 at r0 around 0.4n, worse than r+0.9n.
- Averaged Theorem 2.4 applied to the small-j sum returns the same 9/10
  family (its other terms are either better or worse depending on r0).

## 3. Conclusion

No sharper averaged inversion-energy or small-j bound was proved:
- k=2 averaged energy q^{4m} is at the expected random count and cannot
  be improved by divisor bookkeeping;
- exact k=1 energy, when inserted, does not lower the minimax exponent 9/10;
- small-j improvement reduces to a two-point Mobius correlation in AP
  (fixed-q Chowla-type), not available.

Closing the remaining 4515 residual fields therefore still requires either
a genuinely new averaged bilinear Kloosterman/energy estimate improving
the k=2 second term below its random count (stronger than current
pointwise/average lemmas), or Route 4 fixed-q product estimates.
