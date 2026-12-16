# Function-field counterparts and imitation attempts for the remaining gaps

## 1. Off-diagonal large-k QY / twin Type II

FF counterpart:
- In the FF twin transfer S2, for each fixed squarefree k (deg k<=theta'n)
  one substitutes x=a+k y and applies SS Cor. 6.1 (Lambda x mu linear
  forms) to get
      |sum_{deg y=d'} Lambda(a+k y) mu(a+h+k y)| << q^{d'(1-c)}
  with c>0 uniform in k,a,h (q fixed, degree d'=n-e).
- Summing over all k of degree e gives factor q^e, dominated by
  q^{d'(1-c)}, yielding exponential savings q^{n(1-c(1-theta'))} which
  absorbs every polynomial/degree weight and every number of k.
- Proof engine: Stickelberger mu(f)=chi(Disc f), Frobenius derivative
  g->g', short character sums via Deligne/Weil purity (SS Lemma 3.2,
  Cor. 2.7), linear-forms theorem (SS Thm 4.5/Cor. 6.1).

Z attempt:
- Fixed-shift LWW/Hughes for fixed k yields fixed log saving L^{-c}
  with constants depending on k; summing over k needs uniformity.
- Cauchy over common m produced QY; diagonal k=k' is bounded by average
  divisor moments (N L^O(1)=o(N)), but off-diagonal k!=k' has ~NK pairs
  and after m-Cauchy the mu sign is lost (finite probe Signed/Abs=1).
- Sign-preserving Cauchy over cofactor r yields fraction-equality QY
  (D+h)/k=(D'+h)/k' with k,k' up to N^{theta'}, needing a weighted LWW
  QY/operator theorem with large summed denominators.
- FF solution depends critically on exponential q-saving uniform in k;
  Z lacks a mechanism to beat the NK count by a power of N (or even log)
  without extending LWW operator to summed k,k'. This is the exact
  remaining gap.

## 2. Goldbach growing-shift term h=N

FF counterpart:
- For fixed k (deg k=e<=theta'n) in F=a+kQ, x=F-kz; variable z has
  deg d=n-e and the Lambda-form F-kz has degree n (monic constant term),
  mu-form z has degree d. The degree inequality deg k <= alpha d holds
  for theta'<1/2; SS Cor. 6.1/Thm 4.5 applies uniformly in F and k;
  no analogue of "shift size equals cutoff" exists because F's degree n
  is fixed and only degrees matter.
- Sum over z yields q^{d(1-c)}, sum over k exponential saving.

Z attempt:
- k=1: C(N)=sum Lambda(n)mu(N-n), shift h=N equals cutoff; fixed-form
  Hughes/LWW requires fixed/sub-polynomial shift log h<3(log X)^{1/A},
  violated by h=N. LWW Remark 3 says h<=x should follow under
  Quasi-RH/GRH (available), but details not carried out and only
  qualitative/limited saving.
- k>=1: forms N-km and m have growing coefficient k and constant N;
  SS degree inequality has no Z analogue.
- Finite FFT probe C(N) up to 2e5 has rms/sqrtN~3 (consistent with
  square-root cancellation) but no proof.

## 3. AC2 / EH_Lambda(theta>1/2)

FF counterpart:
- Bagshaw Thm 2.6 / SS Thm 1.9 prove averaged EH_Lambda beyond 1/2:
  mu(f) is quadratic discriminant character on Frobenius lines; short
  character sums give per-fiber sqrt cancellation; bilinear Kloosterman
  sums and averaged inversion energy give composite-modulus averaging
  beyond 1/2.
- No max_a issue because character/sheaf bounds hold uniformly for every
  residue/character and are summed with q-weight.

Z attempt:
- KLM reduce EH_Lambda to averaged pair correlation AC2:
  sum_{q<=Q} max_a sup_{T'<=T} F_q(x,T';a)<<Q^2 T x^eps.
- Alpoge-Furman finite compression/Gabor/rank-trace gives diagonal
  character averages and lower rank bounds; Farey weighted large sieve
  covers smooth character averages; neither gives upper F_q with max_a
  and sharp T.
- GRH gives individual character/single-sum bounds but not the averaged
  pair-correlation upper form.
- No Z analogue of Deligne/Weil per-fiber character sum; this remains
  the independent AC2 gap.

## Summary of what "solve similarly" would require

1. Twin off-diagonal: a Z analogue of the uniform q^{d(1-c)} Cor. 6.1
   bound over growing k—namely a fixed-shift weighted LWW QY/operator
   theorem for k,k'<=N^{theta'} giving any o(N) bound (off-diagonal plus
   diagonal already o(N)).
2. Goldbach: an effective growing-shift version of LWW/Hughes for
   h=N (and coefficient k<=N^{theta'}) giving N/L^A or any o(N).
3. AC2: a uniform finite-compression/sheaf-like upper bound for F_q
   with max_a and sharp T (or a direct Z analogue of Bagshaw's averaged
   character-sum/Kloosterman energy).

These are the same three analytic gaps in FF language; the FF engines
that solve them (Deligne purity, Stickelberger, exponential q-saving)
have no complete Z counterpart yet.
