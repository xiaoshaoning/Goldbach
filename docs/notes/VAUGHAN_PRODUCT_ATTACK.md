# Applying Vaughan/weighted-Vaughan decomposition to Lambda(km-h)

We attempt the next step: decompose Lambda(km-h) (rather than mu(m)) in the
signed twin sum
    S(K) = sum_{k<=K} sum_{m<=N/k} mu(m) Lambda(k m - h)
with K=N^{theta'}<sqrt(N).

## 1. Weighted Vaughan architecture available (LWW 2026)

LWW (arXiv:2610.20242v2) use a weighted Vaughan decomposition of Lambda
(Prop. 2.1) with truncation scales U,V ~ N^{1/5} and a Z-smooth weight
R_Z, reducing Lambda(n)f(n+h) to Type I sums (single divisor d<=U) and
Type II/bilinear sums (double divisor de with d,e>U or >V).  The crucial
feature is that all divisor moduli satisfy d<=U, de<=UV~N^{2/5} (or can be
chosen <sqrt N), inside the Bombieri-Vinogradov/GRH range.

Apply formally to n=km-h: replace Lambda(km-h) by its Type I and Type II
weighted Vaughan pieces.  The quotient weight mu(m) remains attached to m.

## 2. Type I terms

A typical Type I term has the shape
    sum_{d<=U} mu(d) sum_{k<=K} sum_{m<=N/k, d|km-h}
         (log((km-h)/d)) mu(m).
The condition d|km-h is a congruence in two variables k,m modulo d.
Split according to g=gcd(m,d) (d small, <=U):
- For fixed m, k is restricted to one or more residue classes modulo d/g.
- Equivalently for fixed k, m lies in a residue class modulo d/gcd(k,d).

The modulus is at most d<=U=N^{1/5}<sqrt N, so the mu-in-AP input
(BV-type estimate for mu or GRH) is in range for each fixed k, but summing
the error over k<=K costs a factor K unless the k-average is used.

Summing k first: for fixed m and d, the number of k<=K satisfying
k m==h mod d is
    K * gcd(m,d)/d * 1_{gcd(m,d)|h} + O(1)
if h=0 division? More precisely one residue class modulo d/g, with g=(m,d)
if g|h, plus boundary O(1).  The +O(1) is harmless; the main count is a
periodic function of m modulo d.  Thus the inner sum over m becomes
    (K/d) sum_{g|d, g|h} g sum_{m<=N/k, (m,d)=g, m periodic} mu(m)...
still with the cutoff m<=N/k coupling k and m.  Splitting m into dyadic
blocks and k<=N/m, or using the hyperbola method on km<=N, gives sums of
mu in arithmetic progressions modulo d (d<=U<sqrt N).  These are precisely
of the type controlled by the mu-BV/GRH input.

Obstruction: the boundary O(1) term summed over m,d has size
    sum_{m<=N} sum_{d<=U} 1 ~ N U,
far too large unless it is reorganized (the O(1) is only present when
N/k < d? if m small; need careful treatment using m cutoff).  The main
periodic term also contains the factor K/d ~ N^{theta'}/d, so its total
size can exceed N unless the mu cancellation cancels it.  A precise
dyadic/hyperbola splitting is needed; the naive estimate fails.

## 3. Type II terms

Type II terms have d,e in ranges (e.g. U<d<=N/U, e<=V or both >U) and
    sum_{d,e} mu(d) Lambda(e) sum_{k<=K} sum_{m<=N/k, de|km-h} mu(m).
The combined divisor q=de can be arranged <=UV~N^{2/5}<sqrt N if both
d,e are O(N^{1/5}); but if one factor is large (Type II), q can reach up
to N and leaves the BV range.

For q=de<=sqrt N, summing k or m modulo q gives periodic counts and
mu-sums in AP mod q, potentially treatable by BV/GRH; the summing over
k again introduces a factor K/q and boundary terms.
For q>sqrt N, one needs a bilinear estimate for
    sum_{k<=K, m} mu(m) Lambda(e) 1_{q|km-h}
or an application of the LWW Type II bilinear machinery (matrix/primitive
vector/character sums) to the product form km-h.  The coefficient mu(m)
may provide cancellation, but no theorem currently covers the two-variable
product bilinear form with K up to N^{theta'} and q>sqrt N.

## 4. Comparison with ordinary twin primes

The ordinary twin sum sum Lambda(n)Lambda(n+h) has no cancellation in the
second factor; LWW/OpenAI handle Lambda(n)mu(n+h) using mu cancellation.
Our sum has the extra summation over k dividing n+h; after Vaughan on
Lambda(km-h), the Type I/II constraints on k,m modulo d,e replace the
fixed linear shift n+h by a product.  The extra variable k might yield
additional averaging but also introduces boundary/factor K issues.

## 5. Status / next sub-targets

Concrete sub-targets arising:
(1) Rigorous dyadic/hyperbola treatment of Type I periodic count
    K*gcd(m,d)/d + O(1), controlling the O(1)/boundary and the K/d factor
    using mu-BV/GRH for moduli d<=U.
(2) Type II case q=de<=sqrt N by averaging over k/m and BV for mu.
(3) Large-divisor Type II q>sqrt N: need a new bilinear estimate for
    sum_{k,m} mu(m) Lambda(e) 1_{km==h mod q}, or a different choice of
    U,V (BFI-style well-factorable weights on divisors of km-h).

No complete proof yet; the computation isolated the precise new pieces.
