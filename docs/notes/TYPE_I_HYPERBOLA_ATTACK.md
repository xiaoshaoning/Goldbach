# Type I hyperbola attack on the signed twin sum

We examine the Type I contribution after applying weighted Vaughan to
Lambda(k m - h) in the signed twin sum
    S = sum_{k<=K, m<=N/k} mu(m) Lambda(km-h),  K=N^{theta'}<sqrt N.

## 1. Exact Type I form

The T1 part of LWW Prop 2.1 is
    S1 = sum_{d<=U} mu(d)R_Z(d)
           sum_{k<=K, m<=N/k, k'= (km-h)/d integer}
             R_Z(k') (log k') mu(m)
with U=N^{1/5}, R_Z=1_{P^->Z}, Z=exp((log N)^{0.24}).

Fix d and k; let g=gcd(k,d).  A solution exists only if g|h.  Write
k=g k1, d=g d1 with (k1,d1)=1. Then
    k1 m == h/g  (mod d1).
Let m0 be the residue mod d1, and write m=m0+d1 r. Then
    k' = (k1 m - h/g)/d1 = c0 + k1 r,
where c0=(k1 m0 - h/g)/d1 is an integer of size O(k d /?):
k1 <= k/g <= K, d1<=d<=U, so c0 can be as large as ~k d ~K U,
while k1 r = m*k1/d1? Values k' up to N/d ~N.

Thus the inner Type I sum is a **two-linear-form sum in r**:
    sum_{r<=M}
      mu(d1 r + m0)
      * R_Z(k1 r + c0)
      * log(k1 r + c0),
with coefficients d1<=U=N^{1/5}, k1<=K=N^{theta'}, and
M ~ N/(k d1).

This is a μ × (roughness weight) correlation of the same family as the
original problem, but with smaller first coefficient d1 and second
coefficient k1.

## 2. What can be done by existing fixed-form results

- If d1,k1,m0,c0 were fixed, this is a two-linear-form estimate for mu
  times a bounded weight R_Z*log; Hughes Theorem1 allows a Möbius-type
  function on one side and an arbitrary multiplicative function on the
  other, not an arbitrary roughness indicator on a linear form.  The
  roughness indicator can be expanded via Selberg sieve/R_Z divisor sum
  into congruence conditions on k1 r+c0, reintroducing moduli up to Z
  (or truncated to E=x^{o(1)} in LWW).
- For fixed k,d, LWW Type I Prop3.1 is precisely designed for this kind
  of roughness/mu combination when the linear forms are n and n+2
  (including d1=1,k1=1,c0=2); its proof uses:
  * weighted Vaughan plus BV for mu in AP (max_a uniform up to sqrt N),
  * divisor expansion of R_Z and auxiliary W truncated at small size,
  * character/Mellin estimates Prop2.2 for small conductor.
  It is not stated uniformly in growing coefficients k1,d1 or shift c0.

## 3. Quantifying the boundary/hyperbola issue

Naively summing over d<=U and k<=K and using BV for each AP:
- Pointwise BV for mu in AP mod q<=sqrt N controls each inner sum over m
  by (N/k) L^{-A}, but there are sum_{d<=U}1 ~U choices of d and
  sum_{k<=K}1 ~K choices of k:
      U K (N/k_{min}?) ... 
  even with cancellation from mu(d), the trivial count of pairs (d,k)
  introduces a factor U*K or U in the worst case, far beyond log powers.
- Hyperbola/divisor switching can reduce one summation range, but the
  product of ranges d<=U and k<=K with k*d up to KN^{1/5}=N^{theta'+0.2}
  can be larger than sqrt N when theta'>0.3.
- The weights mu(d) on d and mu(m) on the first form provide signs, but
  they are on different variables; summing d first is exactly the large
  Type II determinant problem again after expanding R_Z.

## 4. LWW Type I Prop3.1 adaptation requirements

To imitate LWW Prop3.1 for our S1 we need:
1. a version uniform in the coefficients d1<=U, k1<=K and constant c0 of
   the BV-for-mu / pointwise max estimate for sums
     mu(d1 r+m0) R_Z(k1 r+c0) log(k1 r+c0);
2. handling of primes dividing h (so gcd(k,d)|h conditions and divisors
   with h); for h=N growing, tau(h) issues;
3. treatment of the truncation m<=N/k and k<=K without losing factors U,K
   (hyperbola method plus cancellation over d,k);
4. the remaining R_Z expansion/auxiliary weight W.

## 5. Status

Type I already reduces to correlations with coefficients up to K=N^{theta'}
(second form) and U=N^{1/5} (first form), plus roughness on the second
form.  BV/GRH gives individual AP control but summing over d,k loses
polynomial factors, and uniformity in growing coefficients/shift is
unproved.  Thus Type I is not automatically closed by the previous
arguments; it has the same uniform-growing-coefficient obstacle as the
original fixed-form problem, in a slightly different guise.
