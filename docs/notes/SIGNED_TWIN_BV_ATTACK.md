# Attacking the signed twin sum with Bombieri-Vinogradov / product bilinear form

We follow the signed mu(k) form of the twin large-divisor sum (steps 1-2):
    S_signed(K) = sum_{k<=K} mu(k) sum_{f<N, f+h==0(k)} Lambda(f) mu(f+h)
with K=N^{theta'} < sqrt(N) (since theta'=1-theta<1/2 for theta>1/2).

## 1. Rewrite as a product bilinear sum

Put f+h=k m, so f=k m-h, m<=N/k, and on squarefree f+h,
mu(k) mu(f+h) = mu(k)^2 mu(m) (zero if (k,m)>1 or nonsquarefree).
Thus
    S_signed(K) = sum_{k<=K} sum_{m<=N/k, (k,m)=1, squarefree} mu(m) Lambda(km-h)
up to squarefree/nonzero conventions.  Equivalently
    sum_{k<=K, m<=N/k} a(k) b(m) Lambda(k m - h)
with a(k)=mu(k)^2, b(m)=mu(m)1_{(m,k)=1} (or absorb coprimality).

## 2. Why BV level 1/2 looks tempting

For each fixed k<=K<sqrt(N), the inner sum over m<=N/k is essentially primes
p=km-h <= N in the residue class -h mod k:
    sum_{m<=N/k} Lambda(km-h) - (1/phi(k)) N/k.
Bombieri-Vinogradov (unconditional, level 1/2) controls
    sum_{k<=K} max_{(a,k)=1} |sum_{p<=N,p==a(k)} log p - N/phi(k)|
        << N/log^A N
provided K <= sqrt(N)/log^B N, and our k<=N^{theta'} with theta'<1/2 is
(slightly) in range.
If the weight mu(m) were absent, this would immediately handle the k-sum
(and even with mu(k) sign).

## 3. The quotient-Mobius weight

The difficulty is mu(m) with m=(p+h)/k.  Let m=d*r and expand mu(m) by
divisors or by a Type I/II decomposition.  The condition p=km-h means

    p + h = k d r,

so primes p in residue -h mod k d.  Thus expansion introduces larger moduli
q=k d.  Bombieri-Vinogradov level 1/2 only controls q up to sqrt(N)/log^B.

- Small d: q=k d remains <=sqrt(N)/log^B for k<=K if d <= sqrt(N)/(k log^B),
  so BV can handle the small-divisor part (with weights).
- Large d: q exceeds the BV range.  In that range the complementary
  divisor r=m/d is small; switching to r gives the same problem with
  smaller modulus k r, i.e. the usual hyperbola/divisor-switching split.
  The boundary d~r~sqrt(m) leaves a balanced range where neither modulus is
  below BV level, and the original signed discrepancy survives.

More explicitly, using the Dirichlet convolution identity mu = ? cannot
terminate at one divisor cutoff: writing sum_{d|m} mu(d) equals 0 for m>1,
one needs a nontrivial decomposition of mu (e.g. via inverse zeta/Selberg
weights), whose error terms are exactly the open AA/Chowla-type sums.
In the FF proof the corresponding step is replaced by the Frobenius
derivative/sheaf character sums; over Z no Type I/II identity for mu alone
closes the large-divisor range.

## 4. What BV does give

- The unweighted (or weight depending only on residue mod small q) prime AP
  sums over k<=N^{theta'} are unconditionally controlled at level 1/2.
- For the twin sum, the part of the divisor expansion where all effective
  moduli k d stay below sqrt(N)/log^B can be evaluated by BV.
- The remaining balanced/large-divisor part is the parity/μ barrier; it is
  equivalent to the signed S2 discrepancy itself.

## 5. Next concrete target

Prove a BV-type estimate for the quotient-weighted prime sum
    sum_{k<=N^{theta'}} sum_{m<=N/k} mu(m) Lambda(k m - h)  <<  N/log^A N
(or for its average/max over residues).  Standard BV does not apply because
the μ weight is on the quotient m=(p+h)/k, and divisor expansion moves the
moduli above sqrt(N).  No proof yet; this isolates the exact missing input
for the twin signed route.
