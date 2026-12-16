# Estimating the finite log exponent A0 required by the transfer

We track where a fixed A0 enters the integer Goldbach/twin transfer
(analogue of Huang-Li/Cantarini and Murty-Vatwani, cf. TRANSFER_H.md,
TRANSFER_MV.md).

## 1. Truncation of the squarefree divisor expansion

In S1:
    mu^2(F-x) = sum_{b^2 | F-x} mu(b).
Truncate b<=Y (over Z; the analogue of deg b<=B0 in F_q[t]).  The tail
contribution to S1 is bounded by
    sum_{b>Y} sum_{x<N, b^2 | F-x} Lambda(x)
      <= N sum_{b>Y} 1/b^2  << N/Y.
To make this <= N/L^{A0}, take Y=L^{A0} (or L^{A0+c0}).  Over F_q[t] the
analogous truncation is deg b<=c(A+4)log n, giving q^{-B0}<=n^{-A}; over
Z the natural cutoff is size Y=L^{A0}, not logarithmic degree.

## 2. Other log losses in the transfer

- Divisor/Cauchy bookkeeping (number of decompositions b,d with fixed z,
  tau_3 bounds, harmonic sums) loses a fixed power L^{C1} (in GL/HL these
  are absolute log-power losses, C1 a fixed integer).
- EH_Lambda error at level theta: call its log exponent A1.
- Twisted EH_mu error: call its log exponent A2; also the average-term /
  S2 main-term Euler product truncation error loses L^{C2}.
- Main term lower bound: S(N)(1-A(N)) >= c0 >0 absolute (FIXED_A_SUFFICES.md).

Combining:
    error <= N L^{-A0} (from squarefree tail)
           + N L^{C1 - A1} (from EH_Lambda)
           + N L^{C2 - A2} (from twisted EH_mu)
           + N L^{-A3} (other approximations).
To make total < c0 N/2 for large N it suffices to choose fixed exponents
    A0 >= 1,   A1 >= C1 + 1,   A2 >= C2 + 1,   A3 >= 1.
Thus the transfer needs only a finite collection of fixed exponents,
bounded by finite constants A0,A1,A2,A3 depending on the transfer
bookkeeping, not a "for every A" family.

## 3. Natural target

The cleanest sufficient target is therefore:
  For some fixed integer A* (e.g. A* = C1+C2+10, finite and explicit once
  the constants are tracked), prove uniformly in growing modulus/shift:
    |EH_Lambda error| << N L^{-A*},
    |twisted EH_mu error| << N L^{-A*},
    and all divisor/Euler-product remainders << N L^{-A*}.
Then positivity follows for large N, since main term >= c0 N.

## 4. Consequence for current estimates

Current fixed-form results:
- Hughes/LWW Lambda*mu: exponent < 1/2;
- Hughes/LWW mu*mu: exponent < 1;
- OpenAI two-point: fixed absolute c>0.
These exponents are not automatically >= A*; one must either:
  (a) improve the analytic estimates to a fixed exponent > A*
      (not necessarily arbitrary A), or
  (b) optimize the transfer to reduce A* below the available exponent
      (unlikely if C1,C2 are several log losses, but needs checking).

Either way the notion "for every A" is unnecessary for Goldbach
positivity; a single finite target A* is enough.  This note provides the
structural estimate; the exact integer C1,C2,A* await a line-by-line
constant extraction from the Huang-Li/Cantarini and Murty-Vatwani transfer
proofs.

## 5. Crude explicit constant estimate for the Z transfer

We can bound the fixed log losses in the transfer crudely:
- Truncation of b at Y = L^{B}: tail
      sum_{b>Y} sum_{x<N, b^2|F-x} Lambda(x)
        << N L sum_{b>Y} b^{-2} << N L /Y = N L^{1-B}.
  To get <= N L^{-A0}, choose B=A0+2 (fixed finite).
- The Cauchy step has bracket
      sum_{z<=N^theta} tau_3(z)^2 / phi(z).
  Using 1/phi(z) <= sum_{d|z} d? or standard bounds, tau_3(z)^2 has
  average order (log z)^8 and the harmonic/phi weight adds at most
  O((log N)^3), so the bracket is O(L^{C1}) with C1<=12 (safe
  overestimate). Its square root loses O(L^{C1/2}) <= L^6.
- Euler-product/tail remainders for the k-sum/d-ta are either
  exp(-c sqrt(log N))=N^{-o(1)} or L^{C2} with C2<=5.
- Hence choosing
      A0 = 10,  A1 = A0 + C1/2 + 3 >= 19,  A2 >= 15
  (or conservatively A* = 30 for all estimates) suffices for the
  error to be < c0 N/2.

This is deliberately conservative, not optimized; the point is that a
finite explicit exponent (clearly <=30) suffices.  To make this rigorous
one must check the standard bound sum_{z<=X} tau_3(z)^2/phi(z)<<
(log X)^{O(1)} and track the exact exponent C1; no new analytic input
is needed for that step.

Consequently a sufficient fixed target is:
    uniform EH_Lambda and twisted EH_mu estimates with log saving L^{-30}
    (or any fixed exponent >A_* once the exact C1,C2 are tracked).
Current fixed-form exponents 1/2 or 1 are still short of this finite
threshold, so the analytic estimates themselves must be strengthened to
a fixed exponent >A*, not necessarily to arbitrary A.


## 6. Exact divisor exponent and tightened A*

The Dirichlet series of tau_3(n)^2 has the form zeta(s)^5 times an analytic
factor, because on prime powers tau_3(p^e)=binom(e+2,2) is a degree-4
polynomial in e and the local generating function has denominator (1-x)^5.
Hence
    sum_{n<=X} tau_3(n)^2 ~ C X (log X)^4,
and partial summation with 1/phi(n) ~ 1/n gives
    sum_{n<=X} tau_3(n)^2/phi(n) ~ C' (log X)^5 + O((log X)^4).
Numerics in transfer_remainder_check.py approach exponent 5.1 consistently.
Thus the exact log exponent in the Cauchy bracket is C1=5 (we keep C1=6 as
a safe conservative bound), so the Cauchy loss is L^{C1/2}<=L^3.

Choosing:
- truncation Y=L^{A0+2} with A0=1: tail <= N L^{-2};
- EH_Lambda error N L^{-A1} with A1=4: after Cauchy loss L^3 gives N L^{-1};
- twisted EH_mu error N L^{-A2} with A2=3: after O(L^2) remainders gives N L^{-1};
all errors are O(N/L) = o(N), so positivity follows against c0 N.
Therefore a single fixed exponent
    A* = 4
suffices (conservatively A*=5 with C1=6: A1=4 gives 4-3=1>0; A2=3 gives
3-2=1>0; all >0).  A*~4-5 is finite and much smaller than the earlier
conservative 30.

Remaining requirement: fixed-form estimates currently give exponents
1/2 (Lambda*mu) and 1 (mu*mu); need to raise one fixed exponent above
A*~4-5 (or lower A* further by optimizing the transfer) to conclude.

## 7. Major correction: exact lcm-pair Cauchy weight has exponent 1, not 5

The earlier C1=5 came from bounding the number of pairs (b,d) with
[b^2,d]=z by tau_3(z) and summing tau_3(z)^2/phi(z).  But in our Cauchy
grouping b and d are both squarefree (mu(b),mu(d) nonzero), so
z=[b^2,d] has prime exponents only 0,1,2:
- exponent 1: p|d, p not| b, unique pair;
- exponent 2: p|b, and p may or may not divide d, so exactly 2 pairs;
- exponent >=3: impossible (weight 0).
Thus the exact representation count is
    w(z) = 2^{#{p: p^2 || z}}  if all exponents <=2,  else 0,
instead of tau_3(z).

The exact Cauchy bracket is
    sum_{z<=X} w(z)^2/phi(z).
Its Dirichlet Euler factor at a prime p is
    1 + 1/(p-1) p^{-s} + 4/[p(p-1)] p^{-2s}.
At s=0 the local factor is 1 + 1/p + O(1/p^2), so the product diverges
like log X (not (log X)^5):
    sum_{z<=X} w(z)^2/phi(z) ~ C log X.
Numerics in transfer_remainder_check.py (exact lcm-pair weight) give
effective exponents 1.643 -> 1.534 on X=1e3..1e5, fitted slope ~1.12,
consistent with exponent 1 (the earlier tau_3 bound gave effective 5).

Consequences:
- Cauchy loss is only L^{1/2}, so EH_Lambda needs only A1 > 1/2.
- Twisted EH_mu enters S2 multiplied by log(f+h)-log k = O(L), so it
  needs exponent A2 > 1 (if the log coefficient cannot be eliminated by
  summation by parts).
- Truncation tail with A0=1 gives N L^{-2}; other Euler remainders are
  super-polynomial/small.
Therefore a finite fixed exponent A*=2 (EH_Lambda >0.5, twisted EH_mu >1)
suffices!  Current fixed-form exponents are:
  - Hughes Lambda*mu: 1/2 - eta (strictly below 0.5, hence below 1);
  - Hughes mu*mu: 1 - eta (strictly below 1);
  - OpenAI: tiny.
Still short of A2>1, but only by an arbitrarily small eta for mu*mu and
by a factor 2 for Lambda*mu; the target has dropped from A*=30 -> 4 -> 2.
If the coefficient log factor in S2 can be avoided (e.g. by weighted
summation by parts using cumulative EH_mu bounds or by keeping the
Euler-product main term together), the twisted target could drop to any
positive exponent and A*=1 might suffice.

## 8. S2 log-weight bookkeeping (coded)

The S2 error is
    E = sum_{k<=K} mu(k)(log(f+h)-log k) D_k,  K=N^{theta'}.
Let E_abs(t)=sum_{k<=t}|D_k|.

- If only E_abs(t)<= N L^{-A} (constant cumulative bound), then triangle
  or summation by parts gives
      |E| <= O(L) E_abs(K) <= N L^{1-A}.
  To get o(N) one needs A>1 strictly.  This is the one lost-log issue.
- If E_abs(t)<= N L^{-A} t^{-delta} for any fixed delta>0, summation by
  parts gives |E|<<N L^{-A}/delta, so any A>0 suffices.
- The absolute termwise Hughes bound (N/k)L^{-c} summed over k<=K gives
  E_abs(K)~ N L^{-c} log K ~ N L^{1-c} and hence weighted |E|~N L^{2-c};
  not enough without cancellation or a decayed cumulative bound.

Script s2_weight_bookkeeping.py implements these bookkeeping checks and
contains a small finite twin probe (N=50000,h=2,K=sqrtN): it prints finite
D_k statistics (max |D_k|=518, sum|D_k|=7138, weighted abs=50118),
confirming finite-scale behavior only, not a proof.

Conclusion: removing the last log requires either proving a slightly
stronger cumulative/weighted EH_mu (decay t^{-delta} or weighted norm),
or proving exponent A2>1.  The transfer target A*=2 remains unless one
establishes such a weighted/decayed EH_mu estimate.
