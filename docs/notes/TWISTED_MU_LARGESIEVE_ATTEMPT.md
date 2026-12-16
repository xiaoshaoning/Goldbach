# Can additive large sieve / GRH prove the needed twisted-mu bound?

We test whether standard large-sieve/character inequalities can remove the
sqrt(q) loss in twisted Mobius exponential sums
    S_mu(a/q;Y)=sum_{n<=Y} mu(n)e(a n/q).

## 1. Exact orthogonality

For fixed q:
    sum_{a mod q} |S_mu(a/q;Y)|^2
      = q * sum_{n,m<=Y, n==m mod q} mu(n) mu(m).
The diagonal n=m contributes
    q * sum_{n<=Y} mu^2(n) ~ c q Y.
If one drops the off-diagonal correlation, the RMS over a is O(sqrt(Y)),
matching the finite probe (root mean square ~0.33-0.83 sqrt(Y)).
But bounding the **maximum** over a requires controlling the off-diagonal
sum of mu correlations in AP; no bound better than trivial is known at
this strength.

## 2. What GRH + characters give

Using additive characters modulo q expanded via multiplicative Dirichlet
characters (Gauss sums):
    S_mu(a/q;Y) = (1/phi(q)? or 1/tau) sum_chi tau(chi) bar{chi}(a)
                    sum_{n<=Y} mu(n) chi(n).
Under GRH each inner sum is O(sqrt(Y) log^2(qY)), so triangle over
phi(q)~q characters gives
    |S_mu(a/q;Y)| << sqrt(qY) log^2(qY),
i.e. the sqrt(q) loss seen in Baker--Harman.  To beat sqrt(qY), one needs
cancellation across the character sum
    sum_chi tau(chi) bar{chi}(a) M_chi(Y),
i.e. a second/fourth moment or large-sieve bound for the Mobius character
sums M_chi(Y) with weights tau(chi)bar{chi}(a).  The exact orthogonality
identity above would require the two-point correlation
    sum_{n==m mod q} mu(n)mu(m),
which is a Chowla-type correlation in AP -- unavailable.

## 3. Large sieve over moduli q

The additive large sieve gives, for frequencies a/q with q<=Q,
    sum_{q<=Q} sum_{a mod q} |S_mu(a/q;Y)|^2
      << (Y+Q^2) sum_{n<=Y} mu^2(n) << (Y+Q^2) Y.
The number of frequencies is ~Q^2, so the average squared size is O(Y);
but extracting a pointwise/max bound gives max |S_mu| <= Q sqrt(Y), worse
than sqrt(qY) at q~Q.  Thus large sieve alone cannot give a uniform
square-root bound; it gives only the average, exactly as seen numerically.

## 4. Finite numerical evidence

twisted_mu_exp_probe.py at Y=5000, primes q=5..37:
- max_a |S_mu|^2/Y ranges 0.18-2.19 (max/sqrtY 0.42-1.48),
- rms_a /sqrtY 0.33-0.83,
far below the rigorous GRH/Gauss-sum triangle sqrt(qY) (ratio 0.19-0.35).
Thus the truth appears to be near random square-root, but proving even
the averaged/pointwise strong bound requires either:
  - control of mu-mu correlations in arithmetic progressions (Chowla),
  - or a spectral/Kuznetsov theory for the character sums M_chi(Y) with
    Gauss-sum weights, which is a non-automorphic Mobius input.

## 5. Consequence

The additive large-sieve/GRH route cannot remove the sqrt(q) loss; it
quantitatively reproduces the obstruction:
  average over a is accessible (via large sieve / orthogonality),
  maximum over a and phase correlation need mu-mu correlations or a new
  spectral estimate.
This leaves the Twin Type II analytic gap open; no proof obtained.
