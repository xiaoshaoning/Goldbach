# Fixed finite log exponent A0 suffices for Goldbach/twin positivity

We re-checked the transfer proofs (TRANSFER_H.md, TRANSFER_MV.md) for the
dependence on the log-saving exponent A.  They state twisted EH_mu and
EH_Lambda for every A>0, but for **proving positivity** (existence of a
representation) an arbitrary A is not necessary: one fixed sufficiently
large A0 suffices.

## 1. Main term has a positive absolute lower bound

Goldbach (Huang-Li/Cantarini transfer):
    R(N) >= S(N)(1-A(N)) N + error,
where the singular series S(N) for even N has the standard lower bound
    S(N) >= 2 C_2 > 0   (C_2 = twin prime constant >0),
since the factors over p|N are >=1 and the product over p not|N is >=
the full product over odd primes of (1-1/(p-1)^2)>0.
A(N) is bounded away from 1 by an absolute constant (product over primes,
depends only on fixed local structure), so S(N)(1-A(N)) >= c0 > 0
absolute.

Twin (Murty-Vatwani transfer) for fixed h:
    R_h(N) >= S(h)(1-A(h)) N + error,
with S(h) the twin singular series, similarly bounded below by a positive
absolute constant for fixed h (and h=N? For the Goldbach diagonal transfer
the relevant singular series is the Goldbach one above).

Thus to prove positivity for large N it is enough that the total error be
    error = o(N) relative to c0,
so a fixed logarithmic exponent A0 with error << N/L^{A0} and A0>0
suffices (as N->infinity L^{-A0}->0).  Arbitrary A is only needed if one
wants an asymptotic expansion to every desired precision, not for
existence.

## 2. Where finite A0 enters the transfer

The transfer truncates divisors at B0 ~ (A+4)log n (FF) / B0 ~ C log N
(Z analogue) so that the truncated sieve tail is << q^n/n^A (FF) or
<< N/L^{A0} (Z).  Choosing A0 large enough fixes B0 ~ C0 log N and makes
the tail below c0 N/10 for all large N.  The other error terms
(EH_Lambda, twisted EH_mu) are then invoked with this fixed A0; no
statement for all A is required.

For Goldbach/twin positivity, A0 is an absolute constant depending only
on the (fixed) truncation/sieve bookkeeping, not on N; it can in
principle be made explicit from the transfer proof.  The exact minimal A0
is not yet computed, but it is finite.

## 3. Consequence for the analytic estimates

Current fixed-form results have fixed log exponents:
- Hughes/LWW Lambda*mu: L^{-1/2+eta};
- Hughes/LWW mu*mu: L^{-1+eta};
- OpenAI two-point fixed forms: L^{-c} with an absolute c>0.
Previously they fell short of the stated "for every A" target.  With the
fixed-A0 observation, one only needs to **beat one finite A0** (for
example if transfer bookkeeping needs A0=10, one needs a power L^{-10-O(1)}
or any method whose exponent can be made >A0).

The remaining requirement is:
  - prove the twisted EH_mu/EH_Lambda estimates with a fixed log exponent
    larger than the finite transfer threshold A0, uniformly in growing
    modulus/shift;
  - or lower the transfer threshold A0 (compute it) to meet available
    exponents (e.g. 1/2 or 1 from fixed-form results plus uniformity).

## 4. Status

This resolves the conceptual "arbitrary log saving" obstacle: it is enough
to prove one fixed finite power of log, not every A.  We still need:
 (i) compute the finite A0 required by Huang-Li/Cantarini and
     Murty-Vatwani bookkeeping (and check constants / singular series
     lower bounds over Z), and
 (ii) improve the available fixed-form exponents (1/2, 1) to exceed A0
     and make them uniform in growing modulus/shift.
No proof of Goldbach yet, but the target log saving is now finite rather
than arbitrary-A.
