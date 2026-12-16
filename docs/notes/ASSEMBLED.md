SUPERSEDED (2026-12-15; header updated 2026-12-16). Current note:
docs/paper/ff_goldbach_note.tex: unconditional asymptotic Goldbach; conditional
exact q>75353 p^2 (Lemma BC gap); twin primes q>211540 p^2.  All transfer steps and FF Lemmas 1-3 are now proved in
the note; boundary cases handled by degree slices (BOUNDARY_GAP.md).  Old text:

# Assembled chain: function-field Goldbach via diagonal EH_mu (status 2026-12-15)

## The chain (all steps except H are verified arithmetic; H is the missing transfer)

 H.  FF Huang-Li / Cantarini transfer:   FF-EH(theta) + FF-dEH_mu(theta') with
     theta + theta' > 1  ==>  Goldbach over F_q[t] for all monic F of large degree
     (up to the finite F_3 exception list of FF_GOLDBACH_CHECK.md).
     STATUS: assumed by analogy, not written down (HL proof is Z-specific).

 M1. FF-EH(theta) for Lambda in AP at level theta = 1/2 + delta:
     Sawin-Shusterman Thm 1.9: holds (squarefree modulus) for delta < 1/126 and
     q > p^2 e^2 ((51-26 delta)/(1-126 delta))^2.

 M2. FF-dEH_mu(theta') at theta' = 1 - theta = 1/2 - delta:
     From the diagonal representation
        T_F(k) = mu(k) sum_{z in M_{n-e}} Lambda(F-kz) mu(z)   (- average term),
     apply Sawin-Shusterman Cor 6.1 (Lambda x mu linear forms) with variable z,
     M = k (e = deg k), for all e <= alpha(n-e) with alpha := theta'/(1-theta');
     bound  S(k) << q^{(n-e)(1-c)},  c = beta(1-alpha)/(2p);
     sum over k (deg k <= theta' n = alpha n/(1+alpha)):
        q^{n(1 - c/(1+alpha))}   (exponential saving, beats n^A).

Condition stitching: theta + theta' = 1 exactly (fine: HL needs > 1: take eps slop).
Thresholds (p=3, n=1 in Cor 6.1, beta -> 0, eps~,del~ -> infinity):
  (1.9)   q > p^2 e^2 ((51-26 delta)/(1-126 delta))^2
  (6.1)   q > ( 2 p e * (1 + (2+2 alpha)/(1-alpha)) )^2,   alpha = (1/2-delta)/(1/2+delta)

Optimisation over delta in (0, 1/126):

  delta   Thm1.9-bound     Cor6.1-bound     max
  0.001   2.26e5           2.67e8           2.67e8
  0.003   4.46e5           2.97e7           2.97e7
  0.005   1.26e6           1.07e7           1.07e7
  0.006   2.89e6           7.48e6           7.48e6   <- optimum ~ 7.5e6
  0.007   1.23e7           5.5e6            1.23e7

Compare: Sawin-Shusterman's published Goldbach range  q > 685090 p^2 = 6.17e6 for p=3.
So the assembled chain reaches ~ 7.5e6 at p=3 (and both bounds scale as p^2) --
no quantitative gain over SS, but an independent second route.

## Things still missing/broken
 1. H (transfer of Huang-Li / Cantarini to F_q[t]) - not written.
 2. The average term A(k) = (1/phi(k)) sum_x Lambda(x) mu(F-x) needs
    |S_tot| << q^n / n^A with S_tot = sum_{x: deg x<n} Lambda(x) mu(F-x);
    its divisor expansion has the same summing-over-d problem (pass 8/10), not done.
 3. Cor 6.1's blow-up as alpha -> 1 is the bottleneck of the threshold;
    variant covering m > alpha d would improve q.


## 2026-12-15 (eleventh pass): hole 2 closed; hole 3 (alpha<1) examined

### Hole 2: the average term A(k) — CLOSED
A(k) = (1/phi(k)) S_tot,  S_tot = sum_{x monic, deg x<n} Lambda(x) mu(F-x).
Split by degree e = deg x:
  e < del~ n:      trivial bound  sum_{x in M_e} |Lambda mu| <= n q^e -> O(n q^{del~ n}) = o(q^n/n^A);
  del~ n <= e<n:   apply SS Cor 6.1 with variable x (d=e), Lambda term (a,M)=(0,1) (m=0,k=0),
                   mu term a_1 = -F (after unit normalisation), M_1=1 (k_1=n, m_1=0).
                   Conditions: d>=del~ k_1 <=> e>=del~ n OK; k_1 != d+m_1 <=> n != e OK;
                   (a,M)=(0,1) distinct from (a_1,M_1)=(-F,1) OK; m=0<=alpha e OK.
       =>  sum_{x in M_e} Lambda(x) mu(F-x) << q^{e(1-c)},  c=beta(1-alpha)/(2p).
  sum over e: dominated by e=n-1:  O(q^{n(1-c)}) = o(q^n/n^A).
Then sum_k |A(k)| <= |S_tot| * sum_{deg k <= theta'n} 1/phi(k) = |S_tot| * O(n polylog)
= o(q^n/n^A).  CLOSED (with the same Cor 6.1 assumptions already used).

### Hole 3: can Cor 6.1's condition m <= alpha d be relaxed? — looked at the proof: no easy way
Proof of Cor 6.1: split z = floor((d+m)/2);
  Lambda(a+gM) = -sum_{b<=z} b sum_{B|a+gM} mu(B) - sum_{c<=d+m-z-1}(d+m-c) sum_{C|a+gM} mu((a+gM)/C).
For each B of degree b it writes g = N + h B with h in M_{d-b} and applies Thm 4.5 to h.
The condition m <= alpha d (hence z <= d) is what guarantees d - b >= 0 for every b <= z, i.e.
that the substitution g = N + hB has a solution of degree d-b.  With m >= d (the uncovered
range e > n/2) one has z=(d+m)/2 > d and terms with b > d have NO representation g = N+hB
(since h would need negative degree).

Possible way out not yet tried: treat b>d terms separately.  For b > d:  g = N (forced),
i.e. B | a+gM constrains the single monic g?  In fact for fixed B of degree b>d the number
of g in M_d with B | a+gM is at most 1 (degree argument if b > d... not exactly since a+gM
has degree d+m>d).  Counting b>d terms: for each b, q^b moduli B; the congruence a+gM ≡0
mod B fixes g mod B; among M_d (deg d < b) there is at most one g? -> yes at most one
(or zero): giving sum_{b>d} q^b -> q^{n} terms - no saving unless something else.
So the alpha->1 blow-up is a real structural feature of the present proof.


## 2026-12-15 (twelfth pass): all-moduli EH(theta>1/2) found -> threshold improves ~10x

Bagshaw (arXiv:2401.10399), Theorem 2.6 (BV beyond 1/2, arbitrary composite modulus,
averaged over moduli): Fix omega < 1/2 + 1/38 and q > p^2 e^2 ((10-omega)/(10-19 omega))^2.
Then for R <= omega n:
    sum_{deg F < R} max_{(a,F)=1} | sum_{x in M_n, x == a mod F} Lambda(x) - q^n/phi(F) |
       <<_omega q^{n - R delta}   (some delta=delta(omega)>0).

This is exactly the FF-EH(omega) averaged over ALL moduli needed in TRANSFER_H step (4)
(the [b^2,d] moduli are non-squarefree).  So use theta := omega = 1/2 + delta,
delta < 1/38 (instead of SS Thm 1.9's 1/126).

Re-optimise the threshold (p=3, beta->0, eps~,del~ -> infinity):
   Bagshaw 2.6:  q > p^2 e^2 ((10-theta)/(10-19 theta))^2
   Cor 6.1:      q > (2 p e (1 + (2+2 alpha)/(1-alpha)))^2, alpha = theta'/(1-theta'),
                 theta' = 1 - theta.

 optimum: theta = 0.52115 (delta=0.02115, alpha=0.91884):
   q > 620000  at p=3   (i.e. 68900 p^2)
   vs Sawin-Shusterman 685090 p^2 = 6.17e6 at p=3.  Factor ~10 improvement.
   p=3: q = 3^13 = 1.59e6 works (vs SS's 3^15);
   p=5: q > 1.72e6 (5^9=1.95e6); p=7: >3.38e6 (7^8); p=11: >8.34e6 (11^7).

Still to do: the Euler-product lemmas of TRANSFER_H step (3)/(5); the "theta' != 1-theta"
bookkeeping (HL requires theta+theta'>1 strictly: choose theta slightly bigger than
1-theta'); and writing the final theorem statement.
