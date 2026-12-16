SUPERSEDED DRAFT (2026-12-15; header updated 2026-12-16). Current status:
docs/paper/ff_goldbach_note.tex (unconditional asymptotic Goldbach q>Q0,E>=3;
conditional exact q>75353 p^2 with Lemma BC boundary gap and 4515 residual
fields; twin primes q>212000 p^2).  FF Lemmas 1-3 are proved; boundary
case of Cor. 6.1 proved by degree slices; both transfer theorems proved; only
Bagshaw Thm 2.6 and SS Thm 4.5/Cor 6.1 are cited.  The thresholds below (6.9e4)
predate the updated Bagshaw optimisation; use 75353 p^2.

# FF transfer H: the Euler-product lemmas and the assembled theorem (draft)

## A. The three FF lemmas replacing HL Lemmas 1-3

Notation: monic d, phi(d)=|d| prod_{P|d}(1-|P|^{-1}); u = q^{-s}, |d| = q^{deg d}.

FF-Lemma 1 (Goldston-Yildirim analogue).  For 0 < rho <= n,
   sum_{deg d <= rho, (d,F)=1} mu(d)/phi(d) * (rho - deg d)  =  K_F + O(q^{-rho + eps}),
   sum_{deg d <= rho, (d,F)=1} mu(d)/phi(d)                  =  O(q^{-rho + eps}),
where
   K_F = prod_P (1-2/|P|)/(1-1/|P|)^2 * prod_{P|F} (|P|-1)/(|P|-2).
[Proof: F_F(u)=prod_{P nmid F}(1-u^{deg P}/phi(P)) converged for |u|<1;
using prod_P(1-v^{deg P})=1-qv with v=u/q gives 1-u=prod_P(1-u^{deg P}/q^{deg P}),
so H_F(u):=F_F(u)/(1-u) = prod_{P nmid F} (1-u^e/phi(P))/(1-u^e/q^e)
          * prod_{P|F} 1/(1-u^e/q^e) is holomorphic in |u|<q, and
K_F = H_F(1).  Coefficient extraction from H_F gives the error.]

FF-Lemma 2.  With g_F(d) := prod_{P|d, P nmid F} (|P|-1)^2/(|P|^2-|P|-1),
   A_F(F) * sum_{deg d <= rho, (d,F)=1} mu(d) (-deg d) g_F(d)/phi(d)
        = S_F(F) + O(q^{-rho/2+eps}),
   where A_F(F) = prod_{P nmid F} (1 - 1/(|P|(|P|-1))), and S_F(F) is the Goldbach
   singular series.  [Euler product again; A_F(F) is the value of the relevant
   Euler product at u = q^{-1}.]

FF-Lemma 3.  With B0 := ceil(c_A (A+4) log n),
   sum_{deg d <= theta n} mu(d)(-deg d) sum_{deg b <= B0, (bd,F)=1} mu(b)/phi([b^2,d])
        = S_F(F) + O(n^{-A}).
   [Uses FF-Lemma 2 plus the same tail estimates as HL Lemma 3:
    sum_{deg m <= M} tau_k(m)^2/phi(m) = O(poly(M)) .]

## B. The assembled theorem

Fix theta = 0.52115 (so theta' = 1 - theta = 0.47885 < 1/2; alpha = theta'/(1-theta')),
beta > 0 tiny, eps~,del~ large.

Ingredients:
  (1) FF-EH(theta), all moduli, averaged:  Bagshaw Thm 2.6 (level < 1/2 + 1/38),
      requires q > p^2 e^2 ((10-theta)/(10-19 theta))^2  (= 6.9e4 p^2 at theta above).
  (2) FF-dEH_mu(theta'): proved (ASSEMBLED.md, M2) via SS Cor 6.1 + summing over k;
      requires q > (2 p e (1 + (2+2 alpha)/(1-alpha)))^2  (= 6.9e4 p^2).
  (3) the transfer steps (0)-(6) of TRANSFER_H.md (lemmas in A above).

Conclusion (for q > 6.9e4 p^2, p odd prime):
   r~(F) = sum_{deg x<n} Lambda(x) Lambda(F-x) >= S_F(F)(1 - A_F(F)) q^n / (const)
             + O(q^n / n^A)
   for every monic F of degree n large enough; hence every such F is a sum of two
   monic irreducibles.  [The finite F_3 exceptions (FF_GOLDBACH_CHECK.md) lie far
   below this threshold (q must be > 6.9e4 p^2 > 6.2e5 for p=3).]

Examples of admissible q: p=3: q >= 3^13 = 1.59e6; p=5: q >= 5^9 = 1.95e6;
p=7: q >= 7^8 = 5.76e6; p=11: q >= 11^7.
Compare Sawin-Shusterman 2022 (Goldbach, q > 685090 p^2).
"""


## C. Bookkeeping details (2026-12-15, thirteenth pass)

### C1. FF-Lemma 3 derivation (follows HL Lemma 3 verbatim)
For squarefree b,d: [b^2,d] = b^2 d/(b,d),  phi(b^2) = |b| phi(b) (FF analogue of
phi(p^2)=p phi(p)), hence
    phi([b^2,d]) = |b| phi(b) phi(d)/phi((b,d)).
Then the double sum of Lemma 3 equals
    sum_{deg d<=theta n} mu(d)(-deg d)/phi(d) sum_{deg b<=B0} mu(b) phi((b,d))/(|b| phi(b)).
Extending b to infinity costs O(n^{-A}) for B0 = c(A+4) log n (the FF tail
   sum_{deg b>B0} 1/(|b| phi(b)) = O(q^{-B0})).
The infinite b-sum has the Euler product
   prod_{P nmid F} (1 - phi((P,d))/(|P|(|P|-1)))
   = prod_{P nmid F, P nmid d} (1 - 1/(|P|(|P|-1)))
     * prod_{P nmid F, P|d} (1 - 1/|P|)
   = A_F(F) * prod_{P|d, P nmid F} (|P|-1)^2/(|P|^2-|P|-1) = A_F(F) g_F(d).
So Lemma 3 = FF-Lemma 2, up to the O(n^{-A}) truncation.

### C2. The n-power bookkeeping in the Cauchy-Schwarz step (HL (16))
E1 <= X^{1/2} * [ sum_{deg z<=theta n+2B0} tau_3(z)^2/phi(z) ]^{1/2}
          * [ sum_{deg z<=theta n+2B0} max_a | sum_{x == a mod z} Lambda(x) - X/phi(z) | ]^{1/2}
First bracket: sum_{deg z<=M} tau_3(z)^2/phi(z) = O(M^{10}) = O(n^{10}) (prime divisor
bound in FF; M = theta n+2B0 ~ n).
Second bracket: Bagshaw Thm 2.6 with R = theta n+2B0, omega := R/n = theta + O(logn/n):
   << q^{n - R delta}   (delta = delta(omega) > 0).
So E1 << q^{n/2} n^{5} * q^{n/2} q^{-R delta/2} = q^n q^{-(theta n) delta/2} n^5:
exponential saving, certainly << q^n n^{-A}.

### C3. Strict margin theta + theta' > 1 in HL
HL Theorem 1.1 states: EH(N^theta (log N)^{2A+8}) and EH_mu(N^{1-theta}):
   theta + theta' = 1 exactly (theta' = 1-theta).  So no strictness needed.
Our theta = 0.52115, theta' = 1- theta = 0.47885 < 1/2,
   alpha = theta'/(1-theta') = 0.91884,
and M2 (Cor 6.1 sum over k) covers exactly deg k <= alpha n/(1+alpha) = theta' n. OK.

### C4. Remaining small print
- deg k factor in S2: |sum_k mu(k) deg k T_F(k) / phi(k)|: the same Euler-product
  lemmas (Lemma 2/3 with weight deg k).  [analogous to HL Lemma 4 partial summation]
- conversion factors: X = (q^n - 1)/(q - 1) ~ q^n/(q-1); log q factors; constant
  dependence on q allowed throughout.
- the constants in Lemma 1 numerics: K_F = prod_P (1-2/|P|)/(1-1/|P|)^2
  * prod_{P|F} (|P|-1)/(|P|-2)  (= prod_{P nmid F} (1-2/|P|)/(1-1/|P|)^2
  * prod_{P|F} 1/(1-1/|P|))  (verified: F=1 -> 0.39610 (q=3); F=t -> 2*0.39610).
  This is S_F(F) (singular series).
