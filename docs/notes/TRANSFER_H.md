# Transfer H: Huang-Li / Cantarini reduction over F_q[t]   (working notes, 2026-12-15)

FINAL STATUS (2026-12-15): the transfer is now written out in
`docs/paper/ff_goldbach_note.tex` (Theorem thm:transfer); FF Lemmas 1-3 are proved
there and the items in §2 below are resolved: (a) Bagshaw Thm 2.6 covers all
moduli, (b) the Euler-product lemmas are in the note, (c) constants are in the
note, (d) uniformity in F is handled in the note.  The sketch below is kept as
the working record.

Goal: the FF analogue of Huang-Li Thm 1.1 (arXiv:2005.03811):
  FF-EH(theta) + FF-dEH_mu(theta')  (theta+theta' > 1)  =>  Goldbach over F_q[t].

Original status (superseded, see FINAL STATUS above): outline written, each HL
step given its FF counterpart; several small FF lemmas remain to verify.  Nothing
here changes the thresholds in ASSEMBLED.md.

## 0. Notation
F in F_q[t] monic deg n (target); x monic deg x < n; Lambda(x) = deg P on prime
powers; mu; phi(m)=|(F_q[t]/m)^*|; X := sum_{deg x<n} Lambda(x) = (q^n-1)/(q-1).
FF singular series  S_F(F) := prod_{P nmid F}(1-2/|P|)/(1-1/|P|)^2 * prod_{P|F} 1/(1-1/|P|).
Dictionary Z -> FF: N -> q^n (or X), log N -> n (times log q; constants tracked),
  n<N -> deg x < n,  d <= alpha=N^theta -> deg d <= theta n,
  "log(1/d)" -> -deg d  (since Lambda(f) = -sum_{d|f} mu(d) deg d),
  N^{1/2} -> q^{n/2}.

## 1. HL Section 3 skeleton, step by step

(0) Remove prime powers on the F-x side:
    r~(F) := sum_{deg x<n} Lambda(x) Lambda(F-x).
    Lambda(F-x) = mu^2(F-x) Lambda(F-x) except when F-x = P^k, k>=2: number of such
    x is O(q^{n/2}), contribution O(n^2 q^{n/2}) = o(q^n/n^A).   [exact analogue]

(1) Mobius split at alpha := q^{theta n}:
    Lambda(f) = sum_{d|f, deg d<=theta n} mu(d)(-deg d) + sum_{deg d>theta n}.
    r~(F) = S1 + S2 + O(q^{n/2} poly(n)).

(2) S1 = sum_x Lambda(x) mu^2(F-x) sum_{d|F-x, deg d<=theta n} mu(d)(-deg d)
    Expand mu^2(F-x) = sum_{b^2 | F-x} mu(b); then
    S1 = sum_{deg d<=theta n} mu(d)(-deg d) sum_{b} mu(b)
            sum_{x == F mod [b^2,d], deg x<n} Lambda(x).
    Truncate: deg b <= B0 with B0 = ceil(c_A (A+4) log n) (the FF analogue of
    B=(log N)^{A+4}); error o(q^n/n^A) since sum_{deg b>B0} 1/(|b|phi(b)) ~ q^{-B0}.
    Drop (bd,F)>1 part: only F-prime divisors, O(n q^{...}) -> o(q^n/n^A).

(3) Main part:
    X * sum_{deg d<=theta n} mu(d)(-deg d) sum_{deg b<=B0,(bd,F)=1} mu(b)/phi([b^2,d])
    = X * (FF-Lemma 3), which should equal  S_F(F) + O(n^{-A})  [FF Lemma 2/3].
      - FF Lemma 2 analogue: the Euler product
          f_F(s) = sum_d (d,F)=1 mu(d) g_F(d)/phi(d) |d|^{-s}
        has FF Euler product; because q is fixed and |P|^{-s} geometric, the
        meromorphic continuation comes from 1/L(u) factors with u=q^{-s}
        (no zero-free region needed: Weil).  Value at the pole u=1/q yields S_F(F).
      - FF Lemma 1 (Goldston-Yildirim) and Lemma 3: same divisor sums with
        tau_3-bounds: sum_{deg m<=M} tau_3(m)^2/phi(m) = O(poly(M)) = O(n^{O(1)}).
      [these Euler-product evaluations are routine; not yet written in detail]

(4) Error term E1 by Cauchy-Schwarz, exactly as HL (16):
    E1 = sum_{d,b} mu(d)mu(b)(...) ( sum_{x == F mod [b^2,d]} Lambda(x) - X/phi([b^2,d]) )
    Group by z=[b^2,d]; number of (b,d) with [b^2,d]=z is <= tau_3(z).
    Cauchy-Schwarz:
      E1 <= X^{1/2} n^{O(1)} ( sum_{deg z <= theta n + 2B0} tau_3(z)^2/phi(z) )^{1/2}
                * ( sum_{deg z <= theta n + 2B0} max_{a} |sum_{x == a mod z, deg x<n} Lambda(x)
                    - X/phi(z)| )^{1/2}.
    First factor = poly(n).  Second factor: FF-EH(theta) at level theta (with
    log-powers n^{O(1)}: absorbed into the n^{-A} bookkeeping).
    => E1 = o(q^n/n^A).   [uses FF-EH(theta): average over ALL moduli deg z<=theta n;
    for theta = 1/2: FF Bombieri-Vinogradov (Dey-Savalia; Hsu's large sieve);
    for theta = 1/2+delta: need the average-over-all-moduli form (Bagshaw 2024 gives
    BV beyond 1/2; squarefree-only Thm 1.9 is not enough because of the b^2 factor:
    open bookkeeping point).]

(5) S2 = sum_x Lambda(x) mu^2(F-x) sum_{d|F-x, deg d>theta n} mu(d)(-deg d).
    Substitute d = (F-x)/k, deg k < n - theta n = (1-theta) n:
       mu^2(F-x) mu((F-x)/k) = mu(F-x) mu(k)   (squarefree case), giving
    S2 = sum_{deg k < (1-theta)n} mu(k)
         sum_{x == F mod k, deg x<n} Lambda(x) mu(F-x) (-deg k + deg(F-x))
      = - sum_k mu(k) deg k * T_F(k) + (lower order with deg(F-x))
    where T_F(k) := sum_{x == F mod k} Lambda(x) mu(F-x)   [the diagonal sum!].
    HL evaluate the inner sum by partial summation from EH_mu(1-theta);
    the FF version is degree-summation by parts (same as HL Lemma 4), using
    FF-dEH_mu(1-theta) at level 1-theta = theta'.
    Outcome:  S2 = - S_F(F) * sum_{deg x<n} Lambda(x) mu(F-x) + O(q^n/n^A).
      [uses the FF Lemma for sum_k mu(k) deg k/phi(k)-type sums, same Euler products]

(6) Conclusion:  r~(F) >= S_F(F)(1 - A_F(F)) q^n + O(q^n/n^A),
    where A_F(F) = prod_{P nmid F}(1 - 1/(|P|(|P|-1)))  [FF analogue of HL's A(N)].
    Since S_F(F) >= 2C2 > 0 and A_F(F) <= prod(1-...) < 1, r~(F) > 0 for large n:
    every monic F of sufficiently large degree is a sum of two monic irreducibles
    (plus the explicit F_3 exception list, FF_GOLDBACH_CHECK.md).

## 2. What is still to check in H
 (a) FF-EH(theta) averaged over ALL moduli up to degree theta n (needed for theta>1/2,
     because of the b^2 in [b^2,d]): Bagshaw-level result or an argument reducing
     non-squarefree moduli to squarefree ones.
 (b) The exact FF Euler-product lemmas (Lemma 1, 2, 3 and the k-sums in S2);
     all should be provable since the FF zeta/L-functions are rational in u=q^{-s}.
 (c) The precise constants: "log N" vs n log q; the N^{1/2} error becomes q^{n/2} poly,
     and the "N/phi" main terms become X/phi with X = (q^n-1)/(q-1).
 (d) Uniformity in F for all monic F of degree n (HL uniform in N; here F is fixed
     in the definition of EH_mu through the twist mu(F-x): FF-dEH_mu holds per F
     uniformly, as in our M2 bound).
"""

UPDATE: the transfer proof is now written out in docs/paper/ff_goldbach_note.tex (Theorem thm:transfer), no longer a sketch; identities checked by scripts/verify_proofs.py F1/F3/F4.
