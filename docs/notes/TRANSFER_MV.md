# Transfer for twin primes over F_q[t] (Murty-Vatwani analogue)

FINAL STATUS (2026-12-15): the twin transfer is written out in
`docs/paper/ff_goldbach_note.tex` (Theorem thm:twin-transfer); identities checked
by `scripts/verify_proofs.py` F5.  The paragraphs below are the working record;
where an older sentence says "not yet line-by-line verified", the final status
supersedes it.

Working notes (2026-12-15).  Mirrors TRANSFER_H.md for Goldbach; source over Z:
M. Ram Murty, Akshaa Vatwani, "Twin primes and the parity problem",
J. Number Theory 180 (2017), 643-659.

## Statement

Fix a monic h with deg h = H.  Put

    r~_h(n) := sum_{deg f < n} Lambda(f) Lambda(f+h).

Hypotheses:
  FF-EH(theta):            see ff_goldbach_note.tex Def. (averaged Lambda-in-AP,
                           all moduli, level theta = 1/2 + delta from Bagshaw Thm 2.6).
  FF-EH_mu^h(theta'):      for all A, x monic deg<n:
      sum_{deg k<=theta' n} max_{(a,k)=1}
       | sum_{x == a mod k, deg x<n} Lambda(x) mu(x+h)
         - (1/phi(k)) sum_{deg x<n} Lambda(x) mu(x+h) |  << q^n / n^A.

Theorem (FF Murty-Vatwani).  If theta + theta' > 1 (take theta' = 1 - theta) and the
two hypotheses hold, then

    r~_h(n) >= S_q(h) (1 - A(h)) q^n(1 + O(q^{-...}))  + O(q^n/n^A)
    with  A(h) = prod_{P nmid h} (1 - 1/(|P|(|P|-1))),
          S_q(h) = prod_{P nmid h} (1-2/|P|)/(1-1/|P|)^2 * prod_{P|h} 1/(1-1/|P|)
                                                              (the twin singular series).

Hence for large n r~_h(n) > 0, so infinitely many f have f and f+h both irreducible.

## Sketch of the steps (analogue of HL Sec. 3 / MV Sec. 3-4)

(0) Remove prime powers: Lambda(f+h) != mu^2(f+h)Lambda(f+h) only when f+h = P^k,
    k >= 2: count O(q^{n/2}) many f -> o(q^n).

(1) Mobius split of Lambda(f+h) at degree theta n:
      Lambda(g) = sum_{d|g} mu(d)(-deg d),  split deg d <= theta n / > theta n
      r~_h(n) = S1 + S2 + o(q^n).

(2) S1 via FF-EH(theta):
      S1 = sum_{deg d<=theta n} mu(d)(-deg d) sum_{b} mu(b)
             sum_{f == -h (mod [b^2,d]), deg f<n} Lambda(f).
    Truncate deg b <= B0 (B0 ~ (A+4) log n); extend main term:
      X/phi([b^2,d]) with X = sum_{deg f<n} Lambda(f) = (q^n-1)/(q-1).
    Cauchy-Schwarz over z=[b^2,d] with tau_3(z) -> the FF-EH(theta) sum with
    R = theta n + B0 < omega n, omega = theta + O(log n / n) -> error
    q^n q^{-theta n delta} poly.
    Main term: X * (FF twin-singular-series Euler product = S_q(h) + O(n^{-A}))
    (same Euler-product lemmas as in TRANSFER_H: products over monic P in u=q^{-s}).

(3) S2 via FF-EH_mu^h(1-theta):
      S2 = sum_{deg f<n} Lambda(f) mu^2(f+h) sum_{d|f+h, deg d>theta n} mu(d)(-deg d).
    Substitute d = (f+h)/k, deg k < n - theta n = theta' n:
      mu^2(f+h) mu((f+h)/k) = mu(f+h) mu(k),
      S2 = - sum_{deg k<=theta' n} mu(k) deg k *
              sum_{f == -h (k), deg f<n} Lambda(f) mu(f+h)
           + sum_k mu(k) sum_{f == -h(k)} Lambda(f) mu(f+h) deg(f+h)  .
    The inner discrepancies are bounded by FF-EH_mu^h(theta') (no max over y needed:
    degrees give summation by parts as in the Goldbach case; deg(f+h) = deg f,
    so the weight is handled by splitting over deg f).
    The k-divisor sums are the same Euler-product lemmas as in TRANSFER_H;
    result: S2 = - S_q(h) * sum_{deg f<n} Lambda(f) mu(f+h) + O(q^n/n^A).

(4) Conclusion:
      r~_h(n) = S_q(h)( sum_{deg f<n} Lambda(f) - sum_{deg f<n} Lambda(f)mu(f+h) )
                 + O(q^n/n^A)
              >= S_q(h)(1 - A(h)) q^n + O(q^n/n^A),
    the A(h) coming from bounding sum_f Lambda(f)mu(f+h) by the same argument.

## New ingredient vs the Goldbach transfer

Only (3) differs: the twisted hypothesis is FF-EH_mu^h(theta') (fixed shift h) in
place of FF-dEH_mu(theta') (target F in the twist).  Its proof from Cor. 6.1 is
Proposition 7.1 of ff_goldbach_note.tex (x = a + k y; forms Lambda(a+ky) and
mu(a+h+ky); no boundary condition because deg a < e = m <= m + d').

## Status (historical)

The transfer argument is written by analogy with TRANSFER_H/MV17; not yet
line-by-line verified (superseded: see FINAL STATUS at the top and the note).  The
Euler-product lemmas are the same as in the Goldbach
note (sketched + numerically enforced by ff_lem12_check.py / verify_paper.py).
Numerical sanity for the twisted sums: TWIN_FF.md (q=3 ratios ~0.04-0.26).


## Euler-product evaluation for the shift h (checked numerically)

The main term in step (2) is the same double sum as FF-Lemma 3 of the Goldbach note
with F replaced by h:

   sum_{deg d<=theta n} mu(d)(-deg d) sum_{deg b<=B0, (bd,h)=1} mu(b)/phi([b^2,d])
        = S_q(h) + O(n^{-A}),

where S_q(h) = prod_P (1-2/|P|)/(1-1/|P|)^2 * prod_{P|h} (|P|-1)/(|P|-2)
             = prod_{P nmid h}(1-2/|P|)/(1-1/|P|)^2 * prod_{P|h} 1/(1-1/|P|).
(Numerics q=3 for F=1: 0.39606 vs 0.39610; for F=t (|P|=3): 0.7916 = 2*0.39610,
matching the factor (|P|-1)/(|P|-2)=2; see ff_lem12_check / NOTES.)

The inner b-sum uses: for squarefree d,
   sum_{(b,h)=1} mu(b) phi((b,d))/(|b| phi(b))
      = A(h) * g_h(d),   g_h(d) = prod_{P|d, P nmid h} (|P|-1)^2/(|P|^2-|P|-1),
   A(h) = prod_{P nmid h} (1 - 1/(|P|(|P|-1))),
exactly as in the Goldbach FF-Lemma 3 (replace F by h throughout).

Step (3) gives (as in the Goldbach transfer, with F -> h in the twist):
   S2 = - S_q(h) * sum_{deg f<n} Lambda(f) mu(f+h) + O(q^n / n^A).

## Status of the "transfer" (what is proved / assumed)

Proved in TRANSFER_MV:
  - S1 = X S_q(h)+O(q^n/n^A) using FF-EH(theta) [Bagshaw] and the Euler-product lemma
    above (same proof as TRANSFER_H step (2));
  - S2 = -S_q(h) sum_f Lambda(f) mu(f+h)+O(q^n/n^A) using FF-EH_mu^h(1-theta)
    [Proposition 7.1 of ff_goldbach_note.tex, from Cor 6.1].
Unproved: nothing beyond what the Goldbach transfer already assumes; the only new
input is FF-EH_mu^h, proved in the note.

UPDATE: the twin transfer is now written out in docs/paper/ff_goldbach_note.tex (Theorem thm:twin-transfer); identities checked by scripts/verify_proofs.py F5.
