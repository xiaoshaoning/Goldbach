# Attack: function-field Goldbach via the Huang-Li (EH + EH_mu) route

FINAL STATUS (2026-12-15): historical working log; the route is now proved in
`docs/paper/ff_goldbach_note.tex` (transfer + FF Lemmas 1-3); the boundary gap
left open at the end of this log was closed by degree slices
(`BOUNDARY_GAP.md`, `scripts/bc_lemma_check.py`).  Threshold: Goldbach
q > 75353 p^2, twin q > 212000 p^2.

Line chosen: method 2 of `NOTES.md` §8 / the six-method sweep — the level-of-distribution
route, transported to F_q[t].  Status: reduction and thresholds worked out; the open
piece is the transfer of the Huang-Li argument to F_q[t].

## What Huang-Li (2021) prove over Z

(Jing-Jing Huang & Huixi Li, "On the connection between the Goldbach conjecture and the
Elliott-Halberstam conjecture", CANT IV, Springer Proc. Math. Stat. 347 (2021), 323-346.)

Suppose, for some 0 < theta < 1 and some A > 0,
  EH(theta)   and   EH_mu(1 - theta)
hold. Then for all even N,
  sum_{n<N} Lambda(n) Lambda(N-n) >= S(N) (1 - A(N)) N + O(N / (log N)^A),
  A(N) = prod_{p nmid N, p>2} (1 - 1/(p(p-1))).
Hence every sufficiently large even N is a sum of two primes. In particular, since
Bombieri-Vinogradov gives EH(1/2), the conclusion holds if EH_mu(theta') holds for some
theta' > 1/2.

## Dictionary to F_q[t]

For F_q[t], q a p-power, p odd:

  EH(theta):   sum_{deg g <= theta n} max_{a mod g} | sum_{deg x = n, x == a mod g} Lambda(x)
               - q^n/phi(g) | << q^n / n^A     (average over moduli; or individual).

  EH_mu(theta')  [CORRECTED 2026-12-15 after reading arXiv:2005.03811v2]:
      sum_{deg q <= theta' n} max_{deg y < n} max_{(a,q)=1}
      |  sum_{deg x <= deg y, x == a mod q} Lambda(x) mu(F-x)
         - (1/phi(q)) sum_{deg x <= deg y} Lambda(x) mu(F-x) |  <<  q^n / n^A.

  This is NOT "mu in arithmetic progressions": it is the twisted correlation
  Lambda(x) mu(F-x) in arithmetic progressions (average over q).  The earlier draft
  wrongly identified it with the Sawin-Shusterman mu-in-AP theorem.

FF inputs available:

| input | statement | restriction |
|---|---|---|
| FF Bombieri-Vinogradov (average over moduli, level 1/2) | standard function-field large sieve / Weil; should hold unconditionally | needs verification for the exact averaged form Huang-Li use |
| Sawin 2024, Acta Math 233 (arXiv:1809.05137), Thm 1.2 | for squarefree modulus, individual: Lambda equidistributed mod g of degree <= lambda n, any lambda < 1, for q > e^2 4^{1/(1-lambda)} (1/(1-lambda) - 1/2)^2 | lambda = 1/2 gives q > 36 e^2 = 266; lambda = 3/4 gives q > 23173 |
| Sawin-Shusterman 2022, Ann. Math. 196, Thm 1.7 | Möbius in individual AP: sum_{f == a mod M, |f| <= X} mu(f) = o(X/|M|) for |M| <= X^{1-eta}, for q > p^2 e^2 (2/eta - 1)^2 | eta = 1/2 needs q > 9 e^2 p^2 = 66.5 p^2; not EH_mu itself (see below) |
| Sawin-Shusterman 2022, Thm 1.9 | Lambda level beyond 1/2: 1/2 + delta, delta < 1/126 | q > p^2 e^2 (...) |

## The corrected route after reading Huang-Li (arXiv:2005.03811v2)

Huang-Li's EH_mu is the twisted correlation Lambda(x) mu(N-x) in AP, not mu in AP.
To get EH_mu in F_q[t] from Sawin-Shusterman Thm 1.7 (mu in AP) one uses the von
Mangoldt identity Lambda = mu * log:

  sum_{x == a mod q} Lambda(x) mu(F-x)
    = sum_{d} mu(d) sum_{y: dy == a mod q} log(y) mu(F-dy).

Writing f = F - dy: f == F mod d, deg f = n, and the congruence dy == a mod q becomes
f == F - a mod q; if (d,q)=1 the two combine to a single progression mod dq.  The inner
sum is a mu-sum in a progression of modulus dq, which is exactly Sawin-Shusterman Thm 1.7
territory: it applies as long as deg(dq) <= (1-eta) n with q > p^2 e^2 (2/eta - 1)^2.
So the "twisted EH" of Huang-Li is reachable, with the degree budget deg d + deg q <=
(1-eta) n, which is the FF substitute for Huang-Li's theta + theta' > 1 bookkeeping.
Still to do: (i) the precise degree bookkeeping in Huang-Li's use of EH_mu (their
Cauchy-Schwarz / partial summation steps become degree-summation by parts over F_q[t]);
(ii) the smooth-weights version of Thm 1.7 (they prove unweighted, we need a log(.) weight,
available by partial summation); (iii) the integer-analytic Lemma 1 (Goldston-Yildirim
product) has an exact Euler-product analogue in F_q[t].

## Candidate theorem (if Huang-Li transfers)

Take theta = 1/2 (use FF Bombieri-Vinogradov) and theta' = 1 - theta + eps = 1 - eta with
eta slightly above 1/2. Then EH_mu at level 1/2 + eps is available from Sawin-Shusterman
Thm 1.7 once q > 9 e^2 p^2 = 66.5 p^2 (limiting value as eta -> 1/2). Therefore:

  Goldbach over F_q[t] for all monic F of sufficiently large degree, for every q > 66.5 p^2
  (e.g. q = 3^6 = 729, 5^5 = 3125, 7^5 = 16807, 11^4 = 14641, ...)

against the published range q > 685090 p^2 (Sawin-Shusterman) and q > 3 n^4 16^{n^4}(n+1)^{8n^4+1}
(Bender).  If the transfer works this is a factor ~ 10^4.

WARNING after the correction above: the threshold 66.5 p^2 was derived under the wrong
reading of EH_mu.  With the corrected reading the eta in Thm 1.7 must accommodate the
degree budget deg(dq) <= (1-eta) n, so eta is tied to theta + theta' - 1 in Huang-Li
and the threshold becomes q > p^2 e^2 (2/eta - 1)^2 with eta determined by the bookkeeping.
Numerically: eta = 1/2 -> 66.5 p^2; eta = 1/4 -> 362 p^2; eta = 1/8 -> 1662 p^2.

Small table of minimal prime powers q = p^e with q > 66.5 p^2:

  p = 3 : 3^6 = 729
  p = 5 : 5^5 = 3125
  p = 7 : 7^5 = 16807
  p = 11: 11^4 = 14641
  p = 13: 13^4 = 28561
  p = 17: 17^4 = 83521
  p = 19: 19^4 = 130321

## What remains to do (the actual project)

1. Write down the FF version of Huang-Li's argument.  Their proof is a dispersion /
   circle-method argument: a Bombieri-Vinogradov-type swap of sums plus a Möbius-twisted
   term to pass the parity barrier.  Over F_q[t] the additive characters live on the
   coefficient space F_q^n, the von Mangoldt identity is uL'/L = -sum Lambda f u^{deg},
   and one has no Perron/Mellin step (degrees give exact coefficients).  Check whether
   the L^2/dispersion steps need only the two inputs above.
2. Check that the averaged EH(theta) (over moduli deg g <= theta n, not just individual
   squarefree moduli) is available unconditionally in F_q[t] at theta = 1/2, and what
   uniformity in g is needed.
3. Check the exact form of EH_mu required: Huang-Li use EH_mu(N^{1-theta}) with
   mu summed in progressions (twisted by something?).  Compare with Sawin-Shusterman
   Thm 1.7 statement (mu(f) for f == a mod M, |M| <= X^{1-eta}).
4. Verify the thresholds: Sawin-Shusterman Thm 1.7 condition is
   q > p^2 e^2 (2/eta - 1)^2 with e = Euler's number; as eta -> 1/2+, (2/eta - 1) -> 3.
   Be careful: the level of distribution is 1 - eta, and eta must be > 1/2 for the
   gain over BV.  The optimal threshold is the limit 9 e^2 p^2 = 66.5 p^2 (infimum, not
   attained: for any fixed eps > 0 one needs q > p^2 e^2 (2/(1/2 + eps) - 1)^2 > 66.5 p^2).
5. Check characteristic 2 is excluded (p odd in all citations).

## Honest status

No proof yet.  This is a reduction of the function-field binary Goldbach conjecture, for
q > 66.5 p^2, to a transfer of Huang-Li's argument plus standard FF Bombieri-Vinogradov.
It is the sharpest-looking of the six routes and uses unconditionally available inputs.


## 2026-12-15 (second pass): the Huang-Li proof read; FF translation attempted

Read arXiv:2005.03811v2 (HTML version, full text).  Proof skeleton (Section 3):

  Lambda(n) = sum_{d|n} mu(d) log(1/d)       (their (10))
  split at alpha = N^theta:   r~(N) = S1(alpha) + S2(alpha) + O(N^{1/2} log^3 N)
  S1 = sum_n Lambda(n) mu^2(N-n) sum_{d|N-n, d<=alpha} mu(d) log(1/d)
     - mu^2(N-n) = sum_{b^2 | N-n} mu(b);  expand to sums over [b^2, d];
     - truncate b <= B = (log N)^{A+4}, the rest is O(N/log^A N);
     - main term:  N * sum_{d<=alpha} mu(d)log(1/d) sum_{b<=B,(bd,N)=1} mu(b)/phi([b^2,d])
       = N * (Lemma 3 value) = N * S(N) + O(N/log^A N);
     - error via Cauchy-Schwarz and EH(N^theta (log N)^{2A+8})   (their (16));
  S2 = sum_n Lambda(n) mu^2(N-n) sum_{d | N-n, d > alpha} mu(d) log(1/d)
     - substitute k = (N-n)/d < (N-n)/alpha (so k < N^{1-theta}); use
       mu^2(N-n) mu((N-n)/k) = mu(N-n) mu(k)  -> their (18):
       S2 = sum_{k < N/alpha} mu(k) sum_{n == N mod k} Lambda(n) mu(N-n) log(k/(N-n));
     - inner sum evaluated by EH_mu(N^{1-theta}) (their Lemma 4 = log-weighted version);
     - result S2 = -S(N) sum_{n<N} Lambda(n) mu(N-n) + O(N/log^A N)   (their (17)).
  Conclusion: r~(N) = S(N) N - S(N) sum_{n<N} Lambda(n) mu(N-n) + O(N/log^A N),
  and sum_{n<N} Lambda(n) mu(N-n) = o(N) is equivalent to r~(N) ~ S(N) N.

Supporting lemmas (all divisor-sum / Euler-product statements):
  L1  Goldston-Yildirim: sum_{d<=R} mu(d)/phi(d) log(R/d) = S(N) + O(e^{-c sqrt(log R)})
  L2  A(N) * sum_{d<=R} mu(d) log(1/d) g_N(d)/phi(d) = S(N) + O(...)  via Perron + zero-free region
  L3  sum_{d <= N^theta} mu(d) log(1/d) sum_{b<=B} mu(b)/phi([b^2,d]) = S(N) + O(log^{-A}N)
  L4  EH_mu => log-weighted version (partial summation)

### FF translation, item by item

1.  Lambda identity:  Lambda(f) = sum_{d|f} mu(d) deg(f/d)   (exact: check f = P^k gives
    k*degP - (k-1)*degP = degP; f = P Q gives 2 - 1 - 1 = 0).  "log(1/d)" -> "deg d"
    (a factor log q is global).  OK, exact.
2.  d <= alpha  ->  deg d <= theta n;  b <= B=(log N)^{A+4}  ->  deg b <= B0 ~ A log n.
3.  tail estimates over b:  sum_{deg b > B0} 1/(|b| phi(b)) decays like q^{-B0},
    so B0 = O(log n) is enough (FF analogue of B = (log N)^{A+4}).
4.  lemma analogues L1-L3: FF Euler products
        sum_d mu(d) f(d) u^{deg d}  (u = q^{-s})
    are meromorphic (1/L(u) factors) and the divisor sums are evaluated exactly via
    L-function inverses: no zero-free region needed (Weil), so L1/L2/L3 should be
    provable with power savings in q^{-deg}.
5.  EH(theta) in FF: available unconditionally at theta = 1/2 (FF Bombieri-Vinogradov:
    Dey-Savalia 2023; large sieve Hsu; Bagshaw 2024 for BV beyond 1/2).
6.  EH_mu(1-theta) in FF:  <-- THE WALL, see below.

### The wall: EH_mu in F_q[t]

EH_mu^FF(theta'):  sum_{deg k <= theta' n} max_{deg y<n} max_{(a,k)=1}
  | sum_{deg x<=deg y, x==a mod k} Lambda(x) mu(F-x) - (1/phi(k)) sum Lambda(x) mu(F-x) |
  << q^n / n^A.

Attempt to derive it from Sawin-Shusterman Thm 1.7 (mu in AP, |M| <= X^{1-eta}):
  Lambda(x) = sum_{d|x} mu(d) deg(x/d)
  => sum_{x == a(k)} Lambda(x) mu(F-x)
       = sum_d mu(d) sum_{y: dy == a(k)} deg(y) mu(F-dy).
  f := F - dy  => f == F (mod d) and f == F-a (mod k):  one progression mod dk ((d,k)=1),
  and inner sum = weighted mu-sum in that progression.  SS Thm 1.7 needs
  deg(dk) <= (1-eta) n.  But d ranges over divisors of x, deg d up to n, and k up to
  theta' n: deg(dk) can be as large as (1+theta') n > (1-eta) n.  FAILS.
  => EH_mu cannot be obtained by one naive Mobius inversion from mu-in-AP.
     (HL over Z assume EH_mu outright; over F_q[t] there is no theorem giving it.)

Possible ways out (open):
  (a) a direct proof of FF-EH_mu from the Sawin-Shusterman / Sawin "Chowla-type"
      correlations (their Thm 1.3: sum mu(f+h_1)...mu(f+h_k) = o(X)) - but EH_mu is a
      2-point product Lambda(x) mu(F-x), not a k-point pure-mu correlation; after
      mobius inversion of Lambda one needs triple correlations of mu;
  (b) use a different decomposition of Lambda (e.g. the "Lambda = mu * 1 * log"
      identity that Sawin-Shusterman use for Goldbach) to keep the total modulus small;
  (c) drop HL's route and use SS's direct Goldbach argument (which gets q > 685090 p^2).

Conclusion of this pass: the HL route in F_q[t] reduces FF Goldbach to FF-EH_mu(>1/2),
and FF-EH_mu is NOT currently derivable from the published FF inputs (in contrast to
the earlier wrong reading of EH_mu as "mu in AP").  The naive threshold 66.5 p^2 is
therefore NOT established; the route is blocked at item 6.


## 2026-12-15 (third pass): Vaughan-style truncation in F_q[t] for FF-EH_mu

Attempt to prove FF-EH_mu(>1/2) from (i) FF-BV and (ii) Sawin-Shusterman Thm 1.7
(mu equidistributed in AP mod M for deg M <= (1-eta)n).

Exact FF identities:  Lambda = mu * deg  and  deg = 1 * Lambda  (since
sum_{e|y} Lambda(e) = deg y;  and Lambda(f) = sum_{d|f} mu(d) deg(f/d)).
Hence the Vaughan identity in F_q[t], valid on deg f <= n whenever deg U + deg V > n:

    Lambda(f) = sum_{d|f, deg d <= U} mu(d) deg(f/d)
                - sum_{d|f, deg d <= U} mu(d) sum_{e | f/d, deg e <= V} Lambda(e).

Proof: mu_{>U}*log = (mu_{>U}*1)*Lambda with mu_{>U}*1 = eps - mu_{<=U}*1, and
(mu_{>U}*1)*Lambda_{>V} = 0 when U+V > n by degree.

Apply to sum_{x == a mod k}, deg k <= (1-theta)n (theta = 1/2 from BV):
  Term 1 (small divisor): modulus d k, deg(dk) <= deg U + n/2.
      Fits SS Thm 1.7 (level <= (1-eta)n) iff deg U <= (1/2 - eta) n.   OK.
  Term 2 (double divisor): after x = d e m the inner sum over m is a mu-sum in the
      progression f = F - d e m == F - a mod k, f == F mod d e: i.e. mod (d e k).
      deg(d e k) <= deg(de) + n/2 >= n/2 + n/2 = n (since deg(de) can be U+V = n).
      Needs level <= (1-eta)n: FAILS by eta*n.

Conclusion: Vaughan truncation does not close FF-EH_mu either.  The unavoidable
modulus in Term 2 is de*k with deg(de) up to n (rather than ~n/2).

What would close it (candidates):
  (A) a proof of mu sums in AP (or mu*mu correlations) at level up to (1+theta')n = 3n/2
      -- stronger than SS 1.7 by a factor 1.5 in the level;
  (B) "well-factorable" weighting (BFI-style) in F_q[t]: use that the offending modulus
      has the product structure d*e*k, so a bilinear/kloosterman-type bound at degrees
      whose *product* is controlled could rescue the budget  (cf. Bagshaw 2024 bilinear
      Kloosterman sums, level 1/2+1/62 for arbitrary modulus);
  (C) direct Chowla-type input with *linear* shifts: after the substitution one needs
      sums of mu over affine-linear forms in a progression, which is beyond the fixed-
      shift Chowla theorem (SS Thm 1.3).

Nothing closed; FF-EH_mu remains the single open ingredient.


## 2026-12-15 (fourth pass): diagonal weakening (Cantarini) + literature

Literature check (web):
- M. Cantarini, arXiv:2607.09110 (2026): "Averages of the diagonal Elliott-Halberstam problem
  twisted by Mobius function..."  Defines a DIAGONAL version dEH_mu,log (no max over y, no max
  over a; only the class n == N mod q, y = N) and shows: dEH_mu,log + EH => Goldbach (same
  conclusion as Huang-Li).  Proves weighted-average bounds for the discrepancy under GRH +
  weak Gonek-Hejhal (Sobolev weights: all theta<1; Hoelder-Zygmund: theta >= 1/2 - 2 eps).
- Zenodo 21939906 (2026): points out and repairs a moving-cut omission in Huang-Li's
  argument (their conclusion is recoverable under the original EH_mu hypothesis, but the
  proof needs the moving-endpoint form of EH_mu).
- A. Chatterjee, arXiv:2610.06471 (2026): two-point Chowla for the truncated Mobius
  function over F_q[t] (fixed q).
- Z. Xu, Zenodo 24219323 (2026): survey of conditional approaches to binary Goldbach
  (EH, zero-correlation, Li-Liu), self-contained finite character projection.

Consequence: the FF target may be WEAKENED to the diagonal form

  FF-dEH_mu(theta'): for every monic F, deg F = n,
     sum_{(k,F)=1, deg k <= theta' n} |
         sum_{x == F mod k} Lambda(x) g(F-x) - (1/phi(k)) sum_x Lambda(x) g(F-x) |
     << q^n / n^A,     g in {mu, mu*deg}.

Diagonal restriction: x = F - k y  =>  mu(F-x) = mu(k y) = mu(k) mu(y)  (when (k,y)=1),
so the inner sum becomes  mu(k) * sum_y Lambda(F - k y) mu(y): a single correlation of
Lambda along the linear form F - k y with mu(y) - the max over residue classes is gone.
Still to do: evaluate sum_y Lambda(F-ky) mu(y) by expanding Lambda = mu * deg; this
leads to sum_{y} mu(F-ky) ... mu(y) d-sums = two-point mu correlation with an affine
linear form; the FF "Mobius cancellation on polynomial sequences" (Sawin-Shusterman
arXiv:2008.09905) treats mu(P(y)) for polynomial P - the bilinear mu(y)mu(linear)
remains the open point.


## 2026-12-15 (fifth pass): does the diagonal route need affine-linear Chowla?

Literature: all Chowla-type results over F_q[t] are SHIFT form (mu(f+h)...): Sawin-Shusterman
Thm 1.3 (fixed shifts h_i), Klurman-Mangerel-Teravainen (log-averaged), Chatterjee 2026
(truncated mu).  No affine-linear form mu(a_1 d+b_1) mu(a_2 d+b_2) result found.
The exceptional case m|F of our leftover reduces to shift form (mu(F-md)=mu(m)mu(d-F/m)).

BUT the bookkeeping shows the leftover may not need it at all:

  For fixed k (deg k <= theta'n), D := (1-eta)(n-deg k);
  the "large d" piece has deg d > D, so m=(F-ky)/d has deg m < eta(n-deg k).
  Trivial bound: number of (y,d) terms <= sum_{d>D} #(y in AP mod d)
     <= sum_{d>D} q^{(n-deg k) - deg d} <= q^{eta(n-deg k)} * poly(n).
  Sum over k (deg k <= theta'n): dominated by deg k = theta'n:
     q^{eta(n-theta'n)} * q^{theta'n} = q^{theta'n + eta n (1-theta')}.
  With theta'=1/2+eps: exponent 1/2 + eps + eta/2  << 1  =>  o(q^n/n^A) TRIVIALLY.

So the leftover is harmless; the whole burden is the GOOD range d <= (1-eta)(n-deg k),
where one needs a quantitative Sawin-Shusterman Thm 1.7 with power saving, summed over
all d (there are ~q^{D} of them) and k.  Check the summation: sum_k sum_{d<=D} |sum_{y} mu|
needs a power saving in the SS bound; the main check is whether the accumulated bound is
<= q^n/n^A.  This is the next calculation.


## 2026-12-15 (sixth pass): summation check over d and k

Model the assumed quantitative Sawin-Shusterman bound (mu in AP, power saving):
  (star)  |sum_{y monic, deg y <= m, y == a mod M}| <= q^{m - c (m - deg M)}  (c>0),  deg M <= (1-eta) m.

Good range: deg d <= D = (1-eta) m, m = n - deg k = n - e, deg k = e <= theta' n.
Sum over d (there are ~ q^r of degree r), and use (star):

  fixed k:  sum_{d: deg d <= D} q^{m - c(m - r)}  ~  q^m * sum_{r<=D} q^{r - c(m-r)}
            ~ q^{m(1-c) + (1+c) D}        (dominated by r = D)
            = q^{m (2 - eta - c eta)}.

  sum over k of degree e (number ~ q^e):  exponent  e + (n-e)(2 - eta - c eta)
            = n(2-eta-c eta) - e(1 - eta - c eta)... (decreasing in e when 2-eta-c eta > 1)
            dominated by e=0: q^{n(2 - eta - c eta)}.

Need <= q^n / n^A, i.e.

            2 - eta - c eta <= 1

            <=>  c >= (1 - eta)/eta.

Presentations of SS Thm 1.7 (and their other texts) state the level-of-distribution result as
o(X/|M|) with saving; if the saving exponent c is not >= (1-eta)/eta ~ 1/eta, the naive
summation over all d in the good range loses the saving to the number of moduli q^D.

Verdict of this pass: naive aggregation FAILS unless c >= (1-eta)/eta.
Next: (i) read the exact saving exponent c given by SS Thm 1.7 (Burgess-type, depends on q/p);
(ii) instead of summing over all d individually, use Cauchy-Schwarz over d or dyadic blocks to
keep the modulus-count under control (or restrict to d of a specific range).


## 2026-12-15 (seventh pass): exact quantitative engine from SS (Thm 4.5 / Cor 4.6)

Read Sawin-Shusterman arXiv:1808.04001 HTML: the quantitative form behind Thm 1.7 is
Theorem 4.5 (linear forms in Mobius):

  Fix eps, del>0, 0<beta<1/2, n>=1.  If
      q > ( p n e / min{ eps/(eps+2), eps*del/(eps+del) } )^{2/(1-2 beta)},
  d >= max{ eps m_1..eps m_n, del k_1..del k_n }, pairs (a_i,M_i) in M_{k_i} x M_{m_i}
  with a_i/M_i distinct, then
      sum_{g in M_d} prod_{i=1}^n mu(a_i + g M_i)  <<  |M_d|^{1 - beta/p}.

(n=1 with a=c, M=d gives mu-in-AP: sum_{deg g = d0} mu(a+gM) << q^{d0(1-beta/p)}.)

Consequences for our bookkeeping:
- the saving exponent in the model q^{m-c(m-r)} is c = beta/p (not beta);
- the summation condition c*eta >= 1-eta becomes  eta >= p/(p+beta);
- leftover exponent theta' + eta(1-theta') < 1 iff eta<1 (holds: e.g. beta=0.1, p=3 ->
  eta>=0.968, theta'=1/2+eps: leftover exponent 0.984+eps(1-eta) < 1);
- q-threshold from Thm 4.5, n=1, eps=del=1, beta=0.1, p=3:
      (3*e*3)^{2/0.8} = 24.46^{2.5} ~ 2955.
  q = 3^8 = 6561, 5^5 = 3125 (ok), etc.  Compare 685090 p^2 (SS) - a gain of ~ 10^4.
- Other caveats still to check: uniformity in the residue class a (max over a in the
  diagonal sum), phi(k)-average term, n^A polynomial factors (fine, exponential gaps),
  and the two-point case n=1 suffices for mu-in-AP used in the diagonal argument.


## 2026-12-15 (eighth pass): CORRECTION - the trivial leftover bound was wrong

Redoing the summation with the exact Theorem 4.5 bound (saving beta/p) I found an
arithmetic slip in the sixth/seventh pass:

Claimed: leftover (deg d > (1-eta)(n-e)) <= q^{eta(n-e)}.
Wrong:  sum_{r>D} sum_{d in M_r} q^{(n-e)-r} = sum_{r>D} q^r * q^{n-e-r}
        = (n-e-D) q^{n-e}   (not q^{eta(n-e)} - the number of d of degree r is q^r
        which cancels the AP count q^{-r}).
So the leftover is q^{n-e} * poly, and summing over k gives q^n * poly: NOT o(q^n/n^A).

With Theorem 4.5:  |sum_{z in M_{n-e}, z == a mod d} mu(z)| << q^{(n-e)(1-beta/p)}
uniformly.  Combining with the trivial bound q^{(n-e)-r} (min of the two) and summing
over d (q^r of them):
   r <= (beta/p)(n-e):  contribution ~ q^r * q^{(n-e)(1-beta/p)} -> summed ~ q^{n-e}
   r  > (beta/p)(n-e):  contribution ~ q^r * q^{(n-e)-r} = q^{n-e}, summed ~ n q^{n-e}
Total for fixed k:  <= n poly * q^{n-e}; summing over k (deg e<=theta'n, #k ~ q^e):
   q^n * poly(n) :  polynomial loss only, not a power saving.

=> The naive summation over d (absolute values) cancels the exponential saving.
   (Same issue in SS's own setup is avoided by choosing the divisor ranges / using
   their structure; we do not have that here.)

Possible repairs: Cauchy-Schwarz over d before summing (needs second moment of
mu-sums in AP), or exploit the sign mu(d) across d, or use Theorem 4.5 with n>1
(multi-point version) applied simultaneously to the pairs (d, z).
Status: diagonal route again blocked at the summation step; previous pass's
"looks closable" was based on the wrong leftover bound.


## 2026-12-15 (ninth pass): repair 3 - affine-linear two-point Chowla IS in Thm 4.5

Apply SS Theorem 4.5 with n=2 to the pair of linear forms in the variable z:

  a_1 + z M_1 = z          (M_1 = 1, a_1 = 0)
  a_2 + z M_2 = F - k z    (M_2 = k, a_2 = -F;  mu(F-kz)=mu(kz-F) by units)

Conditions: d = deg z = n-e >= eps*m_2 = eps*e  (ok), and >= del*k_2 = del*n (ok for del<=1);
a_1/M_1 = 0 != -F/k = a_2/M_2.  => Theorem 4.5 gives

   sum_{z in M_{n-e}} mu(z) mu(F - k z)  <<  q^{(n-e)(1 - beta/p)}.

So the two-point affine-linear Chowla correlation IS available (contradicting the
earlier fifth-pass claim that it is "not in the literature") - Thm 4.5 is exactly a
linear-forms version.

What remains: our diagonal S(k) has Lambda on one side, not mu:
   S(k) = mu(k) sum_z Lambda(F-kz) mu(z).
Expanding Lambda = mu * deg reproduces the d-summation obstruction of pass 8
(summing |...| over d of degree r, with q^r divisors, cancels the exponential saving).

Next: mimic Sawin-Shusterman's treatment of Lambda in their Theorem 1.1 proof (they
expand one Lambda and organise the divisor sum with Thm 4.5), and check whether the
extra k-sum (deg k <= theta'n) can be absorbed within that architecture.


## 2026-12-15 (tenth pass): SS Corollary 6.1 - the Lambda x mu linear-form bound

Found the exact tool in SS (Section 6.1, Cor 6.1).  Statement (abridged):

  Fix eps~, del~>0, 0<alpha<1, 0<beta<1/2, n>=1; q > (p(n+1)e max(1+(2+2a+4 eps~^-1)/(1-a),
   (1+a+2 eps~^-1+2 del~^-1)/(1-a)))^{2/(1-2 beta)}.  Let d >= max{eps~ m_i, del~ k_i},
  pairs (a_i,M_i) distinct coprime.  Let m <= alpha*d, k < m+d, M in M_m, a in M_k
  coprime, (a,M) distinct.  Then
      sum_{g in M_d} Lambda(a + g M) prod_{i=1}^n mu(a_i + g M_i)
          << |M_d|^{1 - beta(1-alpha)/(2p)}.

Our diagonal inner sum: S(k) = mu(k) sum_{z in M_{n-e}} Lambda(F - k z) mu(z).
Take variable z (d = n-e), M = k (m = e), a = -F mod M (class), and the mu factor
mu(z) = mu(0 + z*1) (M_1=1, a_1=0).  Cor 6.1 applies provided m = e <= alpha*(n-e),
i.e.  e <= E := alpha n/(1+alpha), and gives

    S(k) << q^{(n-e)(1 - c)},     c := beta(1-alpha)/(2p).

Summing over k of degree e <= E (#k ~ q^e):
    sum_{e<=E} q^e q^{(n-e)(1-c)} = q^{n(1-c)+E c} = q^{n(1 - c/(1+alpha))},
    i.e. EXPONENTIAL saving q^{-n c/(1+alpha)}:  o(q^n/n^A).  [good]

TWO RESIDUAL PROBLEMS:
 (1) E = alpha n/(1+alpha) < n/2 strictly (for any alpha<1) while we need theta' n,
     theta' = 1/2 + eps: the range e in (E, theta' n] is NOT covered by Cor 6.1 (its
     condition m <= alpha d fails there).  Need a separate argument for k of degree
     ~n/2+, or a symmetric version of Cor 6.1 (with Lambda not on the M side).
 (2) q-threshold from Cor 6.1 blows up as alpha -> 1 (needed to push E -> n/2):
     e.g. alpha=0.9, eps~=del~=1, beta=0.1, n=1, p=3: factor max ~79,
     q > (3*2*e*79)^{2.5} ~ 6e7.  So the threshold is huge (worse than 685090 p^2 for
     small p, comparable for large p).
