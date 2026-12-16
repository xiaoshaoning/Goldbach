## RESOLVED (2026-12-15): degree-slice proof of the boundary case

The earlier degree-split attempts below missed that only the top band of slices
needs Cor. 6.1; the rest is trivially small once alpha is chosen STRICTLY larger
than theta'/(1-theta') and delta_tilde < 1.

Setup: F monic deg n, k monic deg e, e <= theta' n, d=n-e, (k,F)=1.
Write F = a + k Q (a = F mod k, deg a<e, Q in M_d).  z in M_d <-> g := Q-z of
degree < d, and F-kz = a + k g.  Sort by D = deg g:
  S_D = sum_{c_0 in F_q^*} sum_{h in M_D} Lambda(a + c_0 k h) mu(Q - c_0 h).
For D >= D0 := max{delta_tilde d, e/alpha} this is a Cor. 6.1 sum in h with
Lambda-form (a, c_0 k) (m=e, deg a<e) and mu-form (Q, -c_0) (m_1=0, k_1=d):
conditions D>=delta_tilde d, e<=alpha D, deg a < e <= e+D, d != D, pairs
distinct/coprime all hold.  Hence |S_D| << q^{D(1-c)}, c=beta(1-alpha)/(2p).
For D < D0, trivially |S_D| <= n q^{D+1}, so sum_{D<D0}|S_D| <= n q^{D0+1}.
Since e<=theta' n gives e/d <= theta'/(1-theta'), choosing delta_tilde<1 and
alpha > theta'/(1-theta') gives D0 <= (1-c')d.  Therefore
  |S(k)| <= n q^{D0+1} + sum_{D>=D0} q^{D(1-c)} << q^{d(1-c'')}, c''>0.
No hypothesis (BC) is needed.  The k=1 term (e=0) is the average term S_tot,
bounded in Step 4 of the note.

Threshold: with delta_tilde=0.99, eps_tilde large, alpha just above
theta'/(1-theta') and the standard beta->0 optimisation, max(Bagshaw,Cor6.1)
constant is ~69,500 p^2 < 75,353 p^2 (margin absorbs the strict alpha margin).
Code check: bc_lemma_check.py (slice identity + parameter regimes on F_3[t]).
Note ff_goldbach_note.tex updated: Lemma lem:BC replaces Definition (BC),
Theorem thm:dEH no longer assumes (BC).

---

# Cor. 6.1 boundary case: degree-split attempt (2026-12-15)

Target: S(k) = sum_{z in M_d} Lambda(F - k z) mu(z), deg F = n, deg k = e, d = n - e.
Here deg(F - k z) =: j varies with z (j < n since leading terms cancel).

Degree split: for f = F - kz in M_j (j<n) the condition z in M_d is equivalent to
f == F mod k, and the sum over z with deg(F-kz)=j becomes

    sum_{f == F mod k, deg f = j} Lambda(f) mu((F-f)/k).

Write a = F mod k (deg a < e), g = (f-a)/k in M_{d'} with d' = j - e, and
q_F = (F-a)/k in M_d.  Then the inner is a Cor. 6.1 sum with variable g of degree d':
  Lambda form: Lambda(a + k g)   (m = e, deg a < e  =>  deg a < m + d' holds)
  mu form:     mu(q_F - g)       (M_1 = 1, a_1 = q_F, deg a_1 = d)
Conditions of Cor 6.1:
  (i)  m <= alpha d'   <=>  d' >= e/alpha   (alpha = theta'/(1-theta') ~ 0.92)
  (ii) d' >= delta~ * deg a_1 = delta~ d
  (iii) k_1 != d' + m_1: d != d'.
For d' >= max(e/alpha, delta~ d): Cor 6.1 applies:
   |sum_{g in M_{d'}} Lambda(a+kg) mu(q_F-g)| << q^{d'(1-c)}.
Summing over d' <= d-1 (dominated d'=d-1) gives q^{(d-1)(1-c)} for fixed k; summing
over k (deg e <= theta' n) gives q^{n(1 - c(1-theta'))}  => the desired saving.

Leftover ranges (NOT covered by Cor 6.1):
  (A) d' < delta~ d:    trivial bound  =>  exponent theta'(2-delta~) + delta~ ; needs
      delta~ < 0.082. That forces the Cor 6.1 threshold factor 2/delta~ >= 24 and
      the q-threshold becomes ~ 2.9e7 at p=3 (worse than 685090 p^2).
  (B) d' < e/alpha:     for d'<= e no alpha'<1 with e <= alpha' d' exists at all.
      Trivial bound for d'<=e: per-k count q^{2e}; with q^e moduli: q^{3e}:
      exponent 3 theta' n = 1.44 n > n : fails.
  (B') e < d' < e/alpha: Cor 6.1 with alpha' = e/d' in (alpha,1) possible, but the
      threshold has (1-alpha')^{-1} <= d'/(d'-e) which blows as d' -> e; dyadic sum
      over d' gives a divergent threshold near d'=e (the alpha->1 blow-up again).

=> the degree split recovers the saving on the bulk range d' in [max(e/alpha, delta~ d), d]
   but neither (A) nor (B) is affordable.  No proof of the boundary case obtained.


## More samples for the boundary saving (q=3)

  n=6, e=1, d=5: 20 random coprime (F,k);  q^d=243
      mean |S| = 16.8  (mean/q^d = 0.069), median 16, max 37 (0.152)
  n=7, e=2, d=5: 20 random coprime (F,k);
      mean |S| = 12.6  (mean/q^d = 0.052), median 10, max 32 (0.132)

So the boundary sums are bounded by ~ 0.07 q^d on average (max ~0.15 q^d):
consistent with a power saving, but no proof.


## Top-degree slice works; lower slices still fail

If one restricts to x of exact degree n-1 (i.e. g in M_{d-1}), then in the Cor 6.1
application with variable g: d' = d-1, so the mu-pair condition d' >= delta~ * deg a_1
= delta~ d holds with ANY delta~ <= 1 - 1/d (e.g. delta~=0.9 for d>=10), and
m = e <= alpha d' = alpha(d-1) <=> e <= theta' n - alpha (slightly below theta'n).
So Cor 6.1 DOES apply to the top-degree slice x in M_{n-1}:
    |sum_{x in M_{n-1}, x == F (k)} Lambda(x) mu(F-x)| << q^{(d-1)(1-c)}.
Similarly for x in M_{n-t} as long as t <= (1 - delta~) d (~0.1 d with delta~=0.9).

But the lower degrees x with deg x < n - (1-delta~) d cannot be handled: trivial bound
on that range q^{n-(1-delta~)d} times q^{theta' n} moduli = q^{n + theta'n - (1-delta~)d}
exponent = 1 + theta' - (1-delta~)(1-theta') > 1 for theta'~0.48, delta~=0.9
(1+0.48-0.1*0.52 = 1.43).  So the truncation-tails are still stuck.


## Re-check: the accessible d'-range is only the top corner

Threshold for Cor 6.1: d' >= max(e/alpha, delta~ d),  d = n-e.
  e ~ theta' n ~ 0.48n:  e/alpha ~ 0.52n ; delta~ d = 0.9*0.52n ~ 0.47n -> max ~0.52n.
  so only d' >= 0.52n of the range d'<=d-1~0.52n-1 is covered: essentially ONE slice.
  e small: delta~ d ~ 0.9n: only d' >= 0.9n covered.
So the Cor 6.1-accessible range is the top corner (d' near d), NOT the bulk.
The complement (d' < max(e/alpha, delta~ d)) is most of the range and cannot be
handled by the trivial bound nor by Thm 4.5 alone (mu-only) - it needs a Lambda-type
input on these ranges.  Boundary gap therefore is larger than "a tail".
