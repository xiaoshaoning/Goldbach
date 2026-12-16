# Twin primes over F_q[t] via the same method (pursuit note, 2026-12-15)

UPDATE (later same day): the low-degree range d'<d0' left open below is now closed
by the same degree-slice argument as in the Goldbach boundary lemma (take
eps_tilde, delta_tilde < 1/alpha0 = (1-theta')/theta' and alpha > theta'/(1-theta')).
Optimising (theta=0.523366, theta'=0.476635, eps_tilde=delta_tilde just below
(1-theta')/theta'=1.098) gives the twin-prime threshold q > 211540 p^2 (checked by
scripts/twin_param_check.py), not 75353 p^2; the constraint eps,delta<1/alpha_0
is forced by Thm 4.5 of SS and is intrinsic to this method; the statements below
about 75353 p^2 are superseded.

Goal: can the Huang-Li/diagonal machinery used for Goldbach (ff_goldbach_note.tex,
q > 75353 p^2) give an improved threshold for twin primes?
Published: Sawin-Shusterman Thm 1.1: q > 685090 p^2 (via Chowla k-point).

## Ingredient 1: the reduction (Z: Murty-Vatwani 2017)

Over Z, Murty-Vatwani (J. Number Theory 180 (2017) 643-659) prove: EH(theta) plus a
Mobius-twisted hypothesis on shifted primes  Lambda(n) mu(n+h)  in arithmetic
progressions (fixed h != 0) => infinitely many primes p with p+h prime.
The FF analogue is the same statement in degree language; it is NOT written here by us
(analogous to transfer H of the Goldbach note, which was also cited from HL).

Define for fixed monic h (deg h =: H, fixed):
  FF-EH_mu^h(theta'):  for all A, all n:
     sum_{deg k <= theta' n} max_{a mod k} |
        sum_{x == a (k), deg x < n} Lambda(x) mu(x+h)
        - (1/phi(k)) sum_{deg x<n} Lambda(x) mu(x+h) |  << q^n / n^A.

## Ingredient 2: FF-EH_mu^h(theta'<1/2) from Sawin-Shusterman Cor. 6.1

For k of degree e <= theta' n and a mod k: write x = a + k y (deg a < e, y in M_{d-e}).
Then the AP sum over x in M_d equals a sum over y with two linear forms in y:
  Lambda(a + k y) * mu((a + h) + k y).
Apply SS Cor. 6.1 with variable y (degree d' = d-e):
  Lambda-form: (a, k): deg a < e = m, so deg a < m + d',  m <= alpha d' iff d' >= e/alpha;
  mu-form:     (a+h, k): deg(a+h) <= max(e, H) ... condition d' >= delta~ deg(a+h);
  pairs distinct; k_i != d' + m_i: ...
Bound:  | sum_{y in M_{d'}} Lambda(a+ky) mu(a+h+ky) | << |M_{d'}|^{1-c},
        c = beta(1-alpha)/(2p),   for d' >= max(e/alpha, delta~ max(e,H)).

Sum over d (dominated by d=n-1) gives, for fixed k with e <= theta' n:
  | sum_{x == a(k), deg x<n} Lambda(x) mu(x+h) | << q^{(n-e)(1-c)},
and summing over k (q^e of degree e) as in the Goldbach dEH:
  sum_k (...) << q^{n(1 - c/(1+alpha))} = o(q^n/n^A).
The average term is handled by Cor. 6.1 with variable x over M_d (forms (0,1),(h,1)),
for d >= delta~ H, and trivially below; |sum_{deg x<n} Lambda(x)mu(x+h)| << q^{n(1-c)}.

=> FF-EH_mu^h(theta') holds for theta' < 1/2 under the same Cor. 6.1 threshold as in
ff_goldbach_note.tex.  Also note: in this application there is NO boundary issue
deg a = m+d, since deg a < e = m and the variable is y with two forms of the same
modulus k.

## Ingredient 3: Assembly

Combine with Bagshaw Thm 2.6 (FF-EH(theta), theta = 1/2 + delta < 1/2 + 1/38) and
optimise theta + theta' = 1 as in the Goldbach note:
  [SUPERSEDED: the optimum below ignores the slicing constraint on eps,delta;
  with the degree-slice lemma the twin threshold is q > 211540 p^2, see the
  header and ff_goldbach_note.tex, Prop. 7.1 / Theorem thm:twin-transfer.]
  optimum theta = 0.5214 (delta = 0.0214), threshold  q > 75353 p^2,
i.e. the same threshold as our Goldbach theorem:
  for q > 75353 p^2, every fixed h has infinitely many f with f and f+h irreducible.

## Numerical sanity (q=3): S_d(h) = sum_{x in M_d} Lambda(x) mu(x+h)

  h = 1: d=3: |S|=3/27=0.111; d=4: 21/81=0.259; d=5: 42/243=0.173; d=6: 78/729=0.107
  h = t: d=3: 0.111; d=4: 0.000; d=5: 0.037; d=6: 0.058
Cancellation relative to q^d is visible (~0.04-0.26).

## Caveats
 - [RESOLVED] The FF Murty-Vatwani transfer is now written out in
   `ff_goldbach_note.tex` (Theorem thm:twin-transfer); the low-degree range is
   closed by the degree-slice lemma.  The original caveats below are historical.
 - Sign/monic normalisations for a+h as a form's constant term (same class as the
   remark in the Goldbach note).
 - Numerics at q=3 are tiny; the saving exponent c is only qualitative.

## Parameter optimization and analytic limit (latest)

Reoptimizing Prop. 7.1 gives:
- `theta'=0.476635`, `theta=0.523366`, `c'=10^{-6}`;
- `M=84.5991`, Cor. 6.1 factor `(2 e M)^2 = 211534`;
- Bagshaw factor at `theta=0.523366` is `211255.5`;
- hence the twin theorem holds for `q > 211540 p^2`
  (improving the earlier constant).

The Lean file `lean/Goldbach/TwinThreshold.lean` formalizes the rational
arithmetic for this threshold (using rational bound `e<2.71828`).
Further parameter tuning within Prop. 7.1 cannot materially improve the
constant (the maximum of the two factors is near-balanced at ~211530).
A genuine improvement toward `75353 p^2` would require eliminating the
SS22 Theorem 4.5 constraint `tilde_eps,tilde_delta < 1/alpha_0`, i.e. a
uniform linear-forms estimate without the modulus-degree loss.
