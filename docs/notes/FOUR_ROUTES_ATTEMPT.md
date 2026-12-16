# Four possible routes to the exact q>75353p^2 threshold, tried one by one

## Route 1: Special resultant/discriminant degree bound (reduce n_forms factor)

SS22 Proposition 4.3 bounds the product-discriminant degree by
    d(E_r) <= n_forms * max{d+2d/eps, d/delta+d/eps}              (4.24)
where each factor E_r^(i) comes from the discriminant/resultant of the
linear form a_i+gM_i.  To close the E=3 window at the best admissible
theta'=0.473684, m0_max=0.01333, one would need an effective factor
    n_eff <= m0*sqrt(75353)/3 ~ 1.22.
In our long-divisor product
    mu(c) mu(F-dc)
both linear forms have nonconstant, squarefree discriminants: neither
E_r^(1) nor E_r^(2) vanishes identically in our range (e.g. at small
finite cases the product discriminant moduli are visibly nonconstant).
Even a very optimistic degree split with one factor contributing only
~0.2 of the max still gives n_eff ~1.2, at the very boundary; the actual
forms have comparable coefficient degrees e and s+e (~both proportional
to n), so their discriminant degrees are comparable and n_eff ~2, not
<=1.22.  No algebraic identity makes one discriminant constant.  Verdict:
not achievable by degree bookkeeping alone; would require a new
cancellation estimate that does not bound the two factors separately.

## Route 2: Decompose the long-divisor product into single-mu forms

The long term is
    sum_{c: dc==a mod k} mu(c) mu(F-dc)  (with c0 etc).
We need reduce this to single-mu linear forms in one variable so that
SS22 Theorem 4.5 with n_forms=1 (or Theorem 1.7) applies.
- Expanding one mu by Mobius inversion gives a double divisor sum, not a
  single-mu form; the added modulus has squarefree constraint and the
  other mu remains.
- Summing over c via additive characters mod k to remove the congruence
  gives a twisted product mu(c)mu(F-dc)ψ(c), which is not covered by
  Theorem 1.7/4.5 (Theorem 1.8 only handles single mu times inverse
  additive characters mod squarefree M).
- Treating c as a parameter and using SS22 Theorem 1.7 for mu(F-dc)
  fails because F-dc is a short-interval slice (fixed high coefficients),
  not a full monic AP coset.
- Our incidence homology/affine-fibration recursion does not separate the
  two mu's; it maps them into the same two-variable problem.
Verdict: no algebraic decomposition to single-mu has been found; the
product is genuinely two-point here.

## Route 3: A new multi-linear-forms theorem with a finer invariant

The needed sharpening can be stated cleanly.  One would need a variant of
SS22 Prop. 4.3 in which the q-threshold uses a **weighted** discriminant
degree
    d_w(E_r) = d(E_r^(1)) + d(E_r^(2))   (or sum of individual degrees)
rather than `n_forms * max_i(...)`, and with the result for n=2 proved at
the actual degrees k_i,m_i rather than the worst-case maxima.  For our
pair, the conditions are:
    d_v >= max{eps e, delta n}  (dominating form2 constants),
    d_v >= eps(s+e),
with d_v=D-s; the actual discriminant degrees depend on e,s,n.
A finer theorem would need to bound the resultant degrees of
    c0+kg  and  F-dc0-dkg
directly and combine them.  This is plausible as a research project, but
we have no proof; in particular the proof of Prop. 4.3 uses the crude sum
bound (4.24) essentially to control the LCM U_r of pairwise gcds of the
E_i and the common modulus E_r.  Replacing n max by the actual sum changes
only a constant factor for fixed n=2 (the two degrees are comparable);
it cannot reach n_eff<=1.22.  A truly different invariant (e.g. using that
one form has much smaller coefficient degree k1<e while the other has
k2=n) would require redoing the pairwise gcd/character step, not merely
optimizing (4.24).  Verdict: open; no mechanism found.

## Route 4: Separate asymptotic-in-n argument at each residual field

Residual fields after SS22 Thm 4.5 + SS22 main theorem include:
- E=3: primes p with 75353<p<202500 (thousands; q=p^3),
- E=4: primes p in ~(275,600) (many),
- E=5: small primes 43..83,
- E=13,14 with p=3 (q=3^13,3^14).
For a fixed residual field q, n still tends to infinity.  Finite
computation for bounded n cannot prove the asymptotic Goldbach/twin
statements at that fixed q.
Options considered:
- Apply SS22 Theorem 1.7 (single mu in arbitrary AP): handles the
  single-mu parts but not the product Lambda x mu; same obstruction.
- Apply Bagshaw FF-EH at a smaller theta' to make SS22 Thm4.5 coverage
  easier: Bagshaw requires theta' >=0.4737, so cannot lower theta' enough
  (needed m0_max ~0.022 vs max0.0133 at E3).
- Enlarge the base field to F_{q^m} and descend: no descent of Möbius
  bounds from extensions to F_q.
- Use direct finite-field computation / coding theory bound: state space
  grows with n; no finite verification proves n->infinity.
- Original Lemma BC: its coprime tail obstruction is uniform in q and
  not fixed by choosing small q.
Verdict: no separate asymptotic method available; residual fields remain
open and require a genuinely new fixed-q estimate.

## Overall

None of the four routes closes the exact q>75353p^2 threshold with
current tools.  Route 3 (a genuine new multi-linear-forms theorem beyond
the crude n max sum) and Route 4 (new fixed-q product estimates) are the
only mathematically substantive directions; Routes 1 and 2 are structurally
blocked.
