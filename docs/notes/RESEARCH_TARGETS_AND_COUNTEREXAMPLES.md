# Research targets and counterexample structures

This note focuses the machinery programme on three falsifiable targets and
four structural counterexamples/obstructions distilled from the finite
experiments.

## 1. Precise research targets

### Target T1: Coprime-restricted Mobius slice (Coprime-UABS)

For fixed odd prime power `q`, monic `Q,k`, `D=deg h`, let
\[
 S_D^{\rm cop}(Q;k)
   =\sum_{\substack{h\in\M_D\\(Q-h,k)=1}}\mu(Q-h).
\]
**Target T1 (poly).** There exist `C(q)>0` and `C>=0` such that uniformly
for all monic `Q,k`, all `D<deg Q`,
\[
 |S_D^{\rm cop}(Q;k)| \le C(q)\,(\deg Q)^C\,q^{D/2}.
\]
(The `d^C` loss is harmless for the FF transfer; even `q^{D/2+eps}` with
fixed `q` would give an exponential saving.)

**Why this target.** The chain-level local complex
\[
 C(f;k)=\bigotimes_{P\mid f}C_P(k),\qquad
 C_P(k)=[Q\xrightarrow{\mathrm{id}}Q]\ \text{if }P\mid k\text{ or }v_P(f)\ge2,
 \quad C_P(k)=Q[1]\ \text{otherwise},
\]
satisfies `chi(C(f;k))=mu(f)1_{(f,k)=1}`.  Thus T1 is the exact analytic
vanishing estimate for the Euler trace of the relative complex
`C^{cop}_bullet(Q;k)=direct sum_h C(Q-h;k)`.  It is the coprime-restricted
companion of UABS; combining it with the divisor expansion of `Lambda(a+kh)`
and Sawin-type short-divisor bounds is the intended route to repairing
Lemma BC.

**Finite evidence.** Local-complex Euler/homology checks: 1120 pairs
(F_3, deg<=3) and 806 pairs (F_5, deg<=2), 0 mismatches.  The naive
dimension ratio is modest on small boxes (max chain/hom 9 for F_3, 4 for
F_5), but no asymptotic uniformity is proved.

**How to falsify/refute T1.** Find `q,Q,k,D` with
`|S_D^{cop}| / q^{D/2}` growing faster than any polynomial in `deg Q`;
finite searches at larger `p,D,k` could disprove the polynomial form.

### Target T2: Uniform growing-conductor Witt-character L-infinity bound

**Restricted theorem (proved).**  For every fixed finite conductor bound
`L<=L0` (in particular `L<=p`), T2 holds uniformly in `d`:
`|B_L(R)| <= C(q,L0) d^{L0-1} q^{(d-L)/2}`.  The proof is in
`WITT_BOUNDED_CONDUCTOR_THEOREM.md` (principal char + Weil root bound for
nonprincipal chars + Fourier inversion).  The open part is uniformity as
`L->infty` (where `q^{L/2}` and `d^{L}` cannot be absorbed).

Let `G_L=(F_q[t]/t^L)^x = H x U_L`, `H=F_q^x`,
`U_L=1+tF_q[t]/t^L` (order `q^{L-1}`, a p-group).  For monic degree-`d`
polynomials `f` with `f(0)!=0`, define for `R in U_L`
\[
 a_d(r)=\sum_{\substack{g\in\M_d\\ g\equiv r\ (t^L)}}\mu(g),\qquad
 B_L(R)=\sum_{s\in H}a_d(sR).
\]
Equivalently, if `c_d(chi)=[z^d]1/L(z,chi)` for `chi in U_L^v`,
\[
 B_L(R)=\frac1{|U_L|}\sum_{\chi\in U_L^\vee}
          \overline{\chi(R)}\,c_d(\chi).
\]
**Target T2 (Witt-uniform L-infinity).** For fixed `q` there exist
`C(q)>0,C>=0` such that for all `L,d`,
\[
 \max_{R\in U_L}|B_L(R)|
   \le C(q)\,d^C\,q^{(d-L)/2}.
\]
(For `L>d` interpret via the exact degree/valuation split; the main regime
is `L=d-D+1`.)

**Relation to UABS.** The reciprocal/valuation split reduces the `v_t=0`
slice sum to `B_L(R)` with `L=d-D+1`; `v_t=1` reduces to `d-1` with
sign, `v_t>=2` vanishes.  Thus T2 implies UABS (up to scalar/valuation
terms), which implies Lemma BC and the exact FF threshold.

**Finite evidence / obstruction.** `scripts/ff_witt_conductor_probe.py`:
after projecting to characters trivial on `K_L=1+t^{L-1}F_q`,
the exact-conductor-`L` residual carries almost all RMS for `L>=3`
(`0.97-1.0` for p=3/5, `0.78-0.91` for p=3,L=4); conductor truncation
does not reduce T2 to a fixed low-conductor problem.  Finite Plancherel
data are consistent with T2 constants of order 1-2.

### Target T3: Uniform slice Betti/small-model or cross-h differential

For the affine-box family complex
\[
 C_\bullet(Q)=\bigoplus_{h\in\M_D}\widetilde C_\bullet(\Delta(P_{Q-h}))
\]
one has `chi(C_bullet(Q))=S(Q)`.  The family homology rank equals the
number of squarefree `Q-h` (roughly `q^D`), while the chain dimension is
larger; Euler cancellation is much stronger than homology compression.

**Target T3a (small model).** Construct a complex
`C_•^{small}(Q)` of total dimension `poly(d) q^{D/2}` (or with Euler trace
computable from a bounded number of Betti classes), functorially in `Q`,
whose Euler characteristic is `S(Q)` and whose homology encodes the
discriminant-sheaf trace.

**Target T3b (cross-h/Mayer--Vietoris differential).** Construct a Čech or
Mayer--Vietoris bicomplex over the divisor cover `{(h,g): g|Q-h}` whose
total Euler characteristic is `S(Q)` and whose differential couples
different fibers `h`.  Such a gluing could reduce the direct-sum homology
rank; naive poset identification fails (see C1).

Finite data (`ff_family_complex_probe.py`): F_3 average chain/hom ~8 and
`|Euler|/sum|Euler|` ~0.024-0.037; F_5 ratio ~3 and ~0.03-0.12.  Per-fiber
Morse reduction cannot remove the `~q^D` homology classes--one needs genuine
cross-fiber differentials.

## 2. Counterexample and obstruction structures

### C1: Naive common-divisor gluing fails Euler preservation

The poset `P_glue(Q,D)` of pairs `(h,g)` with `1<g<Q-h` proper divisor,
ordered by strict divisor incidence `g|g'` (allowing `h` to change) does
not satisfy `tilde chi(P_glue)=S(Q)`: in `F_3[t]`, `Q=t^d`, all `D`, it
matches only 2/9 cases; worst `Q=t^3,D=3`: reduced chi `308` vs `S(Q)=-3`.
A compatibility variant (`h≡h' mod g'`) also fails (`92` vs `-3`).
Reasons: empty open divisor complexes (prime `f`) carry `H_{-1}` with
`mu=-1`, and gluing subtracts intersection Euler characteristics.  Any
correct glued complex needs explicit boundary/intersection terms.

### C2: Per-fiber Morse compression cannot give a small model

For `C_bullet(Q)`, each squarefree `Q-h` contributes one homology class
(degree `omega-2`), so total homology rank grows like `q^D`; signed Euler
cancellation is ~25-42x (F_3) and ~8-30x (F_5) larger than homology
compression.  Thus Morse reduction inside each fiber preserves the huge
homology rank and cannot produce a `poly(d)`-dimensional model.

### C3: Conductor truncation fails

The top-conductor residual carries ~`100%` of RMS for `L=3` and ~`80-90%`
for `L=4`; low-conductor characters do not dominate.  Therefore a proof of
T2 cannot start by truncating the character tower to bounded conductor.
It must bound the top Artin--Schreier--Witt conductor directly (or use a
different uniform sheaf/monodromy argument).

### C4: The coprime local complex has exponential chain dimension

For `C(f;k)`, an acyclic local factor doubles chain dimension while
contributing zero Euler characteristic; for `f` sharing many primes with
`k`, chain dimension is `2^{omega}` times the squarefree fiber.  Finite
max chain/hom ratio reaches 9 (F_3) and 4 (F_5).  Thus the local complex is
an exact model but not automatically a small one; proving T1 requires
either a cancellation/Morse reduction in the acyclic factors or a relative
cohomology vanishing theorem.

## 3. Logical implications and suggested proof routes

- T2 (Witt-uniform L-infinity) + reciprocal valuation split + local complex
  => UABS/Coprime-UABS => Lemma BC / FF exact threshold.
- T1 (Coprime-UABS) + Lambda divisor expansion/short-divisor Sawin estimate
  => Lemma BC (coprime-restricted Lambda x mu).
- T3a/T3b => T1 (if the small complex preserves Euler trace and has
  controlled Betti ranks/Frobenius phases).
- C1/C2 show that a **direct-sum/Morse/naive-poset** approach cannot prove
  T3; a Čech/Mayer--Vietoris or relative-sheaf construction is required.
- C3 shows that **conductor truncation** cannot prove T2; a direct
  topology on `U_L`/uniform Artin--Schreier--Witt sheaf bound is needed.
- C4 shows that the **coprime local complex** must be accompanied by an
  acyclic-factor reduction/relative vanishing estimate.

## 4. Next experiments/proofs

1. Compute the exact Čech/Mayer--Vietoris bicomplex of the divisor cover
   `V_g={h:g|Q-h}` for small `Q,D` and test whether adding intersection
   corrections restores Euler characteristic while reducing homology.
2. Test T1/T2 at larger finite fields/degrees to see whether ratios remain
   bounded or show any polynomial/linear trend; specifically search for
   counterexamples to polynomial forms.
3. Restrict T2 to `L<=p` (truncated logarithm) and try a direct finite
   field exponential-sum bound for the additive character transform; even
   a proof for `L<=p` with uniform `q` would be a new theorem.
4. Relate T1 over Dedekind/affine elliptic curves to P_E(T) coefficients
   and class-group characters; look for a restricted `g=1` theorem.
5. Formalize T1/T2/T3 as Lean definitions/propositions (with analytic
   inputs as conditions) so future proof progress is machine-checkable.


## 5. Finite scaling probe for T1 (Coprime-UABS)

`scripts/ff_coprime_uabs_probe.py` enumerates all monic `Q` of degree
`<=4` in `F_3[t]` and `<=3` in `F_5[t]`, all monic squarefree `k` up to
that degree, and all boxes `D`, computing
`|S_D^{cop}(Q;k)| / q^{D/2}`.

Results:
- `F_3`: maximum ratios per `deg Q` are `1.732, 1.333, 1.732, 1.333`
  (`492, 2214, 8856, 33210` checks), no growth trend.
- `F_5`: maxima `2.236, 3.200, 2.504` (`1260, 9450, 63000` checks).

These finite ratios are consistent with T1 (constant/polynomial loss) and
show no counterexample up to these ranges.  They cannot prove uniformity.


## 6. Step 1 result: exact Čech resolution exists but is split/no compression

`scripts/ff_cech_mv_probe.py` constructs the exact Čech double complex of
the divisor cover `V_g={h:g|Q-h}` with coefficient complex
`F_h=\widetilde C_*(\Delta(P_{Q-h}))`.  Since every `h` lies in the cover
set `V_{Q-h}`, the horizontal complex for each fixed `h` is the
(non-augmented) full simplex on the `m=|Div_all(Q-h)|` divisors of `Q-h`.
That simplex has Euler characteristic `1` and homology `Q` in degree 0;
therefore:
- total Euler characteristic = `sum_h chi(F_h) = S(Q)` exactly;
- total homology rank = number of squarefree fibers (#squarefree `Q-h`);
- chain dimension is multiplied by `2^m - 1` (exponential in `omega(Q-h)`).

Finite values (`F_3[t]`, `Q=t^d`, `d<=3`):
`Q=t^3,D=3`: `S(Q)=-3`, homology rank `21`, sum expansion factor `1135`,
max factor `255`; `Q=t^3,D=1`: factor `261`, max `255`.

Conclusion: a genuine exact Čech resolution exists and preserves Euler
characteristic/homology, but because the coefficient system is split by
`h` (restriction maps preserve the `h` label), it **increases** chain
dimension and does not reduce the `#squarefree` homology rank.  Compression
requires a non-split quotient/relative differential that genuinely mixes
different `h` fibers (not merely the split one).  Together with C1 (naive
glued poset fails), this sharpens T3b: one needs an explicit quotient/
Mayer--Vietoris map with non-split boundary corrections, not just a cover
resolution.


## 7. Two-fiber Mayer--Vietoris: common-divisor intersections are cones

`scripts/ff_two_fiber_mv_probe.py` examines two fibers `F_h,F_{h'}`.

For `f=Q-h`, `f'=Q-h'` of the same monic degree `d`, `f-f'=h'-h` has
degree `<d`, so `g=gcd(f,f')` has degree `<d`.  The common vertices of
`Delta(P_f)` and `Delta(P_{f'})` are divisors `1<e|g`, and if `g` is
nonconstant then `g` itself is a common proper divisor of `f,f'` and is the
maximum of the common-divisor subposet.  Hence the intersection complex is
a cone with apex `g`, so its reduced homology vanishes and its reduced
Euler characteristic is 0.

Consequences:
- the two-fiber Mayer--Vietoris mapping cone of the inclusion has Euler
  characteristic `mu(f)+mu(f')` (no correction term), and its homology is
  isomorphic to the direct sum of the two fiber homologies;
- gluing along common divisors is **homologically trivial** for pairs:
  it cannot reduce the direct-sum homology rank.

Finite check (`F_3[t]`, degree `<=3`): for `Q=t^3,D=2`, `9` of `36` pairs
have nonconstant `gcd(g)`; all `9` intersection complexes are cones
(reduced homology zero), `27` have `gcd=1`.

This explains why neither naive poset gluing (C1) nor split Čech/MV
gluing (§6) compresses: the natural intersection subcomplexes carry no
reduced homology to glue.  Any homological compression must use a
non-topological chain map (spectral/Fourier operator) between fibers, not
just common-divisor identifications.


## 8. Non-topological cross differential: toy two-fiber success

Since natural common-divisor gluing is homologically trivial, the only
route for T3b is a non-split chain map between fiber complexes.  A toy
example verifies this is algebraically possible on actual order complexes.

`scripts/ff_cross_differential_probe.py` uses `F_3[t]`, `Q=t^3+t^2`,
and two slices:
- `h=t^2+t`: `f=t^3+2t` squarefree with 3 linear factors,
  `Delta(P_f) ~ S^1`; chain dims `C_-1=1,C0=6,C1=6`,
  homology `(H_-1,H0,H1)=(0,0,1)`;
- `h'=t^2+2t`: `f'=t^3+t` squarefree with 2 factors,
  `Delta(P_{f'}) ~ S^0`; chain dims `C_-1=1,C0=2,C1=0`,
  homology `(0,1,0)`.

Define a degree `-1` chain map `phi: F_f -> F_{f'}[1]` by sending one
edge of the `S^1` cycle to the reduced cycle `(1,-1)` in `C_0(F_{f'})`
(other edges map to 0).  Then:
- chain-map condition `d_B phi_1 + phi_0 d_A = 0` holds;
- the total differential `d = diag(d_f,d_f') + phi` satisfies `d^2=0`;
- direct-sum homology `(H_-1,H0,H1)=(0,1,1)`;
- with `phi`, homology becomes `(0,0,0)`;
- Euler characteristic remains `0` in both cases.

This proves the algebraic feasibility of a non-topological cross-fiber
differential that cancels consecutive sphere classes while preserving the
Euler trace.  It is only a two-fiber toy model: the open problem is to
construct a **uniform, arithmetic, globally compatible** family of chain
maps `phi_{h,h'}` for all boxes `Q,D` without arbitrary choices and with
controlled total rank/complexity.


## 9. Canonical chain-map obstruction

A degree `-1` toy chain map between two actual `F_q` order complexes
(`S^1 -> S^0`) can cancel the two top homology classes while preserving
Euler (`ff_cross_differential_probe.py`), but it is not canonical.  Any
natural map factoring through the common-divisor subcomplex is induced
through a cone, hence zero on reduced homology.  Translation/scaling,
factor deletion, multiplication by a factor, and affine shifts of `h`
do not preserve divisor intervals between same-degree fibers.  Therefore
T3b cannot be achieved by a natural common-divisor/poset map; a new
coefficient-space Fourier/Koszul operator is required.


## 10. Coefficient-space Fourier/Koszul probe

`scripts/ff_coeff_fourier_probe.py` tests prerequisites for a
Fourier/Koszul differential on the `h`-coefficient space:

- `F_3[t]`, `Q=t^4`, `D=2`: translation `h->h+c` changes the Betti rank
  of the fiber in `14/27` pairs (e.g. nonsquarefree `t^4` <-> squarefree
  `t^4-t`), so no canonical constant-rank parallel transport exists;
- additive DFT of the Euler trace `mu(Q-h)` has all `9/9` frequencies
  nonzero (`max|Fhat|=3`, `sum|mu|=5`), no sparse Fourier subcomplex.

Thus the naive coefficient-space Fourier/Koszul differential is not
available; remaining possibilities are multiplicative/t-adic character
analysis (existing Witt layer), discriminant-sheaf cohomology, or a new
arithmetic pairing of squarefree fibers on homology.


## 11. Routes 1-3 attempted one by one

See `THREE_ROUTES_1_2_3_ATTEMPTS.md`:
1. multiplicative/t-adic characters: bounded-conductor theorem and exact
   expansion; top-conductor dominance/dense Fourier block growing-L and
   compression;
2. discriminant-sheaf/Betti: Stickelberger exact, actual sums square-root
   scale, but Deligne/GX Betti bounds grow `10^1`--`10^19` over actual
   sums; no uniform Betti vanishing;
3. arithmetic pairing: arbitrary pairing tautologically leaves `|S(Q)|`;
   natural gcd-graph leaves `2`--`12` extra unmatched classes and often has
   no edges.


## 12. Routes 1-3 continued outcomes

- **Route 1:** complementary theorem proved: T2 holds for growing
  `L=d-D+1` when the free slice dimension `D<=D0` is bounded (Weil/Deligne
  in `D` variables). Together with bounded-`L`, T2 is known on both axes;
  only `L,D` both growing (`~d/2`) remains open.
- **Route 2:** discriminant-sheaf Betti bound gives unweighted T1/UABS in
  bounded-`D` regime (`(2d)^D` fixed polynomial exponent), but fails in the
  bulk.
- **Route 3:** monomial-translation graph much better than gcd graph
  (extra `0`--`2`) but no fixed canonical shift works uniformly (extra up
  to `8`); arbitrary translation graph is tautological.
