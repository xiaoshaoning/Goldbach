# What new mathematics can the invented function-field cohomology produce?

The invented object is:
- for monic `f in F_q[t]`, the order complex `Delta(P_f)` of proper divisors;
- for an affine slice, `C_j(Q)=direct sum_{h in M_D} tilde C_j(Delta(P_{Q-h}))`;
- its Euler trace is `S(Q)=sum_{h in M_D} mu(Q-h)`,
- and we have the Stickelberger crosscut to the rank-one discriminant sheaf,
  the divisor-switching identity, the affine-fibration recursion, and the
  t-adic/Witt-character expansion over
  `G=(F_q[t]/t^L)^x = H x U`.

Below are concrete new products that can be extracted, separated into
(1) new exact theorems/structures, (2) new conjectures with testable
consequences, and (3) applications/extensions.

## 1. New exact construction: a coprime-restricted local complex

The main function-field gap is the coprime condition `(k,z)=1` in Lemma BC:
`mu(kz)=mu(k)mu(z)` only when coprime.  We can model the restricted
Mobius weight `mu(f) * 1_{(f,k)=1}` cohomologically.

For a prime `P` and fixed squarefree `k`, define a local complex of Q-vector
spaces:
- if `P | k`:  `C_P(k) = [ Q --id--> Q ]` (two terms, differential identity);
- if `P ∤ k`:  `C_P(k) = Q[1]` (one-dimensional in homological degree 1).

For squarefree `f` with prime factors `S`, set
    C(f;k) := tensor_{P in S} C_P(k).
Then:
- if `(f,k) > 1`, some factor is acyclic, hence `C(f;k)` is acyclic and
  its Euler characteristic is 0;
- if `(f,k)=1`, all factors are `Q[1]`, so `C(f;k)` is `Q` in degree
  `omega(f)` and has Euler characteristic `(-1)^{omega(f)}=mu(f)`.
Therefore
    chi(C(f;k)) = mu(f) * 1_{(f,k)=1}.
Equivalently, this is a chain-level inclusion-exclusion / derived tensor
model of the coprime-restricted Mobius function.  Summing over the slice,
    C^{cop}_bullet(Q;k) := direct sum_{h in M_D} C(Q-h;k)
has Euler characteristic
    chi = sum_{h in M_D} mu(Q-h) * 1_{(Q-h,k)=1}.

This is a genuine new chain model adapted to the exact coprimality condition
of Lemma BC, unlike the unconstrained order complex.  Its chain dimension is
`2^{omega(k∩f)}` times the order-complex rank, so naive size worsens; the
point is that it gives the correct object for a relative vanishing / local
acyclic resolution theorem.

**New theorem target (Coprime-UABS).**  There is `C=C(q)` such that for all
monic `Q,k` and `D`,
    | sum_{h in M_D, (Q-h,k)=1} mu(Q-h) | <= C q^{D/2}.
More generally one can put `Lambda(a+kh)` in the weight and work with the
relative open discriminant sheaf on the locus `(Q-h,k)=1`.

**Possible proof architecture.**  The local complexes `C_P(k)` are Koszul-type
resolutions of the open condition `f not≡0 mod P` for `P|k`; globally they
correspond to sheaf cohomology on the complement of the hyperplane
`f mod P = 0` inside the discriminant complement.  One can try:
1. a relative Lefschetz/Weil bound for the pair
   `(discriminant complement, hyperplanes f mod P=0)`;
2. a spectral sequence whose `E_2` terms are the local complexes; the
   `omega(k)` factors are acyclic and only the complement contributes;
3. uniform Betti/vanishing estimates for this relative open family.
This is a more precise algebraic object than the failed termwise
inclusion-exclusion in the notes, and can be tested finite-fieldwise.

## 2. New exact theorem: divisor-switching and affine-fibration package

The identity
    S(Q) = - sum_{D < deg g < d} mu(g) N_Q(g)
    N_Q(g) = #{h in M_D : g | Q-h}
and, for `D >= d/2`, the affine-bundle recursion
    S(Q) = - sum_{s=1}^{d-D-1} sum_{w in M_s}
             sum_{deg u < D-s} mu(g_0(w)+u)
are exact new combinatorial identities with a cohomological proof
(order-complex boundary + degree cutoff).  They can be formalized in Lean
and used as a basis for:
- new algorithms for Mobius sums on affine slices (switch between low/high
  divisor ranges depending on `D`);
- an exact recurrence for the **homology Euler trace** that may admit a
  transfer/spectral analysis;
- a finite-field testbed for conjectures on critical-cell counts.

The `t`-adic/Witt-character layer adds another exact theorem:
for `f=Q-h` with `f(0) != 0` and `L=d-D+1`,
    B(R) = sum_{s in H} a_d(sR)
         = (1/|U|) sum_{Lambda in U^v} conj(Lambda(R)) c_d(Lambda),
    c_d(Lambda) = [z^d] 1/L(z,Lambda),
with `U=1+t F_q[t]/t^L` a finite p-group of Witt-vector characters, and
Plancherel
    (1/|U|) sum_{Lambda} |c_d(Lambda)|^2
      = (1/|U|) sum_{R' in U} |B(R')|^2.
These are new exact identities at the level of truncated polynomial rings
(not available in the standard discriminant-sheaf formulation); finite
Plancherel probes show square-root-scale behavior.

## 3. New conjectures and testable invariants

### Conjecture A: Uniform slice Betti/vanishing
Let `U_D = A^D \ {Disc=0}` be the fixed-high-coefficient slice and
`L_chi` the rank-one Kummer sheaf.  Then a uniform bound
    sum_i dim H_c^i(U_D, L_chi) = O(d^{o(1)})  (or O(1))
would imply the UABS bound `|S_D(k)| << q^{D/2}` by Deligne's trace formula
(up to the `Lambda` divisor expansion).  Equivalently, the invented chain
complex `C_bullet(Q)` admits a **uniform small model** (uniformly bounded
Betti ranks) with the same Euler trace.
This is sharper than "degree `d` discriminant Betti bounds are `O(d^D)`" and
can be tested by finite homology/rank computations over small `F_q`.

### Conjecture B: Uniform Witt-character average (L-infinity)
For fixed odd prime power `q`, there exist `C(q), c0>0` such that for all
`L,d` and nonzero fixed residue `R in U`,
    |B(R)| <= C(q) q^{d/2} / something?
Equivalently, a uniform L-infinity bound for the reciprocal L-coefficient
average over characters of `(F_q[t]/t^L)^x` with `L` growing.  A `C(q)`
square-root bound would prove UABS (via the reciprocal valuation split and
`v_t=1` reduction).  The current per-character Weil/binomial bound is
exponential in `d`; Plancherel only gives `L^2`.  Possible tools:
- Arthur--Selberg/Plancherel on the p-group `U` plus a large-sieve;
- uniform monodromy of Artin--Schreier--Witt sheaves with varying conductor;
- Dwork splitting/Frobenius-lift estimates uniform in `L`;
- relative/cohomological version of the local complex in section 1.

### Conjecture C: Glued total complex / cross-fiber differential
In `C_j(Q)=direct sum_h C_j(P_{Q-h})`, there is no differential between
different `h`.  One can try to glue fibers along common divisors: consider
the poset/chain complex of pairs `(h,d)` with `d | Q-h`, ordered by
common-divisor incidence.  Does it admit a cross-`h` differential whose
Euler characteristic is still `S(Q)` and whose homology is much smaller?
If yes, this would be a genuinely new topological object (a family
complex) and would make small-model/Vanishing conjecture plausible.

## 4. Other problems where the new cohomology can produce results

1. **Coprime-restricted sieve/Möbius sums** over F_q[t] (not only Lemma BC):
   the local complex `C(f;k)` models any squarefree sieve condition
   `(f,k)=1`, generalizes to several forbidden primes/linear forms, and gives
   relative discriminant-sheaf targets.
2. **Higher-genus function fields / Dedekind domains:** replace `F_q[t]` by
   the coordinate ring of a curve or a Dedekind domain; the divisor order
   complex now uses prime ideals; the class group gives nonprincipal ideals
   and a new local-system/twist; the Euler identity becomes a model of the
   ideal Möbius function `mu(a)`, with class-group characters in the crosscut.
   This could yield new exact identities and a cohomological formulation of
   prime-pair/Goldbach over function fields of higher genus.
3. **Polynomial rings in several variables:** divisor complexes of
   multivariate polynomials and irreducible factorisations; the order complex
   is the Boolean/partition complex of irreducible factors; Euler
   characteristic models multivariate Möbius and can connect to
   Stanley--Reisner/configuration-space topology.
4. **Multiple linear forms (`mu * mu` and `Lambda * mu`):** tensor products
   of local complexes produce a flag/simplicial model for squarefree
   conditions on several forms `f_i(w)`; the determinant relation
   `a_1 b_2 - a_2 b_1 = const` of Gou--Wang--Xu is a natural relation
   between such complexes.  A Betti-vanishing conjecture for this product
   complex would give a new route to their discriminant-cohomology tail and
   may improve constants if a small-model theorem holds.
5. **Generalized UABS / affine-box trace:** the exact affine-fibration
   recursion applies to any `Lambda`-divisor slice; one can formulate
   uniform trace conjectures for other affine-linear families and study them
   with the same cohomological invariants.
6. **Computational/Lean combinatorics:** the chain complex, local complexes
   `C(f;k)`, Euler identities, divisor-switching and affine-fibration
   recursions are finite algebraic objects suitable for exhaustive
   verification and new exact finite tables; this can produce new
   combinatorial identities and counterexample searches even before an
   analytic proof.

## 5. What is genuinely new vs known

Already in the classical theory:
- `mu(f) = chi(Disc f)` (Stickelberger);
- `Delta(P_f) ≃ S^{r-2}` and `tilde chi = mu(f)` (classical poset topology);
- Deligne/Weil bounds for discriminant sheaves;
- character orthogonality/Fourier inversion and Plancherel.

New in our construction:
1. the explicit **affine-box chain complex** `C_bullet(Q)` and its exact
   divisor-switching/affine-fibration identity;
2. the **coprime-restricted local complex** `C(f;k)` modeling
   `mu(f)1_{(f,k)=1}` at chain level (new candidate for Lemma BC);
3. the **Witt-character t-adic expansion** of the affine-box Mobius sum
   (`B(R)`, `c_d(Lambda)=[z^d]1/L`) and its Plancherel/valuation split;
4. the **uniform small-model/Betti and uniform Witt-character L-infinity**
   conjectures as exact cohomological formulations of UABS;
5. the **family/gluing question** for a cross-`h` differential, a genuinely
   new topological construction to investigate.

## 6. Suggested next steps

1. Verify the local-complex identity `chi(C(f;k))=mu(f)1_{(f,k)=1}` and
   its slice sum in Lean/finite code; test `C_f` homology for small `f,k`.
2. Run finite homology/Betti computations for the fixed-high slice `U_D`
   and for `C_bullet(Q;k)` to see critical-cell growth and formulate a sharp
   Betti conjecture.
3. Try to construct the glued family complex (pairs `(h,d)`), compute its
   Euler characteristic and homology on small cases; look for a natural
   cross-`h` differential.
4. Investigate the Witt-character average via sheaf/monodromy or p-group
   Fourier analysis; even a proof for `L <= c p` or restricted conductors
   would be a new theorem.
5. Extend the local-complex construction to higher-genus function fields and
   multivariate polynomial rings, where class-group/configuration topology
   may yield new exact results independent of the analytic bounds.


## 7. Step 2: finite Betti/compression observations

`scripts/ff_family_complex_probe.py` computes, for small `F_3[t]` (`d<=4`)
and `F_5[t]` (`d<=3`), the family complex `C_bullet(Q)` and the coprime
local complex `C^cop_bullet(Q;k)`:

- `F_3[t]`: average chain dimension ~5.4-5.5, average homology rank
  ~0.68-0.69 (`#squarefree Q-h`), ratio `chain/hom ~8`; signed Euler
  cancellation `|sum mu|/sum|mu|` is ~0.024-0.037 (factor ~27-42).
- `F_5[t]`: average chain dimension ~2.5-2.6, average homology rank
  ~0.81-0.83, ratio `chain/hom ~3.0-3.2`; `|sum mu|/sum|mu|` is
  ~0.032-0.120.
- Coprime local complex `C^cop(Q;k)`: `F_3` average chain dimension 5.95,
  homology rank 2.35 (max chain/hom 9); `F_5` average chain dimension 10.75,
  homology rank 6.56 (max ratio 4).

Consequences: (i) the family direct-sum complex has homology rank linear in
`q^D` (number of squarefree fibers), not a small model, and Euler
cancellation is much stronger than homology compression; (ii) the coprime
local complex has modest chain/hom ratio on small boxes but still grows with
bad prime factors, and its Euler cancellation remains comparable.  This
quantifies the need for a **cross-h differential** or a genuine small-model
theorem; it is not supplied by per-fiber Morse reduction.


## 8. Step 3: naive glued family complex fails Euler preservation

`scripts/ff_glued_complex_probe.py` tests the natural glued poset
`P_glue(Q,D)` of pairs `(h,g)` with `h in M_D` and `1<g<Q-h` a monic
divisor, with strict order `(h,g)<(h',g')` when `g|g'` and either `g<g'`
or `h=h'`.  Thus different fibers are glued across strict divisor
incidence.

Results on `F_3[t]`, `Q=t^d` (`d<=3`, all `D`): ordinary/reduced Euler
characteristic of the glued poset matches `S(Q)=sum_h mu(Q-h)` in only
2 of 9 cases; 7 mismatches (`Q=t^3,D=3`: glued reduced chi `308` vs
`S(Q)=-3`).  Also, empty open divisor complexes (prime `Q-h`) contribute
`mu=-1` via `H_{-1}` which a naive order complex omits, and gluing changes
Euler characteristic by intersection terms.  Replacing the order by
compatibility `h == h' mod g'` still fails (`Q=t^3,D=3`: `92` vs `-3`).

Conclusion: a naive common-divisor gluing is not a valid chain model for
`S(Q)`.  A corrected glued complex needs:
1. the degree `-1` (empty-interval) classes carrying `mu(p)=-1`;
2. explicit boundary/intersection correction terms for shared divisor
   strata (Mayer--Vietoris/Čech terms) so that the Euler trace is preserved;
3. a differential whose signs match the per-fiber incidence orientation.
This is a sharper negative result: the family direct sum is the correct
Euler model; any cross-`h` compression must keep track of intersection
terms, e.g. via a Čech/Mayer--Vietoris bicomplex rather than simple poset
identification.


## 9. Step 4: conductor stratification of the Witt-character layer

`scripts/ff_witt_conductor_probe.py` computes the scalar-line function
`B_L(u)` on `U_L=1+tF_p[t]/t^L` from the t-adic Möbius residues, and
projects onto characters trivial on
`K_L={1+a t^{L-1}}`: by Fourier orthogonality this projection is simply the
`K_L`-coset average of `B_L`.  The residual is the exact-conductor-`L`
layer.

Finite results (`p=3, d<=7, L=2,3,4`; `p=5, d<=4, L=2,3`):
- `L=2`: conductor-2 residual is ~0.577 of the total RMS (p=3) and ~0.447
  (p=5); the trivial/`U_1` part is significant because `|U_2|` is small.
- `L=3`: conductor-3 residual is ~0.966-1.000 (p=3) and ~0.995-0.999
  (p=5) of the total RMS: almost all of `B_L` comes from the top conductor
  layer.
- `L=4` (p=3): residual is ~0.776-0.908 of total RMS; still dominant.

Thus:
1. the conductor tower does not give a useful truncation: for `L>=3` the
   exact top-conductor characters carry almost all of the RMS;
2. Plancherel/L² recursion through `K_L` reduces the problem to a
   high-conductor term of essentially the same size, not to a bounded/low
   conductor sum;
3. a proof of the uniform average must control the top layer directly
   (e.g. via Artin-Schreier-Witt monodromy/sheaf bounds uniform in `L`),
   rather than truncating the conductor.

This is consistent with the earlier observation that the truncated
logarithm only helps for `L<=p` (and even there top conductor dominates).


## 10. Step 5: extension to Dedekind domains and multivariate UFDs

The local-complex construction depends only on unique factorization of
nonzero elements/ideals into prime factors and on exponents:

### Dedekind domains / higher-genus function fields
Let `O` be a Dedekind domain (e.g. the coordinate ring of an affine curve
over `F_q`, or `O_K` for a number field) with ideal factorization
`a = prod_P P^{v_P(a)}`.  Define local complexes exactly as before:
- `C_P(k) = [Q --id--> Q]` if `v_P(a) >= 2` or `P | k`;
- `C_P(k) = Q[1]` if `v_P(a)=1` and `P ∤ k`;
and `C(a;k)=tensor_P C_P(k)`.  Then
    chi(C(a;k)) = mu_ideal(a) * 1_{(a,k)=1},
where `mu_ideal(a)=0` unless `a` is squarefree, and then
`(-1)^{omega(a)}`.  The divisor order complex of ideals of `a` is again a
product of chains indexed by exponents; for squarefree `a` it is the
Boolean proper part `S^{r-2}`, independent of the class group.  Thus:
- the topological/Euler model extends to **all Dedekind domains**, including
  nonprincipal prime ideals and nontrivial class groups;
- what does not automatically extend is the analytic discriminant-sheaf
  crosscut/Frobenius trace over `F_q`; for higher-genus function fields one
  has genus, class group, Jacobian Frobenius, and Hecke L-functions with
  extra complexity; for number fields one has no finite-field Frobenius.
The `FFLocalComplex.lean` theorem is already stated over arbitrary finite
lists `(exponent, shares)` and therefore applies verbatim to any finite
ideal/element factorization list.

### Multivariate polynomial UFDs
For `A=F_q[x_1,...,x_d]` (a UFD, not a PID for `d>=2`), irreducible
factorization still gives a product-of-chains divisor poset; the same local
complex rule gives
    chi(C(f;k)) = mu(f) * 1_{(f,k)=1}.
`scripts/general_ufd_local_complex_probe.py` verifies this in
`F_3[x,y]` for all normalised nonzero polynomials of total degree <=2 and
all squarefree-ish `k` in that range: 132132 `(f,k)` pairs, **0 mismatches**
(including repeated factors, irreducible quadratics, linear factors, and
shared factors).

### What is new / what remains
New: the local-complex model of coprime-restricted Mobius is functorial for
discrete factorization lattices in any Dedekind domain/UFD, with exact
chain-level Euler identity.
Remaining: analytic distribution bounds require either
- function-field Frobenius/Weil cohomology (higher genus: Hecke L-functions,
  Jacobian/monodromy) or
- a new trace/sheaf construction over number-field Dedekind domains;
the Euler model alone supplies no square-root cancellation, just as in
`F_q[t]`.
