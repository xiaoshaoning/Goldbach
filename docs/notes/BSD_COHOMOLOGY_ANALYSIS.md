# BSD conjecture under the two cohomology theories

Question: how does the Birch--Swinnerton-Dyer (BSD) conjecture sit with
(i) finite-field \'etale/Weil cohomology and (ii) our invented
incidence/exterior (and twisted cyclotomic) cohomology?

## 1. What BSD conjectures

For an elliptic curve E/Q (or over a global field), BSD has two parts:

(1) **Rank part.**
    ord_{s=1} L(E,s) = rank_Z E(Q) = dim_Q Sel(E/Q) (up to torsion/Sha).

(2) **Leading-coefficient part.**
    \[
      \lim_{s\to1}\frac{L(E,s)}{(s-1)^r}
       = \frac{\#\Sha(E/\Q)\,R_E\,
               \prod_p c_p(E)\,
               \mathrm{Reg?}}
              {|E(\Q)_{\rm tors}|^2\,
               \Omega_E^+\,\Omega_E^-}
    \]
    (with the usual period, regulator, Tamagawa and torsion factors;
    precise constants depend on the normalisation).

In cohomological language these are statements about:
- **Selmer/Galois cohomology** `H^1_f(G_Q, T_\ell E \otimes Q_\ell/Z_\ell)`
  and its rank (Mordell--Weil rank);
- **analytic continuation and central order/leading coefficient** of the
  Hasse--Weil L-function `L(E,s)`, whose Euler product is
  \[
    L(E,s)=\prod_p
      \bigl(1-a_p p^{-s}+p^{1-2s}\bigr)^{-1}
      =\prod_p \det\bigl(1-\Frob_p p^{-s}\mid H^1(E)\bigr)^{-1};
  \]
- **regulator/height pairing** (N\'eron--Tate height), **Sha** (Galois
  cohomology), **periods** (Hodge/de Rham cohomology and real/complex
  periods), and **Tamagawa factors** (local cohomology/component groups).

This is the **Bloch--Kato Tamagawa number/Birch--Swinnerton-Dyer framework**
for the motive `h^1(E)`, with Selmer complexes/regulators and Euler systems.

## 2. Standard \'etale/Weil cohomology: the natural home of BSD

For an elliptic curve E over a finite field or function field, \'etale
cohomology provides:
- `H^1(E_{\bar F_q}, Q_\ell)` of rank 2, with Frobenius eigenvalues
  `alpha_p,beta_p` of absolute value `sqrt(q)` (Hasse/Deligne purity);
- the local Euler factor `det(1-\Frob_p T\mid H^1)^{-1}` and the global
  L-function `L(E,T)` via the Lefschetz trace formula/cohomology of the
  surface or curve;
- duality/Poincar\'e pairing and local/global cohomological structures used
  in Selmer groups, Euler systems, and Gross--Zagier/Kolyvagin arguments.

For E over Q, modularity identifies `L(E,s)` with a modular form L-function;
the Galois representation `T_\ell E` gives the Euler product, while periods
come from Hodge theory/de Rham cohomology.  Known unconditional progress
(ranks 0 and 1 via Gross--Zagier/Kolyvagin, Euler systems, p-adic BSD results,
etc.) lives entirely in this framework.  Full BSD for arbitrary rank is
open.

Over function fields, the cohomological formulation is the
**Artin--Tate/Tate conjecture** for the surface associated to E (and
Selmer/Sha finiteness).  Important cases (constant/isotrivial families,
p-primary BSD under finiteness hypotheses, etc.) are known by work of Tate,
Milne, Kato--Trihan, and others; the missing general case is a global
Tate/BSD statement, not a defect of finite-field cohomology itself.

Key point: `H^1(E)` is a **rank-2** Galois representation. Its local Euler
factor is a quadratic determinant:
\[
  1-a_pT+pT^2=\det(1-\Frob_p T\mid H^1(E)).
\]
This is not a product of rank-one Dirichlet-character factors
`(1-\chi(p)T)` unless the representation is abelian/CM (split over a CM
field). Thus BSD belongs to rank-2/GL2 (or higher motive) cohomology.

## 3. Our invented incidence/exterior cohomology: what it can and cannot say

Our invented structures are:
1. **Function-field Möbius incidence cohomology**: divisor order complexes
   `Delta(P_f)` for polynomials over `F_q[t]`, `tilde chi = mu(f)`,
   Stickelberger crosscut to the rank-one discriminant/Kummer sheaf on
   `A^1_{\F_q}`, and the affine-box chain complex `C_bullet(Q)`.
2. **Local-complex sieve model** `C(f;k)` with
   `chi(C(f;k))=mu(f)1_{(f,k)=1}`, extending to Dedekind ideals and
   multivariate UFDs.
3. **Integer exterior homology** `Lambda^*(V)` with prime suspension `T_p`,
   `D=q d/dq`, and crosscut `rho_s([m])=m^{-s}` mapping
   `prod_p(1-e_p)` to `1/zeta(s)`; twisted finite cyclotomic model
   `C_{Z,q}` mapping to `1/L(s,chi)` for finite-order characters.

What it can see:
- exact Euler-characteristic/local-complex models of multiplicative
  `mu`, squarefree factorization, coprimality/sieve conditions, and
  rank-one Euler products;
- finite abelian character orthogonality/Fourier inversion (Lean-verified)
  for finite groups such as `(Z/qZ)^x`, `E(F_q)`, `E[n]`;
- fixed-`q` cyclotomic Frobenius absorbed algebraically as a character twist
  of prime suspension.

What it **cannot** see:
1. **Rank-2 Frobenius/local factors.** A quadratic Euler factor
   `1-a_pT+pT^2` cannot be a product of scalar Möbius factors
   `(1-χ(p)e_p)` with finite-order characters `χ(p)`; it requires a
   rank-2 Frobenius operator/matrix with eigenvalues `alpha_p,beta_p`.
   The exterior algebra of prime symbols is rank-one/multiplicative; it
   does not carry `H^1(E)` or the Galois action on `T_\ell E`.
2. **Mordell--Weil/Selmer rank.** Our incidence homology has no notion of
   rational points, Selmer conditions, Galois cohomology, or Mordell--Weil
   group. Its Euler characteristic measures Möbius parity, not the dimension
   of a Selmer group.
3. **Regulator/height pairing.** The incidence complex is purely
   combinatorial/topological; it has no archimedean height/N\'eron--Tate
   pairing or positive-definite regulator determinant.
4. **Sha and Tamagawa factors.** These are global/local Galois-cohomological
   and component-group invariants; not encoded by divisor-poset homology.
5. **Periods and functional equation.** The invented complex has no Hodge
   filtration, Poincare duality, or archimedean periods; its crosscut is a
   linear Mellin functional, not a determinant/theta correspondence with a
   functional equation.
6. **Analytic continuation/central order.** `rho_s(V)=1/zeta(s)` uses the
   Euler product only in its half-plane of convergence; analytic
   continuation and zero order at `s=1` are not properties of the finite
   exterior complex. Similarly, even if one formally formed a rank-2
   determinant product, BSD's central value/leading term requires the full
   automorphic/analytic theory.

### A formal “rank-2 determinant extension” is not new BSD machinery

One could try to extend the exterior model by attaching a rank-2 local
system `V_p=H^1(E)` with Frobenius `Frob_p`, and define local factors as
`det(1-Frob_p T|V_p)`.  This is just the standard Euler product of
`H^1(E)`; it is not a finite abelian/finite-poset incidence homology and
does not produce the regulator, Sha, periods, Selmer rank or central value.
The rank-2 determinant is the beginning of the Hasse--Weil L-function, not a
proof of BSD.

For CM elliptic curves, after restriction to the CM field `H^1(E)` splits
into two rank-one Hecke characters.  `L(E,s)` then factors into two Hecke
L-functions, so the character/rank-one side is closer to our twisted
cyclotomic model—but:
- Hecke characters have infinite type/continuous parameters, not just
  finite-order characters of `(Z/q)^x`;
- BSD still needs the CM period, regulator, Sha, and Galois/Selmer
  information; the factorization of `L(E,s)` does not by itself prove BSD.

## 4. Function-field BSD connection

Over a function field `K=F_q(C)`, an elliptic curve `E/K` gives an
arithmetic surface `E -> C`; BSD is expressed via the order of vanishing of
`L(E/K,T)` at `T=1/q` and Artin--Tate/Tate intersection pairings.  The
geometric cohomology involved is the \'etale cohomology of `E` and `E->C`
(plus cycle class/Tate conjecture), not the divisor order complex of
polynomials.  Our invented incidence homology can model the ideal Möbius
function of the coordinate ring of an affine curve (`F_q[E\{O}]` is
Dedekind), but this models squarefree factorization, not rational points,
Jacobian Frobenius/determinants, or Artin--Tate regulators.

## 5. Summary table

| BSD ingredient | Standard \'etale/Weil / GM cohomology | Invented incidence/exterior cohomology |
|---|---|---|
| Local Euler factor `1-a_pT+pT²` | `det(1-\Frob_pT|H^1(E))`, rank 2 | rank-one factor `1-\chi(p)e_p` cannot encode general rank 2 |
| L-function analytic continuation/functional equation | automorphic/modular + Hodge/period theory | Mellin crosscut only Euler product; no functional equation/periods |
| Mordell--Weil/Selmer rank | Selmer complex/Galois cohomology | absent |
| Regulator/height | N\'eron--Tate pairing / Beilinson regulator | absent (Euler characteristic has no positivity/height) |
| Sha/Tamagawa | Galois cohomology/local component groups | absent |
| Periods | Hodge/de Rham + real/complex periods | absent |
| Function-field BSD | Tate/Artin--Tate + \'etale cohom of surface | ideal Möbius model only; no Jacobian/regulator |

## 6. Verdict

- **For standard BSD**, the natural cohomological framework is the
  \'etale/Weil/Galois cohomology of `H^1(E)` together with Selmer complexes,
  Hodge/period theory, and automorphic/modular L-functions.  Our invented
  incidence/exterior homology does not capture rank-2 Frobenius, heights,
  Sha, periods, or Selmer ranks; it cannot formulate BSD beyond a rank-one
  Euler-product analogy.
- **What invented cohomology could contribute**: exact combinatorial
  models for multiplicative Möbius/sieve conditions on the coordinate ring
  of an affine elliptic curve (Dedekind domain) and finite-character
  Fourier bookkeeping on `E(F_q)`/`E[n]`; a formal determinant extension
  would just reproduce the Hasse--Weil Euler product, not BSD.
- **CM elliptic curves** bring the L-function closer to rank-one Hecke
  characters, but do not provide an analytic/arithmetic proof of BSD.
- Therefore: BSD is not a problem our current cohomology can prove or
  substantially reformulate; it lives one categorical level higher
  (rank-two Galois/motivic cohomology with regulator/Selmer/period data).
