# Canonical cross-fiber chain maps: obstruction and requirement

After the toy non-topological differential (`ff_cross_differential_probe.py`)
canceled an `S^1` and an `S^0` class while preserving Euler, the next
question is whether an **arithmetic canonical** chain map can do this
uniformly.  The answer is currently no; this note records the obstruction.

## 1. Natural maps through common divisors are homologically zero

Let `f=Q-h`, `f'=Q-h'` of the same monic degree `d` in `F_q[t]`.
Their common proper-divisor subposet consists of divisors `g` of
`gcd(f,f')` with `1<g<f,f'`.  Since `f-f'=h'-h` has degree `<d`,
`gcd(f,f')` has degree `<d`; if nonconstant, it is the maximum of the
common-divisor subposet.  Hence this subcomplex is a **cone**, so its
reduced homology is zero.

Any chain map from `F_f` to `F_{f'}` that factors through the
common-divisor inclusion subcomplex (or any map induced by the natural
poset maps to the common divisor cone) induces **zero** on reduced
homology.  It cannot pair a nonzero class of `H_*(Delta(P_f))` with one
of `H_*(Delta(P_{f'}))`.

The finite probe `ff_two_fiber_mv_probe.py` checks that all nonconstant
common-divisor intersections are cones (`9/9` nonconstant-gcd pairs in the
`Q=t^3,D=2` example have cone intersection).

## 2. Why arbitrary linear algebra lifts are not enough

Over a field `Q`, any degree-`-1` linear map on homology can be lifted to a
chain map between the chain complexes (formality of complexes of vector
spaces).  The toy probe explicitly does this: maps one `S^1` edge cycle to
the reduced `S^0` cycle `(1,-1)`, extends by zero on other edges, verifies
`d^2=0`, and cancels both homology classes.

But this lift:
- depends on arbitrary choices of basis/cycles in the two fibers;
- is not functorial under changing `Q,D` or under inclusion of divisor
  posets (the common-divisor maps are zero on homology);
- does not provide a uniform arithmetic formula for `phi_{h,h'}`;
- even existence of some lift for each pair is tautological linear algebra
  over `Q`, not an analytic estimate.

If arbitrary pairings were allowed, one could minimally pair all even/odd
`mu`-fibers and obtain a chain model of dimension `|S(Q)|`; this is just
a restatement of the Euler trace and gives no new arithmetic control or
uniform algorithm independent of enumerating `h`.

## 3. What a genuine canonical map would need

To make T3b work, one needs a map `phi` that is:
1. **canonical/arithmetic** (defined uniformly from coefficients of
   `Q,h,h'`, not from arbitrary cycle choices);
2. **globally compatible** across all `h,h'` (satisfies `phi^2=0` or a
   total `d^2=0` with a controlled graph of pairings);
3. **compatible with Frobenius/Galois or sheaf structure** so its rank
   reduction is controlled uniformly in `d,D`;
4. **does not merely lift arbitrary homology maps** (which would be
   tautological and nonuniform).

Natural candidates checked:
- common-divisor inclusion: zero on homology (cone obstruction);
- translation/scaling of the polynomial variable: maps `f` only to a
  change of `Q`/variable and does not map distinct fibers of fixed `Q`;
- factor deletion: cannot occur between same-degree monic `f,f'`;
- multiplication by a linear factor: changes degree;
- affine coordinate changes `h->h+c` of coefficient space: no induced
  map on the divisor intervals `P_{Q-h}` because factorization is not
  preserved under adding a constant.

Thus none of the apparent incidence symmetries yields a nonzero canonical
odd map between fibers.

## 4. Verdict and next steps

- **Toy existence:** yes (explicit non-topological chain map, `a54a981`).
- **Canonical arithmetic existence:** no; common-divisor/poset maps are
  homologically trivial and other natural operations do not preserve
  divisor complexes.
- A true T3b solution needs a new **spectral/Fourier or coefficient-space
  differential** with provable uniform rank reduction, not a refinement of
  common-divisor incidence.

The most promising next direction is therefore to look for an operator on
the **coefficient space of `h`** (e.g. finite Fourier transform/Koszul
complex in the `D` free coefficients of `h`, using that `h` ranges over an
affine space `F_q^D`) that induces a chain map on the divisor complexes or
directly on their Euler traces, and to test whether it can be made
canonical and uniform.
