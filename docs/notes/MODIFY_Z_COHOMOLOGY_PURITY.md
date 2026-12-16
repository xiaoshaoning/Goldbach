# What modifications would be needed to get a purity/Weil bound?

A purity/Weil bound needs:
1. a finite-dimensional compact-support cohomology with bounded Betti;
2. an algebraic Frobenius operator with controlled weights;
3. a trace formula relating the trace to the arithmetic zero-pair sum.

We analyze possible modifications of `C_{Z,q}`.

## 1. Why `Lambda(p)=log p` cannot be a finite Frobenius trace

For a finite-dimensional ℓ-adic Galois/sheaf representation, the trace of
Frobenius at a prime `p` is an algebraic number depending algebraically on
`p`/Frobenius conjugacy data.  `Lambda(p)=log p` is transcendental and not
an algebraic function of the Frobenius conjugacy class.  Thus no finite
ℓ-adic sheaf over `Spec Z` can have trace literally equal to `Lambda(n)`.

In our model, `log p` arises from the **derivative in the complex
parameter `s`** of the crosscut:
\[
  \rho_{s,\chi}(T_{p,\chi})= \chi(p)p^{-s},
  \qquad
  -\partial_s\rho|_{s=1/2}\sim \log p\,\chi(p)p^{-1/2}.
\]
So the `Lambda` weight is a Gauss--Manin/connection derivative in `s`,
not a Frobenius eigenvalue.  To incorporate it one must pass from a fixed
finite sheaf to a **family/D-module in the s-variable**; the s-de Rham
cohomology is not a finite Frobenius trace at a fixed field.

## 2. Truncating to finite rank

One can truncate:
- prime/valuation/degree cutoff `X,N` in the divided-power exterior
  algebra;
- prime cutoff `X` in the incidence/local complex;
- zero height `T` in the spectral complex.

This gives finite rank, but:
- rank grows with prime/valuation/zero cutoffs (`~X/log X`, `phi(q)`,
  `phi(q)T log(qT)`), not bounded uniformly in `q,T`;
- truncation creates boundary classes whose connecting maps are exactly
  the prime/`Lambda` correlation estimates sought;
- the finite Frobenius operator on truncated characters only has
  eigenvalues `chi(p)` (roots of unity) and cannot encode zero ordinates
  or `log p` without an extra parameter/differential.

## 3. Replacing `Spec Z` by a finite field/arithmetic base

- Over `F_p`, the congruence `mr==ns` is a quadric with Weil/Frobenius
  trace; but the prime-weight function `W_q(a)` on `F_q` has degree/sheaf
  rank `~q`, destroying the conductor bound.
- Over `Spec Z`, there is no single global Frobenius; only Frobenius at
  each prime `p`, and the `Lambda(p)`/zero-height data are not algebraic
  traces of a fixed finite-dimensional representation.
- Rigid analytic/p-adic families (`p`-adic L-functions, Iwasawa modules,
  eigencurves) recover `p`-adic special values/slopes, but zeros of
  complex L-functions and the additive Lorentzian zero-pair kernel are
  archimedean data, not captured by p-adic Frobenius weights.

## 4. Adding an s-D-module / Gauss--Manin connection

A natural modification is
\[
  \mathcal C_{Z,q}^{\rm mod}
   = C_{Z,q}\otimes \mathcal O_{\mathbb A^1_s}
\]
with a connection `∂_s`, where the crosscut is `rho_{s,chi}` and prime
weights `Lambda(p)` come from `∂_s`.  Zeros of `L(s,chi)` are poles of
`∂_s log L`; the zero-pair kernel is a two-point correlation of these
poles.

This is the correct algebraic home for the analytic data, but:
- it is a D-module/analytic family, not a finite-dimensional Frobenius
  cohomology over a finite field;
- its de Rham cohomology is infinite-dimensional in the s-family;
- purity/Weil weights would require a Hodge/weight filtration on the
  D-module plus control of poles/zeros (GRH/pair correlation);
- no finite model/purity theorem bounds the zero-pair Hilbert--Schmidt
  energy.

## 5. Artificial finite models

One can always define a finite unitary matrix (CUE/truncated zero
spectral matrix) with eigenvalue modulus 1 (pure weight0) whose trace
matches numerically the observed energy.  But this modifies the trace
relation: the Frobenius operator is no longer the arithmetic one, so a
purity bound in the artificial model gives no statement about actual
Dirichlet L-functions.

## Verdict

To get purity/Weil for the Z-cohomology one must simultaneously:
1. **replace `log p`/`Lambda` by a Frobenius trace**—impossible algebraically;
   instead add an `s`-D-module/Gauss--Manin connection whose derivative
   produces `Lambda`;
2. **compress the infinite rank** to bounded Betti uniformly in `q,T`—no
   known model; truncated ranks grow with cutoffs;
3. **find a finite-type arithmetic Frobenius/weight structure over `Spec Z`**
   whose trace gives zero ordinates/poles—the analytic D-module is not a
   finite Frobenius cohomology;
4. **prove zero-pair repulsion/GRH-level weights** for the D-module.

None of these modifications is realized by `C_{Z,q}`.  Truncation,
twisting, or artificial finite matrices can enforce formal purity but
destroy the trace relation or leave rank/conductor unbounded; an
`s`-D-module is the natural home for `Lambda`/zeros but is infinite and
needs exactly the missing analytic zero-pair bound.
