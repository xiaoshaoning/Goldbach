# Attempts to apply the seven standard cancellation mechanisms

Goal: try each standard route to a uniform fixed-q trace/eigenvalue
cancellation theorem for `S(Q)=sum_{h in M_D}mu(Q-h)` or the incidence
second moment `S2`.  None gives the required fixed-`q`, `D~n/2 -> infinity`
bound.  Details below.

## 1. Deligne/Weil cohomological trace bound

For `Y_D = {Disc(Q-h)=0} subset A^D` and rank-one quadratic sheaf `L`:
    S(Q) = Tr(Frob | H_c^*(A^D - Y_D, L)).
Generic Betti bounds (Deligne degree bound, Pan--Zhang--Zhang
`b(Y)<=3 deg(X)d^n`, Hu--Teyssier conductor bound) give
    b_c <= C(2d)^D.
Thus
    |S(Q)| <= C(2d)^D q^{D/2}.
At fixed q, the target requires a bound <=q^{D(1-c)}; this would need
    C(2d)^D <= q^{D(1/2-c)}.
For example at p=3 the minimal admissible q is ~6.8e5, sqrt(q)~823;
`2d>823` already at d>411 and d->infty.  The Betti factor cannot be
absorbed.  Vanishing of higher cohomology (Artin/Leray) only changes C,
not the `(2d)^D` growth; weight spectral sequence splits by weights but
middle cohomology has weight D and no phase cancellation follows.
Verdict: no.

## 2. Exact/low-dimensional cohomology computation

- `D=1`: `Disc(t^d-t-a)` has degree d-1; `y^2=Disc` hyperelliptic
  curve genus g<= (d-2)/2.  Exact torsion-free H^1 dimension 2g+2, giving
      |S| <= (2g+2) sqrt(q) = O(d sqrt(q)).
  This is exact and better than generic Betti bounds, but still grows with
  d and only covers the D=1 slice (trivial in Lemma BC; the boundary slice
  has D~d/2).
- Full coefficient configuration space: cohomology of squarefree
  polynomials is governed by braid/configuration-space cohomology and
  representation stability, but our affine slice fixing the high
  coefficients of Q is a linear section not invariant under S_d; its
  cohomology is not given by the full-space formulas.
- `D>=2`: no exact computation for the general weighted discriminant
  slice; Newton polytope computation (`cohomology_newton_probe.py`) gives
  normalized-volume base growing from 2.0 to 7.3 as d=3..7, still
  d-dependent.
Verdict: no uniform bound.

## 3. Monodromy / representation theory

- The quadratic discriminant sheaf has rank-one abelian monodromy Z/2;
  its double cover splits cohomology only into even/odd eigenspaces.
  There is no large nonabelian representation whose character
  orthogonality forces cancellation of the single global Frobenius trace.
- Full `S_d` root-permutation symmetry is present on the full polynomial
  space, but fixing high coefficients of Q destroys it.  The
  factorization-type probe (`spectrum_monodromy_probe.py`) shows
  cycle-type distributions close to `S_d` (TV 0.07--0.15) in small
  samples, consistent with full monodromy, which means no small hidden
  symmetry to exploit rather than cancellation.
- Vertical Sato--Tate/equidistribution controls averages over many
  Frobenius elements; for one fixed q and Q the trace can still be as
  large as Betti * q^{D/2}.
Verdict: no deterministic phase cancellation.

## 4. Large sieve / amplification / dispersion

- Standard large sieve over moduli k controls all residue classes:
      sum_{k in K_e} sum_{a mod k} |sum_{x==a mod k} w(x)|^2
  and by Parseval reduces to `||w||^2 ~ q^n n` per k (or `q^{n+e} n`
  summed over k), which is `~q^n` times too large for our fixed class
  `a=F mod k`.
- Our desired `S2=sum_k |W_F(k)|^2` is a **one-class** sub-sum.  Writing
  `1_{x==F mod k}` by characters mod k and applying the large sieve loses
  the factor `phi(k)^{1/2} ~ q^{e/2}` (exactly the exponential loss).
- Amplification/DFI/Kowalski dispersion needs a family of trace functions
  with dual amplificatory sums or a trace formula.  Here `w(x)=Lambda(x)
  mu(F-x)` is a product of a sparse prime-weight and a non-trace
  multiplicative function; there is no known dual family or
  Kuznetsov/Petersson formula to amplify, and single-function Sawin
  estimates do not contain the product.
Verdict: no.

## 5. Trace formulas / L-functions

- `S(Q)` is the trace of Frobenius on the double cover; its associated
  L-function has degree approximately Betti ~d^D and conductor growing
  with d.  The functional equation/Weil bound gives exactly the Betti
  bound already in method 1.
- Function-field Chowla/primes results use L-functions and
  Grothendieck-Lefschetz trace formulas in the **large-q** range;
  at fixed q the degree/conductor grows with n and no uniform zero-free
  region or moment bound of the required uniformity is known.
- For the product `Lambda x mu` / S2 one would need moments of a
  higher-rank Rankin--Selberg/tensor L-function with varying endpoint F;
  no such uniform family is available.
Verdict: no.

## 6. Sieve / higher-order Fourier / Gowers uniformity

- Selberg/squarefree sieve controls `mu^2` or upper bounds; signed `mu`
  is parity-sensitive, so it cannot recover `sum mu(Q-h)` or the
  `Lambda x mu` correlation.
- Bienvenu--Le / Milicevic--Randelovic / Sawin--Shusterman give
  orthogonality of `mu` to linear/quadratic polynomial phases / Chowla
  correlations in large-q or averaged ranges.  Our divisor-incidence
  weight `1_{k|F-x}` and fixed endpoint create a correlation with a
  dense family of phases of conductor `k~q^{n/2}`; Gowers-norm inverse
  theorems do not give uniform control over such growing-conductor
  divisor weights, and the fixed-q two-point affine-box estimate is
  still missing.
Verdict: no.

## 7. Burgess / stratification / incomplete character sums

- Fouvry--Shparlinski--Xi give power saving for short coefficient boxes
  over prime fields with `p->infty` and fixed polynomial degree d; their
  constants/saving depend on d, and their boxes have side `p^gamma`
  (`gamma<1`), not full lower coefficients with fixed high coefficients.
- Complete character-sum stratification (J. Xu) bounds complete sums of
  quadratic characters of `Disc`; this reproduces the Weil/Deligne
  `d^D` exponent, not a fixed-q uniform bound.  For our `F_q`, `q=p^e`,
  there is no ordered interval/Burgess structure, and d grows with n
  while q is fixed.
Verdict: no.

## Summary

| method | what works | exact obstruction |
|---|---|---|
| 1 Weil/Deligne | trace bound `b*q^{D/2}` | Betti `(2d)^D` too large at fixed q |
| 2 exact cohomology | `D=1` hyperelliptic `O(d sqrt q)`; `D>=2` unknown | degree growth; slice breaks S_d |
| 3 monodromy/rep | full S_d/equidistribution diagnostics | rank-one abelian monodromy; no single-trace phase cancellation |
| 4 large sieve/amplification | all-class variance/diagonal | one fixed class loses `q^{e/2}`; no dual family for product |
| 5 trace formula/L-fn | same Weil bound; large-q Chowla | conductor/degree grows at fixed q; no uniform moment |
| 6 sieve/Gowers | `mu^2`/phase orthogonality | parity problem; divisor incidence not low-degree phase |
| 7 Burgess/stratification | incomplete sums over prime fields, fixed d | reversed limit; no F_q box structure; degree-dependent constants |

No method closes `(AB-star)` or `S2<=n^C D`; a new uniform fixed-q
trace/two-point theorem remains necessary.
