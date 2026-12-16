# Parallel attack: Möbius incidence homology + historical residual-sum methods

We combine our exact Möbius incidence homology/affine-fibration recursion
with the historical analogues (minor arcs/circle method, polynomial-sequence
Möbius cancellation, dispersion/entropy decrement).

## 1. Our affine-fibration recursion (exact)

For `D>=d/2` and monic `Q` degree `d`, set `L=d-D`.  For `1<=s<=d-D-1`
and `w in M_s`, let `g_0(w)` be the unique monic degree `d-s` polynomial
solving the top `d-D` coefficient matching for `Q-h=g w`, and let
`u` run over polynomials of degree `<D-s`.  Then
    S(Q) = sum_{h in M_D} mu(Q-h)
         = - sum_{s=1}^{d-D-1} sum_{w in M_s}
             sum_{deg u<D-s} mu(g_0(w)+u).
The map `(w,u) -> g_0(w)+u` is an affine fibration over `w`; verified on
finite cases (`affine_divisor_probe.py`).

## 2. Historical parallel: circle method / minor arcs

- The s-summation/fibration is the analogue of a **major-arc/main-term
  decomposition**; the residual sum
      R_s = sum_{w in M_s} sum_{deg u<D-s} mu(g_0(w)+u)
  is the minor-arc/residual parameter sum.
- Historically, major arcs are evaluated by L-functions/orthogonality;
  minor arcs require either:
  * pointwise exponential-sum cancellation in the parameter `w`
    (Vinogradov/Weil/Burgess/Deligne),
  * dispersion/averaging over a second variable (Linnik/BV/DFI),
  * entropy-decrement/averaged Chowla (Tao/MRT).
- Binary Goldbach is open precisely because minor arcs are too large; the
  ternary problem succeeds because the extra variable supplies enough
  averaging.  Our recursion has one base variable `w` (dimension s) and
  one affine fiber variable `u` (dimension D-s); the exact missing piece is
  cancellation of the *joint* residual sum, not just separate bounds.

## 3. Historical parallel: Sawin--Shusterman polynomial Möbius sums

The map `w -> g_0(w)+u` is a polynomial family in the coefficients of
`w` (with `u` as low-coefficient parameter).  A direct analogue of
Sawin--Shusterman's `mu`-on-polynomial-sequences results would be:
    (PS) |sum_{w in M_s} mu(g_0(w)+u)| <= C q^{s/2} d^C
uniformly in `u,d,D,s` at fixed `q`.
- In the large-`q` regime, Sawin--Shusterman-style trace-function
  cohomology can give such bounds for controlled-degree families.
- Even assuming (PS) separately for each `u`, summing over all `u`
  (`~q^{D-s}` values) gives only
      sum_u |sum_w ...| <= C q^{D-s/2} d^C,
  losing `q^{(D-s)/2}` relative to target `q^{D/2}`; the sign cancellations
  among different `u` are lost.
- Thus the needed statement is a **coupled (w,u) cancellation** (or an
  L∞/phased average over the affine fibration), not a separate `w` bound.
  This is exactly the same phenomenon as the incompatibility between
  separate multiplicative-character bounds and the L∞ residue bound.

## 4. Homological translation: spectral sequence of the fibration

The fibration `(w,u)->g_0(w)+u` suggests a Leray/spectral sequence for the
incidence homology:
    E_2^{p,q} = H^p(base_w; R^q pi_* (Möbius homology))
              => H^{p+q}(total).
The s-sum is the alternating sum over the fibration strata.  A bound on
the trace requires:
- either all differentials `d_r` cancel the high-`p,q` terms
  (a new vanishing/small-model theorem);
- or a uniform Frobenius eigenvalue/phase cancellation on `E_2`, which is
  the same missing analytic input.
The finite homology probe (`homology_incidence_probe.py`) shows the total
chain/homology rank is much larger than the Euler characteristic, so the
cancellation is purely Euler-characteristic unless new differentials are
proved.

## 5. Parallel hybrid hypothesis (explicit)

To make the parallel attack precise, the required new theorem can be
stated as:

**(AFC) Affine-Fibration Cancellation.**  There exist `C(q)` and a fixed
`C` such that for all `d,D,Q` and all `0<=s<=d-D-1`,
    | sum_{w in M_s} sum_{deg u<D-s} mu(g_0(w)+u) |
      <= C(q) q^{(D-s)/2} ...  ?
No: this separate bound is insufficient (it sums to `q^{D-s/2}`).
The correct needed form is the **joint** one
    | sum_{w in M_s} sum_{deg u<D-s} mu(g_0(w)+u) |
      <= C(q) q^{D/2} / d^A
with signs; summing over `s` would give `d * q^{D/2}` and can be absorbed
into `d^C` (or require each s-sum `<=q^{D/2}/d^A`).
Equivalently, in homology language: a uniform `d^C q^{D/2}` bound on the
Frobenius trace on the total affine-fibration complex, not termwise on
`w` or `u`.

## Conclusion

Combining the incidence homology with the circle-method/polynomial-sequence
parallel clarifies the remaining obstacle: the affine fibration is exact,
but one needs **joint** `(w,u)` cancellation (minor-arcs/phased average),
not separate `w` and `u` estimates.  Historical tools give:
- large-`q`/fixed-degree cancellation (Sawin--Shusterman, FSX, Weil/Burgess),
- averaged/dispersion bounds when a second averaging variable exists,
- entropy decrement/averaged Chowla in integer settings.
None applies uniformly at fixed `q` with growing `D,d` to this joint affine
fibration; AFC remains open.
