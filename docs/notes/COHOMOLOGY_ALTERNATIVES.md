# Other cohomology theories tried for the S2 / affine-box estimate

Question: can a cohomology theory different from the discriminant
cohomology of Gou--Wang--Xu (arXiv:2611.18825, Props. 7.1--7.3) prove
    S2(F,e) <= n^C D(F,e)
or the constrained affine-box mu bound `(AB)`?  The short answer is no:
each alternative either reduces to the same discriminant sheaf, loses
the constants, or cannot represent `Lambda`/`mu`/the congruence.

## 1. Direct l-adic Weil bound on the discriminant double cover

By Stickelberger's theorem, for a monic squarefree polynomial `f` of
degree d over F_q,
    mu(f) = (-1)^d * (Disc(f) / q)
(and both vanish/are zero when Disc(f)=0).  Thus
    sum_{h in M_D} mu(Q-h)
can be written as a quadratic-character sum of `Disc(Q-h)`, a polynomial
of degree `<= 2(d-1)` in the D free coefficients of h.

Deligne's Weil bound for a nondegenerate polynomial of degree e in L
variables gives `<= (e-1)^L q^{L/2}`.  Here L=D, e~2d, so this is
    (2d)^D q^{D/2}.
The `q^{D/2}` saving is better than Gou--Wang--Xu's `q^{3D/4}`, but the
constant `(2d)^D = q^{D log_q(2d)}` grows exponentially in D with an
unbounded factor `log_q d` as `n,d -> infinity`.  At fixed q and
`d->infty`, it destroys the saving completely.  This is the same reason
Gou--Wang--Xu replace the discriminant by degree-<=4 equations on an
ambient space of dimension `L+2d`: they lose `q^{3D/4}` but get only
`10^{D+2d}`; even that is too large at `q>75353p^2` (`10^{2d}=q^{0.34d}`).

## 2. Rigid / p-adic / crystalline / prismatic / syntomic cohomology

For point counts over F_q these theories compute the same Frobenius
trace / zeta function as l-adic etale cohomology.  They can replace
l-adic proofs of Weil bounds but cannot improve the Betti-number or
dimension constants, and they do not provide a new handle on the
multiplicative function `mu` (which enters only through Stickelberger/
discriminant or through divisor incidence).  Dwork cohomology computes
exponential sums, not sums of `mu` or `Lambda`; `Lambda` is supported on
prime powers and is not a bounded-degree additive/multiplicative
character.

## 3. Configuration-space / homological inclusion-exclusion (Das--Howe)

This is exactly the engine behind Gou--Wang--Xu Props. 7.1--7.2.  It
gives vanishing ranges for compactly supported cohomology of open
discriminant complements in a linear family `f_i(w)=a_iw+b_i`.  For our
slice we would need:
- `s=1` with an extra congruence `c|a+kh` (a residue condition modulo a
  polynomial `c` of degree up to D): after `h=rho+cw` this is still an
  affine linear family, so `s=1` cohomology handles `mu(Q-h)` with the
  same `10^{O(d)}` constant problem as in section 1.
- a `s=2` determinant configuration to control long divisors/two mu
  factors; our pair sum has no relation `a_1b_2-a_2b_1=Dconst` and after
  expanding `Lambda` has a divisor congruence plus one `mu` factor, so
  Prop. 7.2 does not apply.
The homological inclusion--exclusion theory itself introduces no new
cancellation mechanism beyond the discriminant sheaf.

## 4. Sheaf Fourier transform / Kloosterman and trace-function cohomology

Additive characters could encode `k | F-x` by averaging over characters
of `F_q[t]/k`, and Deligne/Kloosterman sheaf bounds could in principle
bound exponential sums in `x`.  Obstructions:
- the characters have conductor `k` of degree `e~n/2`, so the relevant
  sheaf has conductor/rank growing with the modulus; no uniform bound.
- `mu(F-x)` is not the trace function of a bounded-conductor sheaf; it
  is a multiplicative arithmetic function, only expressible via the
  discriminant double cover or via divisor expansions.
- the outer sum over all `k` degree e couples moduli of different
  conductors; the Fourier transform does not preserve squarefree
  restriction/coprimality.
Recent short-sum trace-function results (e.g. arXiv:2512.24080, large
fixed q, slopes <=1, no Artin--Schreier factors) also deal with single
trace functions over squarefree moduli, not products with `mu`/`Lambda`
or fixed-class incidence second moments.

## 5. Cohomology of the incidence variety `a+kh=c z`

Expanding `Lambda` introduces the variety of triples `(h,c,z)` with
`a+kh=c z` (plus `c,z` monic and coprime conditions).  This is a
bilinear hypersurface of degree 2 in a growing number of variables;
its compactly supported cohomology has Betti numbers exponential in
`deg c` and no known vanishing in the linear range needed for a power
saving.  Summing `mu(c)mu(Q-h)` over this variety is a two-point
Mobius correlation with a nonlinear (product) equation, not an affine
linear-form family; Das--Howe inclusion--exclusion does not supply the
needed vanishing.

## 6. Motivic / A^1-homotopy / Chow cohomology

These compute motivic point counts/algebraic cycles; for finite-field
point sums they recover the same Lefschetz trace as l-adic cohomology.
There is no known specialization bounding the Mobius function or prime
powers in a moving congruence class/affine box; prime powers are not
algebraic cycles of bounded degree in the parameter space.

## 7. Function-field automorphic / Rankin--Selberg L-function methods

Dwork/L-function methods can handle correlations of Dirichlet
coefficients via Rankin--Selberg type factorizations.  The sequence
`w(x)=Lambda(x)mu(F-x)` has a fixed endpoint `F`, not a fixed shift or
multiplicative convolution; its Dirichlet series in `x` is not an
Euler product (the `mu(F-x)` twist breaks multiplicativity), so no
Rankin--Selberg/Euler-product cohomological factorization is available.

## 8. Finite discriminant/Weil-bound probe (`discriminant_weil_probe.py`)

For `p=3,5,7`, monic `Q=t^d` and all `h in M_D` (`D<d`):
- **Stickelberger identity verified with 0 mismatches** in all tested cases:
  `mu(Q-h) = (-1)^d Legendre(Disc(Q-h))` (including Disc=0 -> mu=0).
- Actual sums `|S|=|sum_{h in M_D} mu(Q-h)|` satisfy
  `|S|/p^{D/2}` in `0.00--2.24` across tested `(p,d,D)`, i.e. the finite
  data are consistent with square-root cancellation (and far better than
  trivial `p^D`).
- The cohomological bounds are enormously loose:
  * Gou--Wang--Xu `s=1` bound `10^{D+2d+1} p^{3D/4+3}` is
    `10^{11}--10^{19}` times larger than `|S|` in these cases;
  * Deligne bound `(2d-2)^D p^{D/2}` is `10--10^4` times larger.
  This confirms the analytic issue is the constants/Betti bounds, not the
  square-root exponent, and finite data cannot improve the constants or
  prove uniform bounds.

## Conclusion

No alternative cohomology theory removes the core obstruction:
- all finite-field cohomology theories give the same Weil/Frobenius
  bounds and the same Betti-number constants;
- direct Weil on the discriminant loses `(2d)^D`;
- p-adic/rigid/crystalline/prismatic/syntomic/motivic theories give no
  new bounds for `mu`/`Lambda` sums;
- trace-function/Kloosterman sheaves do not represent `mu` or the
  varying modulus/coprimality;
- incidence-variety cohomology lacks a linear-form vanishing theorem.

Thus the only cohomological tool that comes close is the
discriminant-cover/Das--Howe framework already used by Gou--Wang--Xu,
and it fails here because of (i) `10^{O(d)}` constants at
`q>75353p^2`, (ii) the missing `s=2` determinant structure, and (iii)
the `Lambda` divisor congruence.

## 9. Representation-theoretic / monodromy decomposition attempt

Could representation theory of a monodromy group produce Frobenius-trace
cancellation?

- Our local system on the complement of `Disc(Q-h)=0` is the rank-one
  quadratic (Kummer/sign) sheaf.  Its geometric monodromy is abelian
  (`Z/2`); the associated double cover only decomposes cohomology into
  even/odd eigenspaces (`mu(f)=(-1)^d chi(Disc)`).  There is no large
  nonabelian representation whose character orthogonality could force
  cancellation of the global Frobenius trace; the trace is simply the
  difference of traces on the two eigenspaces of the double cover.
- For the full coefficient space of monic degree-d polynomials, the
  `S_d` action on roots/configuration space gives known representation
  stability and can compute Betti numbers (Church--Farb--Putman,
  Hersh--Reiner, Jimenez Rolland--Wilson).  But fixing the high
  coefficients of `Q` (the affine slice `Q-h`) breaks the `S_d`
  symmetry; there is no group action on the slice whose invariants
  decompose the trace.  Averaging over `Q` restores symmetry but gives
  only the distributional/variance results, not a fixed-Q bound.
- For a single Frobenius element at fixed `q`, representation theory
  controls weights/ranks/conductor and gives the Deligne bound
  `dim * q^{D/2}`; it does not control the complex phases of the
  Frobenius eigenvalues, which is exactly what is needed to beat the
  Betti factor `d^D`.  Character bounds (Katz/Larsen alternative,
  vertical Sato--Tate) require averaging over many Frobenius elements in
  the family, whereas our theorem needs a deterministic bound for the
  global trace at one fixed field size and endpoint.
- Passing to Fourier/Kloosterman sheaves can create large-rank
  nonabelian monodromy (`SL_r`) for some families, but the rank here
  grows with the discriminant degree/ambient dimension; character-rank
  bounds still leave an exponential-in-`d` factor, and the fixed-class
  `Lambda x mu` incidence product is not a single sheaf trace.

Conclusion: representation theory explains the symmetry/variance of the
family and can bound Betti ranks, but does not provide the missing
deterministic phase cancellation among Frobenius eigenvalues for the
fixed-`Q` rank-one discriminant sheaf.

