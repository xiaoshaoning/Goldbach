# Further transforms of the principal-unit p-group U=(1+t F_q[t]/t^L)^x

The scalar-line reduction leaves the character average over
`U_L = 1+t F_q[t]/t^L`, a finite abelian p-group of order q^{L-1}, with
characters corresponding to wildly ramified Dirichlet characters mod t^L.
Tried the natural further transforms:

## 1. Filtration / conductor tower

There is an exact sequence
    1 -> K_L -> U_L -> U_{L-1} -> 1,
where `K_L = {1 + c t^{L-1} : c in F_q}` is isomorphic to the additive
group `F_q`.  Characters of `U_L` split according to their restriction to
`K_L` (and extend because C^x is divisible).  Thus the sum over
characters mod t^L can be organized as a tower of q-fold choices at each
level L.  However `c_d(Lambda)=[z^d]1/L(z,Lambda)` couples all levels:
the L-function of a character of exact conductor s depends on the whole
Witt-vector parameter, not multiplicatively on the conductor layers.
Recursing only replaces the phased sum by a nested sum over additive
characters of the graded pieces; no cancellation or uniformity in L
follows (each layer would need the same L-infinity bound).

## 2. Witt-vector / Artin-Hasse coordinates

For p odd, the big-Witt/Artin-Hasse decomposition identifies `U_L`
(noncanonically) with a product of p-primary cyclic groups; characters of
`U_L` are given by additive phases on Witt coordinates (equivalently
Artin-Schreier-Witt characters).  In principle the phased character
average becomes an exponential sum over Witt coefficients.
Obstruction: `mu(g)` is multiplicative in the polynomial `g`; after
passing to additive/Witt coordinates the Euler product for
`L(z,Lambda)` disappears, and the resulting exponential sum of
`mu(g)` against a nonlinear Witt phase has no known cancellation method.
For `L <= p` the truncated logarithm gives a simpler additive
identification `U_L ≅ tF_q[t]/t^L`, but even then the twist destroys the
Euler product and leaves an unproved additive Möbius sum (and the
uniform regime `L~d/2` has `L > p`).

## 3. Pontryagin duality / explicit reciprocity

Since U_L is finite abelian, its character group is abstractly isomorphic
to U_L.  Choosing an isomorphism (via local class field theory / residue
pairing) turns the inverse Fourier transform back into a residue sum over
`U_L` (the original problem), or into an Artin-Schreier-Witt trace
function.  The duality is tautological; it does not create a smaller group
or a fixed-rank sheaf.  For the canonical local pairing, the phase is a
Witt residue involving `g'/g` (logarithmic derivative); expanding `g`
still produces a high-degree rational function of the coefficients, with
the same degree/Betti growth.

## 4. p-adic / rigid-analytic stationary phase

One can view `U_L` as a p-adic analytic group and apply p-adic stationary
phase/Igusa local zeta function techniques to character sums of analytic
phases.  Obstruction: `mu(g)` is not a p-adic analytic function of the
coefficients of `g`; expanding `mu` via squarefree/discriminant characters
returns to the discriminant sheaf whose Betti bounds grow as `d^D`.
Stationary phase applies to the phase, not to the arithmetic Mobius
weight.

## 5. Pass to a nonabelian overgroup

The affine group `Aff(F_q)` (translations and scalings) acts on coefficient
space; for fixed slice `D`, scalings only in the subgroup
`lambda^{d-D}=1`, translations one parameter.  Inducing characters from
`U_L` to a larger nonabelian group (e.g. affine transformations of
`F_q[[t]]` modulo t^L) could use representation theory, but the averaged
object `mu(Q-h)` is not invariant under such an overgroup (only
translations, and the small scaling subgroup); there is no symmetry to
average over, and no nonabelian Kuznetsov/trace formula for the Möbius
coefficients.

## 6. Dualize via the reciprocal/t-adic transform

The reciprocal transform exchanges fixed high coefficients with low
congruence classes; combined with the scalar line it gives the
`H x U` decomposition already used.  Applying it again returns the
original slice, so the transform is an involution with no further
reduction.

## Conclusion

Further transforms (conductor tower, Witt/Artin-Hasse coordinates,
Pontryagin duality, p-adic stationary phase, nonabelian extension) are
exact formal reorganizations but either return the original residue sum,
destroy the Euler product for `mu`, or require analyticity/symmetry that
the Mobius weight lacks.  The p-group average over `U_L` with conductor
`L~d/2` remains the same L-infinity phased character problem.

## Finite probe of U_L and scalar-line identity (`pgroup_transform_probe.py`)

- **Group structure/orders**:
  * `p=3,L=2`: `|U|=3`, all nonidentity order 3 (`C3`);
  * `L=3`: `|U|=9`, all nonidentity order 3 (`C3 x C3`);
  * `L=4`: order distribution `1:1, 3:8, 9:18` (`C9 x C3`, size27);
  * `L=5`: `1:1, 3:26, 9:54` (`C9 x C3 x C3`, size81);
  * `p=5,L=2`: `C5`; `L=3`: `C5 x C5` (size25).
  The filtration sizes are `|U_k|=p^{L-k}` as expected, but the
  invariant factors show the p-group is multi-dimensional (not cyclic)
  for L>=3; e.g. `C9 x C3 x C3` at p=3,L=5, so character averaging is
  genuinely high-rank.
- **Truncated logarithm test**:
  * `p=3,L=2,3` and `p=5,L=2,3`: `log(uv)=log u + log v` passes all tested
    pairs (9/81/25/625, 0 failures);
  * at `p=3,L=4`, denominator `n=3` is noninvertible mod 3, so log is
    unavailable (0 valid tests, denominator obstruction hits exactly at
    L>p).  Thus additive log-linearization works only for L<=p, whereas
    our regime L~d/2 arbitrarily large requires Witt coordinates.
- **Scalar-line reciprocal identity** (nonzero `f(0)` part):
  for `p=3,d=5,L=2,3,4` and `p=5,d=4,L=2,3`, we verified
      sum_{h in M_D, f(0)!=0} mu(f) = sum_{s in F_p^*} a_d(sR)
  with exact matches in all 5 cases (`left_nonzero=line_sum`; the
  `f(0)=0` part handled separately as the `v_t=1` stratum).
  This confirms the scalar-line reduction `G -> H x U` exactly on finite
  data, while the p-group invariant factors/logarithm obstruction show
  why no further additive linearization is available in the growing-L
  regime.

