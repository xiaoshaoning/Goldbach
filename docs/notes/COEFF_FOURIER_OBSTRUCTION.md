# Coefficient-space Fourier/Koszul differential: finite obstruction probe

After showing that common-divisor/poset gluing and canonical chain maps are
homologically trivial (`CROSS_DIFFERENTIAL_OBSTRUCTION.md`), the natural
remaining candidate for T3b was a Fourier/Koszul operator on the affine
coefficient space of `h` (`h in M_D`).  `scripts/ff_coeff_fourier_probe.py`
tests the basic prerequisites.

## 1. Translation does not preserve fiber type

The additive group of polynomials of degree `<D` acts regularly on the
monic box `M_D` by `h -> h+c`.  For fixed `Q`, this corresponds to
`f=Q-h -> f-c`.  It does **not** preserve the divisor poset or fiber
homology:

- `F_3[t]`, `Q=t^4`, `D=2`: among `27` translation pairs `(h,c)`,
  `14` change the Betti rank (squarefree vs nonsquarefree) of the fiber.
  Example:
  - `h=t^2, c=t`: `Q-h=t^4 = (t^2)^2` nonsquarefree, Betti rank0,
    `mu=0`;
  - `h=t^2+t`: `Q-h=t^4-t` squarefree, Betti rank1, `mu=1`.
- Thus translation does not induce an isomorphism or canonical chain map
  between the fibers `F_h` and `F_{h+c}`; the spaces have different
  homology ranks.

## 2. The Euler trace has no sparse Fourier support

For `Q=t^4`, `D=2` on `F_3[t]`, the Euler trace values `mu(Q-h)` over the
9-point affine box are
`[0,-1,0,1,0,1,1,0,1]`.
Its additive Fourier transform over `(Z/3)^2` has **all 9 frequencies
nonzero**, `max |Fhat| = 3`, `sum |mu| = 5`.  There is no sparse/low-frequency
structure that could yield a small Koszul/Fourier subcomplex at this finite
level.  (For `Q=t^3,D=1`, the trace is constant `-1` and Fourier transform
is a single frequency, but this is a tiny degenerate box.)

## 3. Why a canonical Fourier/Koszul differential is not available yet

A differential mixing `h` in the family complex would need one of:
1. a coefficient-space derivative `∂_i` that maps `F_h -> F_{h+t^i}` as a
   chain map for every `h` (or a compatible family of odd maps);
2. a Fourier transform that identifies the varying vector spaces
   `F_h` in a constant-rank vector bundle and turns translation into a
   differential;
3. a Koszul resolution of the summation functional `sum_h` with fiber
   coefficients.

Obstructions:
- fiber chain/Betti dimensions are not constant under translation
  (14/27 pairs change Betti rank in the probe), so there is no canonical
  constant-rank bundle / parallel transport;
- the Euler trace Fourier transform is not sparse (all 9 frequencies for
  `Q=t^4,D=2`);
- arbitrary linear-algebra lifts between fibers exist over `Q` but are
  noncanonical and do not give a uniform formula (CROSS_DIFFERENTIAL_
  OBSTRUCTION.md);
- over characteristic `p`, a usual de Rham/Koszul differential has
  Cartier/p-th-power degeneracies and does not preserve the divisor
  complex structure of `f=Q-h`.

## 4. Status and what to try next

The coefficient-space Fourier/Koszul route is **not** immediately
constructible in the naive form.  Remaining possibilities:
1. **Weighted/equvariant Fourier analysis** on the finite monoid of
   polynomials rather than the additive group: use multiplicative
   characters / Dirichlet L-functions (which do preserve divisor posets)
   together with additive characters; this is essentially the
   t-adic/Witt-character layer, not a new chain differential.
2. **Restricted coefficient subspaces** where factorization type is
   constant (e.g. fixed low coefficients with v_t(f)=0 and high-degree
   free? Betti still varies with squarefreeness), or use the discriminant
   double cover to make rank constant (`rank 1` local system sheaf); that
   returns to discriminant sheaf cohomology.
3. **Spectral operator on homology classes** (not geometric): choose an
   arithmetic pairing of squarefree fibers by e.g. divisibility of
   h-h', and prove uniform rank cancellation; this is an analytic/
   combinatorial matching problem, still open.
4. **Relative/cohomological operator via discriminant sheaf**:
   `F_h` maps naturally to the stalk of the rank-one Kummer sheaf, but
   standard sheaf trace formulas do not compress Betti ranks below the
   known `O(d^D)` bounds.
