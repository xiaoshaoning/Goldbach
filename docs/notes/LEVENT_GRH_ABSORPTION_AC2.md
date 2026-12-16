# What can be absorbed from Levent Alpöge's GRH proof to attack AC2?

The local notes (`Z_ATTACK.md` §4, `Z_TRANSFORM_WITH_TOOLS.md`,
`LEVENT_DERIVATIVE_ATTEMPT.md`, `ERH_READING.md`) summarize Alpöge's
GRH/Stepanov-theta-lift proof.  Ingredients:

1. CM theta functions on CM elliptic curves / totally definite unitary
   groups over a CM field;
2. invariant derivative `D=(1/2 pi i)d/dz`, with
   `D^a theta(0)/Omega^a` algebraic and divisible by powers of an inert
   prime `p` (p-adic multiplicity);
3. a chain of `~sqrt(X)` theta lifts supplying multiplicity for a
   Stepanov auxiliary determinant;
4. one-sided square-root bounds for single von Mangoldt/character sums,
   and via Landau's theorem a zero-free half-plane / GRH.

## What can be absorbed into our AC2/cohomology framework

### 1. On-line zero location (GRH/ERH)
The theorem puts Dirichlet/Dedekind L-zeros on `Re s=1/2`.  This validates
the spectral interpretation of `gamma` and makes the zero-pair eigenvalues
`e^{iL gamma}` unit-modulus.  It removes the "off-line zero" obstruction
but gives no spacing/pair-correlation bound; AC2 remains an on-line
pair-correlation problem.

### 2. Invariant derivative D as a local CM/weight operator
The CM differential/divisibility can be adjoined as a **local CM/theta
sector** to our Z cohomology:
- `D` gives a differential grading and p-divisibility filtration on CM
  theta values;
- `D^a theta(0)/Omega^a` can act as a local weight/valuation operator at
  inert primes, analogous to a pure local Frobenius weight;
- tensor with `C_{Z,q}` character coefficients could supply a CM-side
  local Frobenius/weight bookkeeping for individual characters.

But D is:
- characteristic-0 differential on CM/theta values, not an operator on
  integer `n` intervals;
- one-sided divisibility/vanishing order at individual inert primes, not
  a global additive/Frobenius trace;
- unable to encode the parity of integer `mu(n)` (no quadratic-discriminant
  character identity for integer `mu` on intervals).

### 3. Stepanov determinant / one-sided square-root bounds
Alpöge's determinant gives GRH-quality square-root bounds for
**single** Dirichlet/von Mangoldt sums twisted by characters.  This can be
absorbed to control:
- individual character zero sums / individual `Lambda` exponential sums;
- principal/diagonal pieces and single-character TChar-type bounds;
- zero-free/GRH-level inputs in our spectral complex.

It cannot control:
- averaged-over-moduli `q<=x^{1-eps}` with `max_a`;
- product `Lambda(m)Lambda(n)Lambda(r)Lambda(s)` / four-prime product
  congruence;
- signed `Lambda x mu` two-point correlations (twisted `EH_mu`);
- pair correlation of distinct zeros or characters.

### 4. Theta-lift chain as finite multiplicity model (single-variable only)
The chain of theta lifts supplies finite-rank multiplicity for one
single-character determinant—an automorphic analogue of bounded Betti for
a single zero-free argument.  It could replace the infinite exterior
multiplicity in the single-character sector, but:
- it has no tensor/two-point insertion for the Hermitian zero-pair kernel;
- no automorphic period carrying two independent arithmetic insertions
  (Rankin–Selberg type) is constructed;
- uniformity is per character/modulus window, not over `~N^theta` moduli
  with `max_a`.

## What would be needed to extend GRH proof to AC2

To absorb the proof into AC2 one must extend the theta-lift/Stepanov
determinant to:
1. a **two-insertion / Rankin–Selberg period** whose period/correlation is
   a product of two arithmetic inputs (zero-pair/fourth moment);
2. a **two-sided signed/Hermitian functional** (Alpöge's determinant
   supplies one-sided positivity/divisibility; AC2 requires cancellation
   of the off-diagonal Gram energy);
3. **family-uniform** determinant bounds over `q<=x^{1-eps}` and all
   characters with `max_a`, not just a single fixed modulus/character;
4. a way to encode **integer `mu` parity/Λ weights**, which is not a
   finite-order character/CM theta coefficient;
5. complex zero-pair spacing/repulsion control (GRH alone only locates
   zeros, not pair correlation).

## Absorption scorecard

| Alpöge GRH ingredient | Absorbed into AC2? | Obstruction |
|---|---|---|
| GRH/zero on line | Yes (hypothesis/input) | zeros on line but spacing/pair correlation unknown |
| invariant derivative D / p-divisibility | Partial, as local CM weight/valuation sector | one-sided, per-inert-prime; no integer mu parity/global additive trace |
| Stepanov determinant one-sided bound | Yes for single-character/principal terms | no averaged moduli/max_a/four-point product |
| theta-lift chain multiplicity | Partial for single-variable sums | no two-point/Rankin–Selberg insertion |
| one-sided positivity | No | AC2 needs signed/Hermitian off-diagonal cancellation |
| family uniformity | No | only per-character/modulus window |

## Verdict

Levent Alpöge's GRH proof can be absorbed as:
- the GRH/on-line zero location input;
- a local CM/theta invariant-derivative weight/valuation sector;
- one-sided square-root bounds for **single** character/von Mangoldt sums
  (principal/diagonal pieces, individual TChar bounds);
- a single-variable theta-lift multiplicity model.

It does **not** directly yield AC2: it lacks averaged-moduli/max_a
control, a two-point/Rankin–Selberg theta insertion, signed/Hermitian
off-diagonal cancellation, integer `mu` parity encoding, and microscopic
zero-pair repulsion.  Extending the theta-lift to a two-insertion
Rankin–Selberg/relative trace formula with uniform level aspect is the
concrete hypothetical route; currently open.
