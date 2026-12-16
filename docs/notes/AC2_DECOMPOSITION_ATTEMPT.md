# Decompositions to bridge the AC2 / fourth-moment mismatch

We try decomposing the AC2 zero-pair kernel and product congruence into
pieces that resemble the approximate-functional-equation (AFE),
character-orthogonality, or Montgomery compact-support inputs.

## 1. Dyadic Fourier decomposition of the Lorentzian kernel

Write
\[
  w(u)=\frac{4}{4+u^2}=\int e^{-2|\xi|}e^{i\xi u}\,d\xi .
\]
Split the Fourier integral into dyadic/truncated bands
`2^j <= |xi| <= 2^{j+1}` plus tail `|xi|>K`:
- on each band, the kernel `w_j(u)` has **compact Fourier support**
  `[2^j,2^{j+1}]` (smooth cutoff), so Montgomery-type pair-correlation
  test-function theorems apply in principle;
- the tail satisfies
  \[
    |w(u)-w_K(u)|
    \le \int_{|\xi|>K} e^{-2|\xi|}d\xi
    = e^{-2K},
  \]
  hence for `T`-scale bounds one needs `K >= (A/2)\log T` (or
  `\log x`) to make the tail `<=T^{-A}`.

Obstruction: Montgomery's error/form-factor estimate depends on `K`
(and on `q,T`) and is only proved for fixed compact-support test
functions under GRH; no uniform estimate for `K~A log T` across
`q<=x^{1-eps}` exists.  The dyadic decomposition isolates the same
open zero-repulsion estimate in each band, and the number of bands is
`O(log T)`.

## 2. Dyadic prime/log-window decomposition

The explicit-formula coefficients `a_n(t)` are localized to
`|log n - t|<=1/T`, i.e. relative width `1/T`.  Split into dyadic
subwindows `n ~ 2^j e^t / T`:
- each piece is a Dirichlet polynomial of length `N_j` supported in a
  short interval;
- large-sieve/mean-value estimates can be applied to each piece;
- summing over `O(log T)` pieces gives only a logarithmic factor.

Obstruction: AFE shortens a central L-value to length `sqrt(q)`, whereas
these pieces have length `x/T` with `x=e^L`; no AFE converts them to
`sqrt(q)`.  The piecewise arbitrary Dirichlet polynomials still require
the subtracted fourth-moment estimate.

## 3. Product-congruence decomposition by gcd/prime support

Split the four-prime product congruence `mr==ns mod q` by:
- whether variables share primes with `q` (nonunits separated);
- common factors/gcd among `m,n,r,s` (smooth/rough split, Vaughan
  decomposition);
- prime powers vs primes (`Lambda` support);
- character ratio `s`: `s=0` principal, order 2 real, high-order complex.

This isolates:
- principal/diagonal terms (bounded by zero counting/BDHT-type input);
- smooth/common-divisor pieces (controllable by divisor sums);
- a **primitive four-prime, pairwise-coprime-to-q** core.

The primitive core still has the product congruence and flat product
phase `e(hmr/q)`; no AFE/Kloosterman kernel arises, and the parity
barrier persists.  This matches the earlier principal/real split finite
data where complex-complex terms dominated.

## 4. Decomposition in `q` and `T` regimes

Split `q<=Q<=x^{1-eps}`:
- `q<=x^{2eps}`: fixed/small modulus; crude zero-counting/trivial
  bounds lose `q^2<=x^{4eps}`, absorbable into `x^eps`;
- `x^{2eps}<q<x^{1-2eps}`: middle regime requiring uniform
  level-aspect fourth moment;
- `q>=x^{1-2eps}`: large modulus; `x/q<=x^{2eps}` helps in
  large-sieve bounds, but the `phi(q)^2`/diagonal subtraction issue
  remains.
No regime yields a complete bound; the middle/large regimes retain the
same subtracted fourth-moment problem.

## 5. Height `T` decomposition vs `q`

Split `T`:
- `T<=q` low zeros: limited number `~T log(qT)`; crude/unit-interval
  bounds;
- `T>>q` high zeros: prime window shorter, but pair kernel still
  requires microscopic zero repulsion; no AFE height-aspect theorem
  covers the zero-pair window.
No complete proof.

## Outcome

The decompositions successfully isolate:
1. principal/diagonal/smooth terms;
2. compact-support frequency bands/tail;
3. primitive complex-character four-prime product-congruence core.

But the core in each decomposition is the same unresolved subtracted
short-window fourth-moment/zero-pair energy; no AFE shortening,
Kloosterman kernel, or unconditional zero repulsion appears.  The
mismatch cannot be removed by decomposition alone; it localizes the
missing analytic input to the primitive four-prime core.
