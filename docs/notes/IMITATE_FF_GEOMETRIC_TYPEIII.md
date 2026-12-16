# Imitating the function-field geometric Type III bound over Z

The function-field bound (Deligne/Katz--Laumon/Sawin--Shusterman) uses:
1. reduction to a finite-field variety/variety of linear forms;
2. Frobenius trace formula with Betti/Weil weight bounds;
3. low-degree polynomial/Vandermonde sheaves (Artin--Schreier/Kummer)
   whose trace coefficients encode the arithmetic weights;
4. rank/conductor control uniformly in the parameter degree.

We try to imitate this for the primitive AC2 Type III core.

## 1. Finite-field geometry of the congruence part

For prime modulus `q`, residues `(m,n,r,s) mod q` are points of
`F_q^4`, and the product congruence
\[
  mr-ns=0
\]
is a genuine algebraic hypersurface over `F_q` (a quadric).  Additive
characters `e(hmr/q)` are characters of `F_q`; Gauss/Weil/Deligne bounds
for polynomial exponential sums over `F_q` can be applied to the
unweighted congruence sum.

However, the AC2 sum has arithmetic weights
\[
  W_q(a)=\sum_{\substack{m\equiv a(q),\\ m\text{ in short window}}}
     \Lambda(m),
\]
i.e. an arbitrary-looking function `W_q : F_q -> C` obtained from prime
powers in the short log window.  Replacing `Λ(m)` by `W_q(a)` turns the
sum into a weighted finite-field point count with weights `W_q(a)`.

## 2. Polynomial interpolation / sheaf rank blow-up

Every function `W_q` on `F_q` has a unique interpolating polynomial of
degree `<=q-1` (Lagrange).  Substituting this polynomial into the
exponential sum gives a polynomial phase/amplitude of degree `q-1`.
The Weil/Deligne bound for a polynomial sum of degree `d` over `F_q`
scales like `(d-1) q^{1/2}` (or `d` times Betti), so with `d~q` it gives
only `~q^{3/2}`, worse than the trivial weighted count and far from the
required `T^2 log^C(qT)`.

Equivalently, the trace sheaf for `W_q` has rank/Swan conductor of size
at least comparable to the number of independent residue weights `~q`;
there is no uniform low-conductor Artin--Schreier/Kummer sheaf whose
trace reproduces the prime-AP weights uniformly in `q,T`.  This is the
finite-field shadow of the fact that `Λ` is not a polynomial character
sum with bounded complexity.

## 3. Composite moduli

For composite `q`, residues lie in `Z/qZ`, not a field; the congruence
`mr-ns=0` lives on a finite ring with zero divisors/nonunits.  Splitting
by gcds/conductor decomposes into finite-field pieces of prime-power
moduli, but the prime-weight function `W_q` still has high complexity on
each factor; no low-rank sheaf.

## 4. What the function-field proof has that we lack

In `F_q[t]`, the weight `Λ_f(f)` is the coefficient of the logarithmic
derivative of the zeta/L-function of `F_q[t]`; it is **itself** a
Frobenius trace of a low-conductor sheaf/motive (Dirichlet character,
Kummer/Artin--Schreier, polynomial linear form).  Therefore the weighted
sum is a finite-field trace sum and Deligne/Weil bounds apply directly.
Over `Z`, `Λ(m)` is the coefficient of `-ζ'/ζ`/`-L'/L`, not a trace of
a finite-field Frobenius on the same parameter space; the formal
`F_q` interpolation sheaf has rank growing with `q`.

## 5. Could a Katz--Laumon Fourier transform help?

Katz--Laumon transforms finite-field trace functions and preserves
small rank/low conductor when the input phase has bounded degree.
Our input `W_q(a)` has no bounded-degree polynomial/sheaf representation
on `F_q`; Fourier transforming an arbitrary function on `F_q` preserves
its L2 norm (`Plancherel`), not a small rank/conductor.  No geometric
cancellation bound emerges; only the trivial `q^{1/2}`/#weights-scale.

## Verdict

We can imitate the **geometric setup** for the congruence
`mr-ns=0` over `F_q` and apply Gauss/Weil/Deligne bounds to unweighted
sums.  But the prime-weight function `W_q` has polynomial degree/sheaf
complexity `~q`, destroying the Frobenius rank/conductor bound needed
for `T^2 log^C(qT)`.  Mimicking the function-field proof over `Z`
requires a low-conductor sheaf/Frobenius object whose trace gives prime
weights uniformly in `q,T`—exactly the missing arithmetic Frobenius
realization; interpolation or finite-field Fourier analysis of arbitrary
`W_q` cannot supply it.
