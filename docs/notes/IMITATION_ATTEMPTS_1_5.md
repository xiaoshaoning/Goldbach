# Attempts to imitate the five closest proof templates (one by one)

Goal: try to derive a bound sufficient for Lemma BC or `S2(F,e)<=n^C D(F,e)`
from each of the five templates listed in ANALYTIC_CANCELLATION_ATTEMPT.md
section 9.  Outcome: all five stop at explicit obstructions; no proof claimed.

## 1. Sawin--Shusterman linear-form bound (Cor. 6.1)

Slicing: let `F=a+kQ`, `deg a<e=deg k`, `d=n-e=deg Q`.  For `z=Q-h`,
`h in M_D`, `D<d`, put
    x = F-kz = a+kh,
    S_D(k) = sum_{h in M_D} Lambda(a+kh) mu(Q-h).
The actual term is
    W(k) = mu(k) sum_{h in M_D, (k,Q-h)=1} S_D term with mu(Q-h),
and
    T_F(k) = sum_{h in M_D} Lambda(a+kh) mu(k(Q-h)).

### What Cor. 6.1 gives
For the Lambda form `(a,k)` (degree `m=e`) and mu-form `(Q,-1)` (constant
degree `d`, slope degree 0), Cor. 6.1 applies on slices
    D >= D0 := max(delta_tilde d, e/alpha)
whenever `e<=theta'n`, `theta'<1/2` and `alpha>theta'/(1-theta')`.
The low slices `D<D0` are trivially `<= n q^{D0}`; this is the proof of
Lemma BC's stated all-`z` bound
    |sum_{h in M_D} Lambda(a+kh) mu(Q-h)| << q^{D(1-c_0)}.
The `c0=1` restriction to monic `x=F-kz` is harmless: it is exactly the
slice `g=Q-z=h` monic; the same Cor. 6.1 bound applies.

### Where the imitation stops
The actual `T_F(k)` needs `mu(k(Q-h))`, not `mu(Q-h)`.
- If we keep `mu(k(Q-h))` as a single linear form in `h`, its constant term
  `kQ` has degree `n`; Cor. 6.1 then needs `D>=delta_tilde n` (rather than
  `delta_tilde d`), and the trivial D-range is too large for `D<d`.
- If we factor `mu(k(Q-h))=mu(k)mu(Q-h) 1_{(k,Q-h)=1}`, expanding the
  coprimality indicator over primes `P|k` gives terms with coefficient
  `k a` of degree `e+deg a`.  For `deg a` small this is still inside
  `theta'n`, but for `deg a` beyond the slicing threshold the coefficient
  degree exceeds `theta'n`; the trivial bound there gives a tail
  `q^{(d-r)}n` (or larger after divisor counting) that cannot be absorbed
  into `q^{d(1-c)}` uniformly in `n`.
- Iterating the recursion over all primes of `k` gives the exact identity
  `W(k)=sum_{r_P>=0} A(k prod P^{r_P})` verified in
  `lemma_bc_probe.py`, with a nonzero high-degree tail.
Thus template 1 proves the all-`mu(Q-h)` bound but not the coprime/monic
`mu(k(Q-h))` bound.

## 2. Gou--Wang--Xu discriminant cohomology (Props. 7.2--7.3)

For the constrained affine-box mu sum
    M(c,D,Q,rho) = sum_{h in M_D, h==rho mod c} mu(Q-h),
write `h=rho+c w`, `w in F_q[T]_{<L}` with `L=D-deg c` (after shifting a
monic leading term if needed).  Then `Q-h = (-c)w + (Q-rho)` is an
`s=1` affine family with `a_1=-c`, `b_1=Q-rho`, `deg a_1=L`?  More
precisely `deg b_1=d=n-e` and `deg a_1+ L = deg c + (D-deg c)=D<d`, so
the degree condition `n_1>=deg a_1+L` holds.

### What can be imported
Proposition 7.3 (`s=1`, with optional coprimality to a fixed polynomial
`D0`) gives
    |M(c,D,Q,rho)| <= 10^{L+2d+deg D0+1} q^{3L/4+3},
where `L=D-deg c`.  This is a genuine affine-box mu bound with a
`q^{L/4}` power saving (and can include `(k,Q-h)=1` by choosing
`D0=k`, `deg D0=e`).

### Where the imitation stops
1. **Constants.**  `10^{2d}` is `q^{2 d log_q 10}`.  At the theorem
   threshold `q>75353 p^2` (e.g. `p=3`, `q~7e5`, `log_q 10 ~0.17`),
   this factor is `q^{0.34 d}`.  Since `L=D-deg c<d`, the `q^{L/4}`
   saving is smaller than the constant loss; the bound is worse than
   trivial for all slices.  Gou--Wang--Xu's `q>10^{200}` is precisely
   what absorbs these constants.
2. **Hypothesis `(a_1,b_1)=1`.**  Prop. 7.2 requires `(a_1,b_1)=1` in the
   `s=1` case.  Here `a_1=-c`, `b_1=Q-rho`; `(c,Q-rho)` need not be 1
   (only `c` divides `a+kh`, not `Q-rho`).  Splitting by the gcd would
   introduce another divisor sum.
3. **Sum over `c`.**  After expanding `Lambda(a+kh)`, we need the signed
   sum `-sum_c mu(c) deg c M(c,D,Q,rho_c)`, not one term.  Termwise
   absolute summation over `c` loses; applying Prop. 7.3 termwise still
   faces the `10^{2d}` constant at our `q`.
4. **Two-form determinant absent.**  Prop. 7.2's `s=2` form (needed for
   the long-divisor tail where two mu arguments are coupled) requires
   `a_1 b_2 - a_2 b_1 = Dconst`, which does not appear in our single-mu
   affine box.
Thus template 2 gives a true affine-box mu estimate only in a
much-larger-`q` regime and does not close our problem.

## 3. Sawin (Acta 2024) single-function levels of distribution

Sawin's Theorem 1.1 bounds
    sum_{f in M_N, f==rho mod c} mu(f) = O((q^{N-m})^{1-delta}),
`m=deg c<=theta N`, under a threshold `q> e^2(1+theta)^2/(1-theta)^2`
and with `delta=1/2-log_q(e(1+theta)/(1-theta))`.
At `q>75353p^2` (`q>=7e5` for `p=3`) the threshold is in fact satisfied
for `theta` up to near 1 (e.g. theta=0.9 gives RHS ~e²(19)²~2670),
so the fixed-`q` size of `q` is *not* the obstruction here.

### Attempted use
Expanding `Lambda(x)=-sum_{a|x}mu(a)deg a` in `T_F(k)` and writing
`x=a y` (with `a` coprime to `k` automatically) gives
    T_F(k) = -sum_a mu(a) deg a
      sum_{y in M_{<n-r}, y==a^{-1}F mod k} mu(F-a y).
If the inner sum ran over all monic `f in M_n` with `f==F mod a` (and
mod `k`), Sawin's AP theorem would apply directly.

### Where the imitation stops
- `mu(F-a y)` is `mu(f)` where `f=F-a y` is monic degree `n`, but
  `y` is restricted to **monic** polynomials of degree `<n-r`; as `y`
  ranges over such monic polynomials, `f` ranges over only a leading
  coefficient slice (density `1/(q-1)`) of the coset `f==F mod a`, not
  all monic `f` of degree `n` in the coset.  Dropping the monicity of `y`
  would make Sawin applicable but would add all scalar leading-coefficient
  classes `c!=1`, which are not the target sum.
- The outer divisor sum over `a` has `mu(a)deg a`; for `deg a>theta(n-r)`
  the variable range is short and the AP theorem does not apply uniformly;
  the resulting long-divisor tail is the same obstruction as before.
- A second modulus `k` is simultaneously present in the congruence
  `a y==F mod k`; Sawin's theorem is for a single squarefree progression,
  not a product of two congruences with a moving divisor `a`.

Thus only the inner full-coset single-mu part can be imitated; the monic
slice and long-divisor tail remain.

## 4. Variance-of-primes-in-AP methods

For fixed `k` of degree e, the all-class variance/Parseval identity gives
    sum_{a mod k} |sum_{x==a mod k} w(x)|^2
      = sum_{psi mod k} |w_hat(psi)|^2 / q^e
      = sum_x |w(x)|^2   (up to normalization).
Averaging over all residue classes therefore only recovers
`||w||^2 ~ q^n n`, and summing over `~q^e` moduli would give a diagonal
of size `~q^{n+e}`, far larger than the required `q^n`.

Our `S2` takes **one fixed class `a=F mod k`** per modulus and includes
the `mu(F-x)` sign.  Variance methods compute a diagonal main term after
averaging over all classes; they do not bound an individual twisted class
`sum_{x==F mod k}Lambda(x)mu(F-x)`.  Cauchy--Schwarz from the all-class
variance to one class loses a factor `sqrt(phi(k))`, i.e. `q^{e/2}`,
which is precisely the exponential loss we cannot afford.  Hence the
variance proof cannot be imitated for the fixed-class twisted sum.

## 5. Integer analogues (Aoki (36), KLM AC2)

The integer formulations have the same structure:
- diagonal terms are controlled by Bombieri--Vinogradov/large sieve;
- the off-diagonal is a growing-modulus prime-pair/`Lambda x mu`
  correlation, and the absolute value/square destroys divisor-switching
  signs;
- Lee P1 proves only the signed aggregate, P2 a no-go for termwise
  divisor-switching; Aoki (36) centering piece needs a quantitative
  backward-shift `C(N)` bound, which is also open.
There is no known integer proof to imitate; the same barrier appears with
`mu`/`Lambda` swapped and without the function-field cohomological tools.

## Conclusion

- Template 1 handles the unrestricted `mu(Q-h)` sum and the monic slice
  but not the coprime `mu(k(Q-h))` condition.
- Template 2 gives a genuine single-mu affine-box estimate but has
  `10^{O(d)}` constants, needs `(c,Q-rho)=1`, and lacks the `s=2`
  determinant structure.
- Template 3 applies to full single-function AP cosets, not to the monic
  slice/product/two-modulus sum.
- Template 4 is an all-class variance and loses `sqrt(phi(k))` to one
  fixed twisted class.
- Template 5 offers no proof in the integer case either.

No one of 1--5 yields a complete imitation; the missing input is exactly
the fixed-`q` coprime/monic `Lambda x mu` two-point estimate.

## Addendum: Fouvry--Shparlinski--Xi (full-text check)

Their Theorems 1.1/1.2 use `p -> infinity` with fixed degree `d` and
short coefficient boxes of side `p^gamma`, `gamma<1`; constants/saving
depend on `d`.  For the full-coefficient family `F_0` they cite Sawin
[Duke 2021], again in the large-field-size limit.  Thus their method
cannot be imitated uniformly for fixed `q` and `d ~ n/2 -> infinity`;
also it only estimates single `mu`, not `Lambda x mu` or S2.  Details in
LITERATURE_2026.md sec. 12.
