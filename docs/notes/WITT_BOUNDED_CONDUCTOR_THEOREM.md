# T2 for bounded conductor (L <= L0): a proved restricted theorem

Target T2 asked for a uniform growing-conductor bound on the Witt-character
scalar-line function
\[
 B_L(R)=\sum_{s\in H}a_d(sR)
 =\frac1{|U_L|}\sum_{\Lambda\in U_L^\vee}
   \overline{\Lambda(R)}\,c_d(\Lambda),
 \qquad c_d(\Lambda)=[z^d]\frac1{L(z,\Lambda)}.
\]
Here `U_L=1+t F_q[t]/t^L` has order q^{L-1}.  The uniform-in-L statement
(T2) is open for L->infty; however the following restricted theorem is
provable from the function-field Weil/Riemann hypothesis for Dirichlet
characters.

## Theorem (T2 for bounded conductor)

Fix an odd prime power `q=p^E` and a fixed integer `L0`.  There exist
constants `C(q,L0)>0` and `C` (depending only on `L0`) such that for all
`1 <= L <= L0`, all `d`, and all `R in U_L`,
\[
  |B_L(R)| \le C(q,L0)\,d^C\,q^{(d-L)/2}.
\]
In particular, for `L <= p` one can take `C = p-1` (or `p` safely) and
absorb the finite `L`-dependent constants into `C(q,p)`.

## Proof

Let `chi` be a character of `G_L=(F_q[t]/t^L)^x` trivial on
`H=F_q^x`, i.e. a character of `U_L`.

1. **Principal character.**  For the trivial character, the Dirichlet
   series is
   \[
     L(z,1)=\sum_{(f,t)=1}z^{\deg f}=\frac{1-z}{1-qz},
   \]
   so for `d>=1`
   \[
     c_d(1)=[z^d]\frac{1-qz}{1-z}=1-q,
   \]
   hence `|c_d(1)|<=q`.

2. **Nonprincipal characters.**  For a nonzero character `chi` of `U_L`,
   its primitive conductor is `t^s` with `1<=s<=L` and the Dirichlet
   L-function is a polynomial
   \[
     L(z,\chi)=\prod_{i=1}^{M_\chi}(1-\alpha_i z),
     \qquad M_\chi\le L,
   \]
   whose reciprocal roots satisfy `|\alpha_i|\le q^{1/2}` by the
   function-field Riemann hypothesis for Dirichlet L-functions
   (Weil/Deligne purity).  Then `c_d(\chi)` is the complete homogeneous
   symmetric polynomial `h_d(\alpha_1,\dots,\alpha_{M_\chi})`, so
   \[
     |c_d(\chi)|
     \le \binom{d+M_\chi-1}{M_\chi-1}q^{d/2}
     \le (d+1)^{M_\chi-1}q^{d/2}
     \le (d+1)^{L-1}q^{d/2}.
   \]
   (The inequality counts weak compositions of `d` into `M_\chi`
   nonnegative parts.)

3. **Fourier inversion.**  Using
   \[
     B_L(R)=\frac1{|U_L|}\sum_{\Lambda\in U_L^\vee}
       \overline{\Lambda(R)}\,c_d(\Lambda)
   \]
   and `|U_L|=q^{L-1}`, the triangle bound gives
   \[
     |B_L(R)|
     \le (d+1)^{L-1}q^{d/2}+\frac{q}{q^{L-1}}.
   \]
   For fixed `q` and `L<=L0`, multiply and divide by
   `q^{(d-L)/2}`:
   \[
     q^{d/2}=q^{L/2}q^{(d-L)/2},
     \qquad
     (d+1)^{L-1}\le (d+1)^{L0-1}.
   \]
   The finite maximum `q^{L/2}` over `L<=L0`, the principal term, and
   `(d+1)^{L0-1}` are absorbed into `C(q,L0)d^{L0-1}`.  This proves the
   theorem.  For `L<=p` (where `p` is fixed since `q=p^E` is fixed),
   `L0=p` gives `C=p-1` (or `p`) and a single constant `C(q,p)`.

## Consequences and limits

- **This proves T2 uniformly in `d` for every bounded conductor range
  `L<=L0`**, in particular for the truncated-logarithm regime `L<=p`.
- It does **not** prove T2 for growing `L` (the necessary regime
  `L=d-D+1 ~ d/2 -> infinity`).  The constants `q^{L/2}` and
  `(d+1)^{L-1}` are exactly what becomes fatal when `L` grows with `d`.
- The finite conductor-stratification probe (`ff_witt_conductor_probe.py`)
  shows top conductor dominates for `L>=3`, so one cannot reduce growing
  `L` to this bounded-conductor theorem by truncating the conductor tower.
  The remaining open problem for this Fourier/L-function route is
  uniformity in `L->infty` (other methods not using individual Weil bounds
  are not ruled out).
- The proof makes transparent that the obstruction to the triangle-bound
  Fourier route is not the absence of a Weil bound for individual Witt
  characters, but the exponential/polynomial-in-`L` prefactor from the
  growing L-polynomial degree and number of characters.  This is an
  obstruction to this route, not a no-go theorem for all conceivable
  uniform methods.


## Complement: growing conductor with bounded slice dimension D

The bounded-conductor theorem fixes `L`.  There is a complementary partial
theorem for **growing `L`** when the slice dimension `D` is fixed, in the
T2 regime `L=d-D+1`.

For `D<=D0` fixed, write the free parameters of the reciprocal slice as
the scalar `s in F_q^x` and the `D-1` free high coefficients of `g`
(degrees `L,...,d-1`), i.e. `D` variables over `F_q`.  For `v_t(f)=0`,
`mu(g)=chi_2(Disc(g))`; the polynomial `Disc(g)` in these `D` variables has
degree `O(d)` (at most `2d-2`), and for fixed `D` the standard
Weil/Deligne bound for fixed-dimensional polynomial character sums gives
\[
  |B_L(R)| \le C(q,D_0)\, d^{O(D_0)}\,
                  q^{D/2}
  = C(q,D_0)\, d^{O(D_0)}\,
     q^{1/2} q^{(D-1)/2}.
\]
Since `q` and `D0` are fixed and `(d-L)/2=(D-1)/2`, absorbing `q^{1/2}`
into `C(q,D0)` yields
\[
  |B_L(R)| \le C(q,D_0)\, d^{C},\qquad C=O(D_0),
\]
against target `q^{(d-L)/2}`.  Thus **T2 holds for growing `L=d-D+1` when
the free dimension `D` is bounded**.  The proof applies the standard
Weil/Deligne bound to a fixed number of variables; the singular locus of
the discriminant is handled by the same induction on discriminant strata
used in the function-field trace bounds (constants depend on `q,D0`).

This is complementary to the fixed-`L` theorem:
- fixed `L` (arbitrary `D`) is proved;
- fixed `D` (arbitrary `L`) is proved;
- the open bulk is **both `L` and `D` growing**, especially `D~d/2`
  (`L~d/2`), where `d^{O(D)}` is no longer a fixed polynomial exponent.

The same argument (with the discriminant character sum) proves the
unweighted T1/UABS bound in the bounded-`D` regime; the coprime condition
requires additional sieve/character bookkeeping in `k`.
