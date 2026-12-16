# Attempt at a uniform trace estimate on the homothetic / t-adic UABS slice

Setup (after reciprocal transform, squarefree `v_t(f)=0` case): for
`f=Q-h` with `f(0)!=0`, put `g=f*(t)=t^d f(1/t)/f(0)`.  Then `g` is monic
degree d, `mu(g)=mu(f)`, and its low coefficients satisfy
    g_0 = s,  g_k = s * c_{d-k}  (1 <= k <= d-D),
where `s=1/f(0) in F_q^x`, the `c_{d-k}` are the fixed high coefficients
of `f`, and the coefficients `g_{d-D+1},...,g_{d-1}` are free (D-1
independent variables).  Thus the reciprocal slice is a congruence
condition modulo `t^L` (`L=d-D+1`) with residue vector on a line through
0, with `D-1` top coefficients and the scalar `s` free.

Tried routes:

1. **Characters modulo `t^L`.**
   Orthogonality over `(F_q[t]/t^L)^x` expresses the congruence-class sum as
   an average over ~q^{L-1}(q-1) Dirichlet characters chi mod t^L of
   logarithmic-derivative/L-function coefficients.  The conductor L grows
   like d/2, and the character group size is exponential in L; no uniform
   large sieve / moment bound for `Lambda x mu` over wildly ramified t^L
   characters is known.  Parseval/trivial averaging loses q^{L} and gives
   no saving over q^D.

2. **Local Euler factor at t.**
   Since `g(0)!=0`, g is a unit at t; the t-adic congruence controls low
   coefficients but not the factorization away from t.  The local factor
   `1 - 1/|t|` only handles divisibility by t (the v_t split already
   verified: v_t=0/1 contribute, v_t>=2 gives mu=0); it cannot control the
   global Möbius/Λ correlation in the remaining D variables.

3. **t-adic stationary phase / Hensel lifting.**
   Discriminant nonvanishing is an open condition; t-adic lifting of roots
   can describe solutions of Disc=0 modulo t^k, but the quadratic-character
   sum `chi(Disc)` has no critical-point/Hensel cancellation across the
   free top coefficients; the discriminant degree in those coefficients
   remains ~2d and Deligne/Weil gives the same Betti/degree obstruction
   (for fixed q, d→∞).

4. **Reciprocal degree descent.**
   - `v_t(g)=0` case returns the homothetic t-adic slice above.
   - `v_t=1` case `g=t g_1` reduces `mu(g)=-mu(g_1)` with degree d-1 and
     the same shape; iterating only handles the (finite) v_t=1 stratum,
     not the main v_t=0 slice.
   - `v_t>=2` contributes 0.
   No induction reduces the dimension D or the ambient degree d in the
   main stratum.

5. **Dualize the homothetic line parameter s.**
   For fixed free top coefficients, `g_s(t)=C(t)+s A(t)` is affine in `s`;
   Disc(g_s) has degree <=2d-2 in s, so Weil gives `O(d sqrt q)` after
   summing over s.  Summing this over the q^{D-1} free top coefficients
   gives `O(d sqrt(q) q^{D-1})`, which is larger than q^{D/2} for D>2;
   applying Weil recursively in each coefficient returns the usual
   `(2d)^D q^{D/2}`.  No uniformity improvement from the line structure.

Conclusion: the t-adic/homothetic reformulation is exact but does not yet
supply the uniform trace bound; it reduces UABS to a t-adic character/L-
function or uniform slice-cohomology theorem that is presently unavailable.
UABS remains a clean open target.

## Detailed check of Sawin (arXiv:1805.04330) as a template

Sawin's Theorems 1.1--1.3 concern characters
    Lambda : W_{d,q} = (F_q[t]/t^{d+1})^x / F_q^x -> C^x
with a **fixed natural number d>=4** (conductor exponent l=d+1) and take
the limit **q -> infinity**.  The main result is equidistribution of the
Frobenius spectra of L-functions `L(pi_i ⊗ Lambda, s)` (or `H_c^1` traces)
over a subset `S_q` of size `(1-O(1/q)) q^d` of characters, in the
q->infty limit; it includes independence for different Galois
representations.  It generalizes Katz and the squarefree-conductor
result of Hall--Keating--Roditty-Gershon.

Attempted adaptation to our t-adic slice:
- Our conductor exponent `L=d_conc-D+1` grows with `n` at **fixed q**;
  Sawin's theorem is for fixed `d` and `q->infty`.  No error term uniform
  in `d` is provided (the `O(1/q)` equidistribution error and sets of
  characters are not uniform as d grows).
- The theorem is distributional over the whole character group
  `W_{d,q}`; our sum fixes a one-dimensional line of residues mod t^L
  (scalar s) and a slice of top coefficients.  Passing from an average
  over all `q^d` characters to a single line/residue needs bounds for
  all characters or Fourier inversion with a `q^d` loss; no such uniform
  bound follows.
- The L-functions are twists of an automorphic/Galois representation of
  fixed rank; our sequence `Lambda(x)mu(F-x)` is not the coefficient
  sequence of a fixed automorphic representation or a normalized
  L-function.  Expanding Λ/mu into characters mod t^L would require a
  product/two-point version of the equidistribution theorem with moving
  conductor, not present.
- The proof uses monodromy of middle-extension sheaves for Witt-vector
  characters and Deligne's Weil II; it gives equidistribution in q, not a
  deterministic square-root cancellation for a fixed q and growing
  degree.

What is imitable: the sheaf-theoretic treatment of t-adic characters
(`W_{d,q}`) and monodromy calculations for fixed conductor d, in the
large-q regime.  It does not give the fixed-q, growing-conductor UABS
estimate.

## Imitating only the necessary core of Sawin 2018: t-adic character expansion

Sawin 2018 proves equidistribution of the Frobenius roots of
`L(s, pi ⊗ Lambda)` as `Lambda` runs over characters of
`W_{d,q}=(F_q[t]/t^{d+1})^x/F_q^x` in the `q -> infinity` limit with
fixed `d`; the necessary core is the construction/monodromy of the
twisted L-functions and the character average over the Witt-vector
character group.  Trying to import just this core to our slice gives:

By orthogonality on `(F_q[t]/t^L)^x` (with `L=d_conc-D+1`, `d_conc=d`
the degree of `f=Q-h`),
    sum_{g in M_d, g == a mod t^L} mu(g)
      = 1/phi(t^L) sum_{Lambda mod t^L} conj(Lambda(a))
          sum_{g in M_d} mu(g) Lambda(g).
For each character `Lambda`,
    sum_{g in M_d} mu(g) Lambda(g)
      = [z^d] 1/L(z, Lambda),
where `L(z,Lambda)` is the Dirichlet L-function of `Lambda`.
- For the principal character, `L(z,1)=(1-z)/(1-qz)`, so
  `[z^d]1/L = -(q-1)` for d>=1; its contribution is `O(q)/phi(t^L)`,
  tiny when `L` is large.
- For nonprincipal primitive `Lambda` mod `t^L`, `L(z,Lambda)` is a
  polynomial of degree `M~L` whose roots `alpha_i` satisfy
  `|alpha_i|=sqrt(q)` by the function-field Riemann hypothesis.  If
  `L(z,Lambda)=prod_{i=1}^M (1-alpha_i z)`, then
    |[z^d]1/L| = |h_d(alpha_1,...,alpha_M)|
      <= binom(d+M-1, M-1) q^{d/2}.
  With `M~L~d_conc-D` and `d~d_conc`, the binomial factor is
  `exp(O(M)) = exp(O(d))`, so this is far larger than the target
  `q^{D/2}`; summing over `phi(t^L)~q^L` characters with the
  orthogonality factor `q^{-L}` still leaves an exponential-in-d loss.
- What is missing is precisely a **uniform average/cancellation over
  primitive Witt-vector characters with growing conductor `L`** at fixed
  `q`.  Sawin's equidistribution theorem for fixed conductor exponent and
  `q -> infinity` does not give this; the error `O(1/q)` and set sizes
  are not uniform in growing `L`, and it controls the distribution of
  the `alpha_i` spectra rather than the sum of reciprocal-coefficient
  traces over all `Lambda` in a fixed residue line.
- Sawin's monodromy/Deligne sheaf construction is the right model for
  each fixed-`L` character, but applying it uniformly over `L` requires
  uniform monodromy/conductors of the `L`-functions of all characters
  mod `t^L` (a high-rank vertical Sato--Tate/large-sieve theorem with
  moving conductor), which is not available.

This isolates the precise missing input: a fixed-`q` uniform
character-average theorem for `[z^d]1/L(z,Lambda)` over characters mod
`t^L` (or equivalently a uniform trace bound on the t-adic slice).

### Finite Plancherel probe (`tadic_character_probe.py`)

By Plancherel,
    (1/|G|) sum_Lambda |c_d(Lambda)|^2 = sum_{r in G} |a_d(r)|^2,
where `a_d(r)=sum_{g in M_d, g==r mod t^L} mu(g)`.  Testing `p=3`
(`L=2..4`, `d<=6`) and `p=5` (`L=2,3`, `d<=5`):
- `max_r |a_d(r)| / p^{(d-L)/2}` is `0.96--2.60` (order-one square-root
  scale) in all tested cases;
- the RMS character coefficient
  `sqrt((1/|G|) sum_Lambda |c_d(Lambda)|^2) = sqrt(sum_r |a_d(r)|^2)`
  grows much more slowly than the per-character binomial bound
  `binom(d+L-1,L-1)p^{d/2}` (e.g. `p=3,L=4,d=6`: RMS `2.52` vs binomial
  bound `2268`);
- `a_d(r)` is nonzero on all tested residues, consistent with no sparse
  vanishing structure.

Finite evidence is consistent with square-root cancellation in the
character average and supports the missing fixed-`q` uniform average
theorem; it cannot prove uniformity in `L,d` or identify a new proof
mechanism.

### Extended L-infinity / distribution probe

Extended `tadic_character_probe.py` to measure the pointwise residue ratio
`max_r |a_d(r)| / p^{(d-L)/2}`, quantiles and support, for `p=3, L=2..5,
d<=8`; `p=5, L=2,3, d<=6`; `p=7, L=2, d<=5`, and the distribution of UABS
slice ratios `|S_D(k)|/p^{D/2}`.

L-infinity results:
- Global max `max_r |a_d(r)|/p^{(d-L)/2}` over tested cases:
  `3.079` at `(p,L,d)=(3,5,8)`; all cases range `0.898--3.079`.
- 95% quantile ratio ranges roughly `0.90--2.33`; median `0.27--0.89`
  (absolute, before scale); normalized values remain order one.
- The fraction of nonzero residues `a_d(r)` rises toward `~96-100%` for
  larger `d` relative to `L` (e.g. `p=3,L=5,d=8`: `96.3%`), showing no
  sparse Fourier support.
- The per-character binomial bound remains enormous relative to these
  values (earlier table: RMS `2.52` vs `2268` at `p=3,L=4,d=6`).

UABS slice distribution (`uabs_distribution` in the same script):
- `p=3`, `n<=7`: `211` slice samples, `max |S_D(k)|/3^{D/2}=3.849`,
  `q95=2.667`, `q50=1.000`.
- `p=5`, `n<=6`: `155` slice samples, `max=4.400`, `q95=2.683`,
  `q50=1.000`.

Thus the finite pointwise/L-infinity data remain consistent with an
`O(1)` constant in UABS/the t-adic residue bound (max so far `<=4.4`),
with no growth trend beyond small constant factors at these sizes; finite
data cannot establish uniformity as `d,L -> infinity`.  The median ratios
near `1` and high support fraction are consistent with random/square-root
cancellation, not a sparse low-rank mechanism.

## Transform attempt: scalar-line reduction to the principal-unit group

Let `G=(F_q[t]/t^L)^x`, `H=F_q^x subset G` the scalar units, and
`U=1+t F_q[t]/t^L`, so `G=H x U`.  In the reciprocal slice
`g=f*` has `g_0=s` and `g_1,...,g_{d-D}=s*c_{d-k}`; hence its residue
mod `t^L` is `s R(t)` where `R(t)` is the fixed unit with constant term 1
and `s in H`.  Thus the `v_t=0` part of the affine-box `mu` sum is
    sum_{s in H} a_d(sR).
By character orthogonality over `H`,
    sum_{s in H} a_d(sR)
      = (1/|G|) sum_{Lambda in G^, Lambda|_H=1}
            conj(Lambda(R)) c_d(Lambda) * |H|,
so only characters **trivial on scalar units** contribute; they are
exactly the characters of the principal-unit group `U` of order
`q^{L-1}`.  Equivalently, if
    B(R') = sum_{s in H} a_d(s R')   (R' in U),
then
    sum_{s in H} a_d(sR) = B(R)
and the Fourier coefficients of `B` on `U` are `c_d(Lambda)` restricted
to `Lambda in U^`.

This removes the `F_q^x` factor (a harmless `q-1`) from the problem, but:
- `|U|=q^{L-1}` is still exponential in `L`, and `U` remains a p-group
  of depth `L-1` (characters are wildly ramified Witt-vector characters);
- Plancherel on `U` still gives only the L2 norm of `B`:
      (1/|U|) sum_{Lambda in U^} |c_d(Lambda)|^2
        = (1/|U|) sum_{R' in U} |B(R')|^2,
  not a bound at one fixed `R`;
- obtaining `B(R)` requires a phased average over the p-group `U^`,
  which is the same L-infinity problem as before (with `W` replaced by
  the smaller principal-unit group `U`).

Other transforms:
- **Additive Fourier transform on `F_q[t]/t^L`:** replaces multiplicative
  characters of `U` by additive characters/linear phases on coefficients
  of `g`; the twisted sum `sum_g mu(g) psi(g)` has no Euler product (mu is
  multiplicative, additive twists destroy it), so this is worse than the
  Dirichlet-character expansion.
- **Conductor tower recursion:** characters of `U` factor by conductor
  `s=deg conductor<=L`; summing over exact-conductor characters splits into
  layers `s=1,...,L`, each needing the same phased L-infinity bound with
  error uniform in `s`; no new cancellation at any layer.
- **Invariant quotient by translation/scaling:** only translations act
  (scaling only subgroup `lambda^{d-D}=1`); no reduction of the depth `L`
  or of the p-group character average.

Thus scalar-line reduction is an exact simplification (`G -> U`, removes
`q-1`), but it leaves the same growing-conductor phased L-infinity problem
for a p-group.

