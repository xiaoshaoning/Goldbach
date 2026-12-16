# Invented tailored theorem: Uniform Affine-Box Square-root (UABS)

Motivated by the fundamental requirement of the trace/cohomology machinery
(a bound by `q^{D/2}` with a constant independent of the ambient polynomial
degree `d`), we isolate the following specific new theorem.

## Statement

Fix an odd prime power `q`.  Let `F` be monic of degree `n`, `k` monic
squarefree of degree `e<n` with `(k,F)=1`, write `F=a+kQ` with
`deg a<e`, `Q` monic degree `d=n-e`, and for `0<=D<d` put
    S_D(k) = sum_{h in M_D} Lambda(a+kh) mu(k(Q-h)),
where `M_D` is the set of monic degree-`D` polynomials (with the empty
slice interpreted via the `h`-variable; `a+kh` is monic degree `e+D`).

**UABS(q,C).**  There is a constant `C=C(q)>0`, independent of `n,F,k,e,D`
(and of `d`), such that for all data as above and all `0<=D<d`,
    |S_D(k)| <= C * q^{D/2}.

This is a **uniform square-root cancellation theorem for the constrained
affine-box Lambda x mu sum**, with exact `mu(k(Q-h))` (so the monic/coprime
conditions are built in).  It is stronger than Lemma BC (which only asks
`q^{D(1-c)}` with some `c>0`) and is a clean "uniform slice trace" target.

## Why this is the right invention for the machinery

- The existing Deligne/Betti estimate applied to the slice gives
  `|S_D(k)| <= Betti * q^{D/2}` with `Betti ~ d^D` growing in the ambient
  degree `d`.  UABS asserts that for this **fixed-high-coefficient affine
  slice** of the discriminant double cover, the effective trace is bounded
  by an `O(1)` multiple of `q^{D/2}` uniformly in `d` -- i.e. the
  `d^D` Betti constants do not reflect the actual Frobenius trace.
- It uses the exact object: `Lambda(a+kh) mu(k(Q-h))`, not a factored
  `mu(Q-h)` approximation; hence the coprime/monic obstruction of Lemma BC
  is part of the statement, not an afterthought.
- The exponent `D/2` is natural: `D` is the number of free coefficients
  and matches the square-root cancellation observed numerically.

## What UABS implies (rigorous deduction)

The slices `D=0,...,d-1` plus the `g=0` term (at most `n`) sum to `T_F(k)`:
    |W(k)| := |mu(k)T_F(k)| = |T_F(k)|
      <= n + C sum_{D=0}^{d-1} q^{D/2}
      <= n + C/(1-q^{-1/2}) q^{(d-1)/2}
      =: C_1 q^{d/2}
for all large `d` (absorbing the polynomial `n` into `C_1 q^{d/2}` since
`q>1` and `d->infinity`).  Therefore:
1. For any `1<=e<n` with `d=n-e`,
   `|W_F(k)| <= C_1 q^{d/2}` for every squarefree `k in M_e`.
2. Consequently the second moment satisfies
       S2(F,e) = sum_{k in K_e} |W_F(k)|^2
               <= q^e * C_1^2 q^d = C_1^2 q^n.
   This gives `S2(F,e) << q^{n+o(n)}` (indeed `O(q^n)`) directly, enough
   for Step 2 of Theorem dEH via Cauchy--Schwarz, with an exponential saving
   `q^{-d/2}` over `q^n` in the linear sum.
3. It also implies the pointwise Lemma BC bound with `c=1/2` (up to a
   constant), which is much stronger than the needed any `c>0`.

## Numerical support (`uabs_probe.py`)

Checking small cases (`p=3`, `n<=7`; `p=5`, `n<=6`; several monic `F`,
squarefree `k` and all slices `D<d`):
- `F_3`: `max |S_D(k)| / 3^{D/2} = 4.811`;
- `F_5`: `max |S_D| / 5^{D/2} = 4.000`.
So a constant of order `5` is consistent with all finite data; no
counterexample to UABS.  (Finite data cannot prove `C(q)` uniform in `d`.)

## Proof requirements / proposed architecture (step 1 corrected)

A proof of UABS would require a **uniform slice trace theorem** for the
discriminant double cover with high coefficients fixed.  The first
proposed step (full `Aff(F_q)` normalization) **fails** on exact checking:

- **Translation** `f(t)->f(t+c)`, `k(t)->k(t+c)` is an exact invariance of
  `S_D(k)`: both summands `x=a+kh` (degree `e+D`) and `y=k(Q-h)` (degree
  `n`) remain monic and sum to `F(t+c)`.  Probe: 20/20 translations equal
  (`uabs_symmetry_probe.py`).
- **Scaling** `f(t)->lambda^{-deg f} f(lambda t)` does **not** give an
  `Aff(F_q)` action on the whole decomposition: normalizing the lower-degree
  summand `x` to monic requires `lambda^{n-(e+D)}=lambda^{d-D}=1`; otherwise
  `F-x` and `k(Q-h)` are not scalar multiples and the slice is not
  preserved.  When `lambda^{d-D}=1`, scaling is an exact slice symmetry
  (4/4 cond-true tests passed; cond-false equalities were coincidental
  zeros/symmetries).  The subgroup is small (`gcd(d-D,q-1)`).
- **Reciprocal** `f*(t)=lambda? t^d f(1/t)/f(0)` preserves `mu` whenever
  `f(0)!=0` (17,804/17,804 tested, 0 mismatches; zero-constant cases
  skipped because the degree drops), but does not give a bijection on the
  slice `F-x` with varying constant term; zeros/degree drops break the
  fiber map.

Thus step 1 yields only **translation normalization** (one parameter),
not a reduction independent of `d`.  The remaining requirements are:
1. a replacement degree-independent reduction (possibly t-adic/reciprocal
   with careful handling of zero constants/degree drops);
2. a **uniform stationary-phase/vanishing-cycle estimate** on the slice
   with effective rank/conductor independent of `d`;
3. treatment of the exact `Lambda x mu` weight via the divisor expansion
   and a uniform two-form trace bound.

No proof of UABS is claimed; it remains a concrete machinery-aligned
target implying `S2<<q^n`/Theorem dEH Step 2.

## Further reduction attempt: reciprocal/t-adic split

Checking the zero-constant cases of reciprocity (all tested in
`uabs_symmetry_probe.py`) gives the exact valuation split for squarefree
`f`:
- `v_t(f)=0`: `f*(t)=t^d f(1/t)/f(0)` is monic degree `d` and
  `mu(f*)=mu(f)` (0 mismatches in 17,804 tests);
- `v_t(f)=1`: `f=t g` with `g` monic degree `d-1` and nonzero constant,
  `mu(f)=-mu(g)` (0 mismatches in 3,852 tests);
- `v_t(f)>=2`: `mu(f)=0` (0 failures in 1,145 tests).

For our slice `f=Q-h`, the `v_t(f)=0` part maps under reciprocity to
monic degree-`d` polynomials `g=f*` whose low coefficients `g_1,...,g_{d-D}`
are proportional to the fixed high coefficients of `f` (scaled by
`1/f(0)`), while the remainder `g_{d-D+1},...,g_{d-1}` and `g_0` vary.
This is a **homothetic low-coefficient family**, not a congruence/ball or
a lower-dimensional slice; the `v_t=1` part reduces to the same problem
with `d-1` and `mu(g)` (times `-`), and `v_t>=2` contributes zero.
Thus reciprocity gives an exact valuation decomposition and a clean
reduction of the `v_t=1` part, but no degree-independent slice symmetry;
the homothetic family still has dimension `D+1` in the low coefficients
and retains the same `d`-dependent trace problem.

The full Aff normalization remains unavailable; only translation (and the
small scaling subgroup when `lambda^{d-D}=1`) are exact.  UABS therefore
still needs a new uniform trace estimate on this homothetic/t-adic slice.

## Extended exhaustive/randomized UABS probe (`uabs_probe.py`)

Items 1--4 implemented in `uabs_probe.py` (run time ~7 s):

1. **Exhaustive all monic `F` and all squarefree `k`** (`F_3 n<=6`,
   `F_5 n<=4`, `F_7 n<=3`):
   - `F_3`: 1080 `F`, 6048 `(F,k)` pairs, 24408 slices;
     `max |S_D(k)|/3^{D/2}=6.111`, `max |W(k)|/3^{d/2}=5.004`,
     `max S2/q^n=8.346`, `max linear-sum/q^{(n+e)/2}=1.732`.
   - `F_5`: 750 `F`, 3000 pairs, 8500 slices; max slice `4.600`,
     max W `2.147`, max `S2/q^n=0.982`, max linear `0.894`.
   - `F_7`: 343 `F`, 2058 pairs, 4116 slices; max slice `2.268`,
     max W `1.000`, max `S2/q^n=0.315`, max linear `0.449`.
   No counterexample to UABS/UABS_poly; worst observed constant `6.111`.
2. **Randomized larger sampling** (`F_3 n=8,9`, `F_5 n=6,7`,
   `F_7 n=4,5`):
   - `F_3`: 400 slices, max slice `6.222`, max W `3.593`,
     max `S2/q^n=1.134`, max linear `0.514`.
   - `F_5`: 268 slices, max slice `4.800`, max W `2.791`,
     max `S2/q^n=0.615`, max linear `0.658`.
   - `F_7`: 117 slices, max slice `3.000`, max W `0.972`,
     max `S2/q^n=0.254`, max linear `0.355`.
3. **Weak inequality maxima**:
   - constant UABS `|S_D|<=C p^{D/2}`: `C<=6.22`;
   - polynomial allowance `D^1` or `D^2`: normalized max `3.464`;
   - `S2<=C q^n`: `C<=8.35` (exhaustive), `<=1.14` sampled larger;
   - linear-sum target `sum_k|W| <= C q^{(n+e)/2}`: `C<=1.732`.
   All finite data satisfy these with small constants; no growth trend
   visible up to tested sizes.
4. **Structural classification of worst cases** (`D/d` bins and `omega(k)`):
   - by `D/d`: max ratios `4.000, 5.774, 5.556, 6.222` for
     `[0,.25), [.25,.5), [.5,.75), [.75,1]`;
   - by `omega(k)`: `omega=1: 6.222`, `omega=2: 5.774`,
     `omega>=3: 3.578` (all large ratios occur for `k` with 1--2 prime
     factors in these tests; no special concentration beyond small size).
   The worst slice is `(p,n,e,D,d)=(3,9,1,6,8)` with `S_D=168`,
   ratio `6.222`; worst W in exhaustive data at `(p,n,e)=(3,6,1)`
   with `W=-78`, ratio `5.004`.

Conclusion: finite evidence supports the `O(1)`-constant UABS and even
the weak polynomial/S2/linear-sum forms with no counterexample, but of
course cannot prove uniformity in `d,L -> infinity`.

