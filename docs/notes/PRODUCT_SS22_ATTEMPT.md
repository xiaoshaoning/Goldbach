# Product Λ×μ slice via Sawin--Shusterman Theorem 4.5 (multi-μ linear forms)

Goal: bound UABS-delta for
    S_D(k)=sum_{h in M_D} Lambda(a+kh) mu(k(Q-h)),
with F=a+kQ, deg F=n, deg k=e, deg Q=d=n-e, 0<=D<d.

## 1. Expansion and linear forms

Expand
    S_D(k) = -sum_{c monic} mu(c) deg c * T(c),
    T(c) = sum_{h in M_D, c | a+kh} mu(k(Q-h)).
Only squarefree c coprime to k contribute (otherwise the congruence gives
no solutions or mu(c)=0).

For `c` monic degree `r<=D`, `gcd(k,c)=1`, write `h=h0+c g`, where
`h0 = -k^{-1} a mod c` (`deg h0<r`) and `g in M_{D-r}`.  Then
    k(Q-h) = k(Q-h0) - k c g = A + g M,
    A = k(Q-h0) (monic deg n),  M = -kc (monic deg e+r),
    variable degree d_v = D-r.

Sawin--Shusterman Ann. Math. 2022, Theorem 4.5 (`n_forms=1`, no coprime
assumption, only `a_i/M_i` distinct) gives, for fixed ε,δ,β>0 and
q > (p e_field / min{ε/(ε+2), εδ/(ε+δ)})^{2/(1-2β)},
    |T(c)| << q^{d_v(1-β/p)}
provided
    d_v >= ε (e+r),    d_v >= δ n,    n != d_v + (e+r) (=D+e<n).
The last identity holds since D<d=n-e.
Thus Theorem 4.5 bounds `T(c)` for `r <= R := min(D-δ n, (D-ε e)/(1+ε))`.

Summing the short-divisor part `r<=R` over c:
    |S_D^{short}| <= sum_{r<=R} q^r * n * q^{(D-r)(1-β/p)}
                  <= n q^{D(1-β/p)+R β/p},
which saves an exponential factor
    q^{(β/p)(D-R)},   D-R = min(δ n, (D+?)*... = ε(D+e)/(1+ε)).
This is a genuine power-saving bound for the short-divisor part of S_D(k).

## 2. Long-divisor tail via complementary divisor

For a long divisor `c` (`r>D`, or `r>R`), set `x=a+kh=d c` with
`d` monic degree `s=deg x - r = e+D-r` (so `0<=s<e+D`).  Then
`y=F-x=F-d c`, and the contribution is
    -deg c * sum_{d in M_s} sum_{c: dc==a mod k, dc monic} mu(c) mu(F-dc).
Write `c=c0+k g` with `deg c=e+D-s`, `g in M_{D-s}` (provided
`D>=s`).  Then `mu(c)mu(F-dc)` is a product of **two** linear mu-forms in
`g`:
    mu(c0+k g) mu((F-d c0) - d k g).
Theorem 4.5 with `n_forms=2` applies when
    D-s >= ε(s+e),   D-s >= δ n,
i.e. exactly for `s <= R` (same cutoff).  Summing over d degrees s<=R
gives the same power-saving estimate for the long-divisor tail with
complement degree `s<=R`.

## 3. Remaining middle range

What is not covered is the **middle range**
    r > R   and   s = e+D-r > R.
For both r,s>R we need `r+s=e+D > 2R`.
When R >= (e+D)/2, this is impossible.  This requires simultaneously
    D-δ n >= (e+D)/2  =>  D-e >= 2δ n,
    (D-ε e)/(1+ε) >= (e+D)/2 => D/e >= (1+3ε)/(1-ε).
For our dEH slices `e≈θ'n≈0.478n`, `D` can be as large as `d≈0.522n`,
so `D-e≈0.044n`, while q-condition forces `δ` above ~0.03 (at p=3,
e_field=13), giving `2δ n≈0.06n>0.044n`.  Thus for D near d the middle
range is nonempty (width ~O(n)), and no theorem currently controls it.
Trivial bounds on the middle range give only q^{D+o(n)}, losing the
exponential saving.

## 4. Status

- Short-divisor part and long-divisor-with-small-complement part of
  S_D(k) are bounded with power saving by SS22 Theorem 4.5, providing
  a concrete partial proof of UABS-delta for those ranges.
- The middle range where both a divisor `c` and its complementary divisor
  `d` have degree >R remains open.  It is the product/multi-μ analogue
  of the long-divisor tail; bounding it needs either:
  * a two-variable/multi-form version of SS22 Theorem 4.5 allowing
    variable degrees `D-r` and `D-s` that are small / below the
    `δ n` threshold, or
  * a divisor-switching/reciprocal transformation of the middle range
    that maps it to a sum of shorter AP/linear-form sums (our
    affine-fibration/order-complex machinery suggests this but does not
    yet provide the needed cancellation), or
  * a new joint (c,d) or (w,u) cancellation theorem.
No complete proof is claimed.

## Parameter/coverage scan (`ss_parameter_scan.py`)

For each E=3..24, we took the smallest odd prime p with p^{E-2}>75353
(so q=p^E satisfies the main threshold) and checked whether SS22 Theorem4.5
parameters can cover the worst boundary slice e/n=theta', D/n=1-theta'.
Coverage of the middle range requires
    delta <= 0.5-theta',   eps <= (1-2theta')/(1+2theta'),
while SS22 requires
    min{eps/(eps+2), eps delta/(eps+delta)}
        > E / sqrt(p^{E-2}).
Using the max allowed eps,delta gives achieved min =eps/(eps+2) at
theta'=0.478:
    eps_max=0.0225, delta_max=0.0220, achieved=0.01112.

Results at theta'=0.478:
- failures at E = 4,5,6,7,8,9,10,13,14,15
  (thresholds 0.0119--0.0322 > achieved 0.0111);
- passes at E=3 and E>=16 (and some E=11,12 for p=5);
- worst cases: E=9 (p=5, threshold 0.0322) and E=13 (p=3,
  threshold 0.0309).
At theta'=0.4737 (lowest allowed by Bagshaw's theta<0.5263):
9 failures; at 0.45: 2 failures (E=9,13); at 0.46: 4 failures.
Thus no choice of eps,delta within SS22 Theorem4.5 can make the middle
range empty for all admissible (p,E) under q>75353p²; the parameter
shortfall is genuinely too large, not a minor optimization issue.
Coverage of the middle range therefore requires either sharper constants
in the multi-mu linear-forms theorem, a theorem allowing deg(a_i)>deg(g)
at smaller variable-degree thresholds, or a separate argument for the
middle divisor/complement range.

