# KLM pair correlation: pointwise-in-q is stronger than needed

Source: N. Kandhil, A. Languasco, P. Moree, "Pair correlation of zeros of
Dirichlet L-functions: a possible path towards the conjectures of Chowla,
Elliott--Halberstam and Montgomery", Math. Ann. 394 (2026), Paper No. 43;
arXiv:2411.19762v2, copy in `refs/klm/klm_2411_19762.pdf` (text:
`refs/klm/klm_2411_19762.txt`).  Page/equation numbers below are the paper's.

Question: the Z-programme needs `EH_Lambda(theta)` for some `theta > 1/2`
(all moduli, power saving).  KLM derive this from GRH + Conjecture 2, but
Conjecture 2 is stated *pointwise* in `q`.  Is pointwise uniformity needed,
or does an averaged-over-moduli pair correlation already suffice?

**Answer: an averaged-over-moduli form suffices.**  The proof of Corollary 5
goes through after summing over `q`, with no loss in the main exponent; the
pointwise bound of Conjecture 2 enters only through sums of square roots of
`F_q`, where Cauchy--Schwarz against the natural `q`-weights gives the same
order.  We record the precise averaged hypothesis (AC2) and the implication.
(AC2 itself is still open; the point is that it is the correct weakened target.)

## 1. What KLM state

Definitions (p. 4-6): for `(a,q)=1`, `F_q(x,T) = F_q(x,T;a)` and
`F_q^+(x,T)` are the (nonnegative) pair-correlation functionals built from
zeros `rho = 1/2 + i gamma` of characters mod `q` with `|gamma| <= T`
(resp. `0 < gamma <= T`), with the weight `(a)` in the character sum; see
(5), (7), (9).

- **Conjecture 2 (p. 7).**  For fixed `eps > 0`, under GRH, as `x -> infinity`,
      F_q(x,T) << phi(q) T x^eps,   F_q^+(x,T) << phi(q) T x^eps,
  uniformly in `a` coprime to `q`, for `1 <= q <= x^{1-eps}` and
  `x^eps <= T < x`.

- **Theorem 4 (p. 9).**  GRH + Conjecture 2 imply, uniformly for
  `1 <= q <= x^{1-eps}` and `(a,q)=1`,
      psi(x;q,a) - x/phi(q) << sqrt(x/q) x^eps.            (21)

- **Corollary 5 (p. 9).**  GRH + Conjecture 2 imply
      sum_{q <= x^{1-4eps}} max_{(a,q)=1} |psi(x;q,a) - x/phi(q)| << x^{1-eps}.

- **Remark 2 (p. 10).**  Replacing `phi(q) T x^eps` by `phi(q) g(q) T x^eps`
  with `1 <= g(q) <= phi(q)` gives
  `psi - x/phi(q) << sqrt(x g(q)/q) x^eps` and, for `g(q)=phi(q)^alpha`,
  the same sum over `q <= x^{1/(1+alpha)-4eps}` is `<< x^{1-eps}`.

This is the input we use: Corollary 5 gives `EH_Lambda(theta)` for every
`theta < 1` (take `theta = 1 - 4 eps`, saving `x^{1-eps}`), and the
Huang--Li/Cantarini transfer needs only some `theta > 1/2`.

## 2. Where pointwise `q` is actually used

The proof of Theorem 4 has two ingredients:

1. For fixed `q`, Lemma 9 bounds the increment between the dyadic scales
   `2y = x/2^j` and `y = x/2^{j+1}` (with `U = x^eps`):
       |I(2y,q,T) - I(y,q,T)| << sqrt(y/q) x^eps,          (p. 25-26)
   where `y^{1/2}` factors out and the remaining `q`-dependence comes from
   `F_q^+(2y,t)` (high-lying zeros, via Lemma 6) and `F_q(y,U)` (low-lying
   zeros, via Lemma 7 and Cauchy--Schwarz), in each case multiplied by
   `1/phi(q)`.

2. Summing Lemma 9 over `j = 0,...,J` (where `(x/2^J)^{1-eps} >= q`) gives
   `sqrt(x/q) x^eps`; then Corollary 5 sums this over `q <= x^{1-4eps}`:
       sum_q sqrt(x/q) x^eps ~ sqrt(x) x^eps sqrt(Q) = x^{1-eps}.
   (The remaining range `q <= x^eps`, resp. the last dyadic term, is handled
   by GRH/Brun--Titchmarsh and contributes `x^{1-eps}` as well.)

Pointwise-in-`q` control of `F_q` is therefore only a means to bound

    sum_{q <= Q} (1/phi(q)) * sqrt( sup_{T' <= T} max_a F_q^{(+)}(2y,T';a) ).

## 3. Averaged Conjecture 2 (AC2)

For fixed `eps > 0`, uniformly for `1 <= Q <= x^{1-eps}`, `x^eps <= T < x`:

    (AC2)   sum_{q <= Q} max_{(a,q)=1} sup_{T' <= T} F_q^{(+)}(x,T';a)
                << Q^2 T x^eps .

Equivalently (since `phi(q) ~ q` up to `log log q`; summing (AC2) over
dyadic `Q`-blocks gives `sum_{q<=Q} M_q/q << Q T x^eps`), one has
`sum_{q<=Q} max_a F_q^{(+)}/phi(q) << Q T x^eps` up to `log log` factors.
The `sup_{T'}` is included because KLM's Lemma 6 takes a maximum over
`U <= t <= T`; the pointwise Conjecture 2 also implies this `sup` version
immediately.

This is the natural averaged form of Conjecture 2: pointwise
`F_q <= phi(q) T x^eps` summed over `q <= Q` gives
`sum_{q<=Q} phi(q) T x^eps ~ Q^2 T x^eps`.

## 4. Why AC2 suffices (proof sketch)

Everything is as in KLM Section 4 except that we sum over `q` before applying
the pair-correlation bound.

**(a) Summed high-lying zeros.**  In page 25's estimate replace
`max_{U<=t<=T} F_q^+(2y,t)^{1/2}` by the same with `max_a sup_t`.  For
`q <= Q_j` write `S_q(T) = max_a sup_{t<=T} F_q^+(2y,t;a)`.  By
Cauchy--Schwarz,
    sum_{q<=Q_j} sqrt(S_q(T))/phi(q)
      <= ( sum_{q<=Q_j} S_q(T)/q )^{1/2}
         ( sum_{q<=Q_j} q/phi(q)^2 )^{1/2}.
The second factor is `O((log Q_j)^{1/2} log log Q_j)` because
`q/phi(q)^2 << (log log q)^2/q`.  By (AC2) and dyadic summation,
    sum_{q<=Q} S_q(T)/q << Q T x^{O(eps)}.
Hence
    sum_{q<=Q_j} sqrt(S_q(T))/phi(q)
      << Q_j^{1/2} T^{1/2} x^{O(eps)},
exactly the order obtained by summing the pointwise bound
`sqrt(phi(q) T x^eps)/phi(q) = sqrt(T x^eps/phi(q))` over `q <= Q_j`
(since `sum_{q<=Q_j} phi(q)^{-1/2} ~ Q_j^{1/2} (log log Q_j)^{1/2}`).
KLM's partial-summation steps (page 25 and (70)-(71), with
`y^{1/2}` and `U=x^eps`) then give the summed high-lying bound
    sum_{q<=Q_j} (1/phi(q)) * [high-lying zero sum]  <<  sqrt(y Q_j) x^{O(eps)}
(the logs `log Q_j` and `log(T/U)` are absorbed into `x^{O(eps)}`).

**(b) Summed low-lying zeros.**  In (72) replace `(y F_q(y,U))^{1/2}` by
`y^{1/2} sqrt(S_q(U))` with `U=x^eps`.  The same Cauchy--Schwarz gives
    y^{1/2} sum_{q<=Q_j} sqrt(S_q(U))/phi(q)
      << y^{1/2} Q_j^{1/2} U^{1/2} x^{O(eps)}
       = sqrt(y Q_j) x^{O(eps)},
again matching the pointwise sum.

**(c) Dyadic summation.**  Lemma 9's summed increment for `q <= Q_j` is
therefore `<< sqrt(y Q_j) x^{O(eps)}`.  Summing over the dyadic scales `y`
(equivalently over `j`) and over `q <= Q` with `Q = x^{1-4eps}` reproduces
    sum_{q<=Q} sum_{j=0}^{J(q)} sqrt(x/(2^j q)) x^{O(eps)}
      << sqrt(x) Q^{1/2} x^{O(eps)}
      = x^{1-eps+O(eps)}          for Q = x^{1-4eps},
which is Corollary 5 (shrink the fixed `eps` to absorb the `O(eps)` logs and
choose `theta = 1 - 4 eps' > 1/2`).  Since we only need *some* `theta > 1/2`,
this loses nothing.

Caveat on ranges: in (a)-(b) `Q_j <= (x/2^j)^{1-eps} <= x^{1-eps}`, and the
`T`-arguments are `>= 2y` (high) resp. `U = x^eps` (low), so (AC2) in the
stated range is enough; `x^{O(eps)}` factors arise from KLM's `x^eps` and
from absorbing `log Q`, `log(T/U)` and `q/phi(q)`; all are harmless since
Corollary 5 leaves `4 eps` of room in the modulus range.

## 5. Status and next step

- AC2 is a weaker hypothesis than Conjecture 2; it is **still open**.
- arXiv search (2026-12-15, `export.arxiv.org` API) found no averaged-over-moduli
  pair-correlation theorem covering the short range `x^eps <= T < x`:
  - V. Chandee, Y. Lee, S.-C. Liu, M. Radziwill,
    "Simple zeros of primitive Dirichlet L-functions and the asymptotic large
    sieve", arXiv:1211.6725 (2013): under GRH, 91% of zeros of primitive
    Dirichlet L-functions are simple, and computes a q-analogue of the pair
    correlation `F(alpha)` averaged over all primitive Dirichlet L-functions
    for `|alpha| < 2`.  This is Fourier-side and averaged in the characters,
    not the uniform-in-`x` distribution bound AC2.
  - E. Quesada-Herrera, "On the q-analogue of the pair correlation conjecture
    via Fourier optimization", arXiv:2108.10238: upper and lower bounds for the
    average of `F(alpha)` over a bounded interval; again Fourier-side, not AC2.
  - S. A. C. Baluyot, D. A. Goldston, A. I. Suriajaya, C. L. Turnage-Butterbaugh,
    arXiv:2306.04799 and 2501.14545: unconditional Montgomery-type pair
    correlation and simple zeros for the Riemann zeta function (not Dirichlet
    averaged over moduli).
  - N. Kandhil, A. Languasco, P. Moree, arXiv:2607.14515 (2026): pair-correlation
    approach to the least prime in AP and least quadratic non-residue, still
    under *specific* pair-correlation hypotheses (no averaged theorem).
- What AC2 changes: the target for `EH_Lambda` no longer requires
  pointwise-in-`q` uniformity, which is the part the existing proof makes
  least accessible.  It is the exact averaged pair-correlation input consumed
  by the KLM argument.
- Next: even a subrange `T >= x^delta` of the short range in AC2 would be new;
  note Lemma 9 uses `U = x^eps` in the low-lying piece (72), so the bottom
  `T = x^eps` cannot simply be dropped -- a partial-range theorem would need a
  different treatment of the low-lying zeros.  What the current GRH bounds do
  give is quantified in §6 (in particular the modest `q`-cap extension §6.1).

## 6. What GRH currently gives for AC2

The pointwise GRH bounds available in KLM are:

- Theorem 2 (p. 7): `F_q(x,T), F_q^+(x,T) << phi(q) T log x` uniformly for
  `1 <= q <= x^{1-eps}` and `x <= T <= exp(sqrt(x))`.
- Theorem 3 (p. 8): `F_q(x,T) << phi(q) T log x` uniformly for
  `1 <= q <= sqrt(x)/log^{2+eps} x` and `x/phi(q) <= T <= exp(x^{3/4})`;
  Yildirim's Theorem 1 (p. 5) gives the same order for `F_q^+` for
  `q <= sqrt(x)/log^3 x` and `(x/q) log x <= T <= exp(x^{1/4})`.
- Trivial estimate (8) (p. 4): `F_q(x,T) << T (phi(q) log(qT))^2`, for all
  `q, x, T` (and the same form for `F_q^+`).

In the AC2 range `T < x`, Theorem 2 is not available.  Theorems 1/3 cover
`q <= sqrt(x)` only, and require `T >= x/phi(q)` (or `T >= (x/q) log x` for
`F_q^+`).  The `log x` factor can be absorbed into `x^{eps'}` by shrinking
`eps`, and the `q`-cap can be relaxed slightly for the upper bound (see
§6.1); the lower bound on `T` cannot be removed by these estimates.

**Quantified gap.**  Fix small `eps > 0` and let `x^eps <= T < x^{1-eps}`;
set `R := x/T > x^eps`.  For every `q <= R` one has `phi(q) <= q < R`, hence
`T < x/phi(q)` and Theorem 3 does not apply; only the trivial estimate (8)
does.  Summing (8) over `q <= Q` with
`x^eps/log^2 x << Q <= min(R, x^{1-4eps})` gives

    sum_{q<=Q} F_q^{(+/-)} << T (log x)^2 Q^3

(using `sum_{q<=Q} phi(q)^2 ~ Q^3`), while the AC2 target is
`Q^2 T x^eps`.  The ratio is `~ Q (log x)^2 / x^eps`; taking
`Q ~ x^eps/log x` (which is `<= R` and `<= x^{1-4eps}` for small `eps` and
large `x`) gives a ratio `~ log x -> infinity`.  Thus the current bounds are
a logarithmic factor (and worse for larger `Q`) short of AC2 for every
`T < x^{1-eps}`.

Independently, for `T < x` and `q > sqrt(x)/log^{2+eps} x`, the statement
of Theorem 3 gives nothing; but its **upper bound** can be extended a little,
see below.

### 6.1 Extending the upper bound beyond `q ~ sqrt(x)`

Theorem 3's `q`-cap comes from wanting the *asymptotic* (17) via
`S(x) = log x/phi(q) + O(log^3 x / sqrt(x))` (eq. (55)).  For an **upper
bound** we can use only `S(x) << log x / phi(q)` (eq. (49), valid uniformly
for `q <= x^{1-eps}`) together with parts of the proof of Theorem 3:

- eq. (46), Lemma 5 (stated uniformly for `q <= x^{1-eps}` and
  `x/phi(q) <= T`): `(1/phi^2) int |R_1|^2 << 2T S(x) + ...`, giving with
  (49) the bound (53):  `I_1 := int |R_1|^2 << phi(q) T log x
  + (phi(q) T x log x)^{1/2}`;
- (44): `I_2 << phi(q)^2 T log^2(qT)/x^2`;
- (45): `I_3 << phi(q)^2/x + x << x`;
- (42): `2 pi F_q(x,T) = int |sum_{j<=3} R_j|^2 + O(phi(q)^2 log T
  log^2(qT))`.

Inserting the `I_j` bounds and Cauchy--Schwarz (43), and noting that
`T >= x/phi(q)` gives `phi(q) T >= x`, all terms are `<< phi(q) T x^{eps}`
except the (42) error, whose ratio to `phi(q) T x^{eps}` is
`phi(q) log T log^2(qT)/(T x^{eps}) <= phi(q)^2 log^3 x/(x^{1+eps})`.
This is `o(1)` once `phi(q)^2 <= x^{1+eps/2}`, e.g. for
`q <= x^{1/2+eps/4}`.  Hence, under GRH, for every fixed `eps > 0`:

    F_q(x,T) << phi(q) T x^{eps}

uniformly for `1 <= q <= x^{1/2+eps/4}` and `x/phi(q) <= T <= x`.

This replaces KLM's `q`-cap `sqrt(x)/log^{2+eps} x` by `x^{1/2+eps/4}` (no
log loss) for the upper bound, and it removes the high-modulus gap in AC2 up
to `Q = x^{1/2+eps/4}` (provided `T >= x/phi(q)`).  For the symmetric
functional `F_q` this is immediate from KLM's stated Lemma 5; the 
`F_q^+` version requires the one-sided analogue of Lemma 5 (Remark 3 only
states the analogue for the `x <= T` range of Theorem 2), so the same
conclusion for `F_q^+` is plausible but not literally printed in KLM.

What does **not** follow: (i) the range `T < x/phi(q)` is untouched (Lemma 5
needs `T >= x/phi(q)`); in AC2 we need `T >= x^{eps}`, and for `q ~ x^{1-4eps}`
the known threshold is `T >= x^{4eps}`, leaving `x^{eps} <= T < x^{4eps}` open;
(ii) KLM's proof of Theorem 4 (hence Corollary 5) also needs the pointwise
bound at dyadic scales down to `y ~ q` (their `J` is maximal with
`(x/2^J)^{1-eps} >= q`); even a `q`-cap `x^{1/2+eps/4}` is far from the
`y^{1-eps}` needed there, so this does not by itself extend Corollary 5.

### 6.2 Attempt to lower the `T`-threshold `x/phi(q)`

In Lemma 5, `delta = (phi/2) sqrt(S/(T x))` and Lemma 4 needs
`1/(2T) <= delta <= 1/2`.  If `T < x/phi(q)` one may try to raise `delta` to
`1/(2T)`.  The mean-square estimate (48) then has the error term
`phi^2(E_1+E_2) << T delta x = x/2` (from (51)-(52)); absorbing this `x` into
the target `phi T x^{eps}` requires `phi(q) T >= x^{1-eps}`.  For
`q ~ x^{1-4eps}` this is `T >= x^{3eps}`, only a factor `x^{eps}` below the
known threshold `x/phi(q) ~ x^{4eps}`.  In addition the (42) error requires
`phi(q) <= T x^{eps}/log^3 x`, i.e. `T >= x^{1-5eps}/log^3 x` at
`q ~ x^{1-4eps}`; combining the two gives `T >= x^{1-5eps}` roughly (at
`eps` near `1/8` this is `x^{3/8}`, still far above `x^{eps}`).  Finally, when
`T` is lowered, the Fourier window `delta x` can fall below `q`, so the
Brun--Titchmarsh input in (51)-(52) is no longer applicable and the trivial
window bound loses a factor `phi(q)`.  Thus this route only yields a modest
improvement of the `T` threshold and does not reach the bulk
`x^{eps} <= T < x^{1-eps}`.

**Source of the `x` term.**  With `delta = 1/(2T)` the window length is
`L = delta x ~ x/(2T)`.  For `T < x/phi(q)` one has `L >~ q`, so each `n`
sees several `m == a (mod q)` in the window.  The absolute-value estimate for
`E_1+E_2` (bounding `psi(t;q,a)` by `x/phi(q)` and counting the window)
produces `phi^2(E_1+E_2) ~ x/2`; the complementary regime `L < q` has at most
one `m` per `n` and is harmless, but overlaps `T < x/phi(q)` only when
`T >~ x/q`.  Beating the `x` term in the range `x/(2q) < T < x/phi(q)` would
require cancellation in the off-diagonal pair sum
`sum Lambda(n) Lambda(m)` over `n,m == a (mod q)` with `0 < |log(n/m)| < 2/T`
-- a two-point correlation of `Lambda` in arithmetic progressions, for which
no bound is available.  So the `T >= x/phi(q)` threshold is not an artefact
of the Fourier cutoff: it is the same two-point-correlation barrier.

**What is covered.**  If `T >= x^{1-eps}` (so `R <= x^eps`), the trivial bound
on `q <= R` and the extended bound above on `R < q <= x^{1/2+eps/4}` (with
Theorem 3 on the subrange `q <= sqrt(x)/log^{2+eps}x`) give AC2 for
`Q <= x^{1/2+eps/4}` (up to harmless `log x` loss).  For the KLM parameter
`eps` satisfying `2/17 <= eps < 1/8` (nonempty, since `2/17 < 1/8`), this
covers the modulus range `Q = x^{1-4eps}` needed for `EH_Lambda(theta)` with
`theta = 1-4eps` in `(1/2, 9/17]`, including the formerly open high-modulus
slice `x^{1/2} < q <= x^{1-4eps}`.  (This is only the modulus range in AC2;
KLM's Theorem 4 still needs the pointwise bound at smaller dyadic scales,
see (ii) above.)  The bulk `x^eps <= T < x^{1-eps}` remains open.

### 6.3 Dyadic truncation with the extended `q`-cap does not close Corollary 5

Try to use the §6.1 bound (which covers `q <= y^alpha` with
`alpha = 1/2 + eps/4` at scale `y`) inside the dyadic proof of Theorem 4.
For each `q`, truncate the telescoping at the last scale `y` with
`q <= (x/2^j)^alpha`, i.e. at `Y ~ q^{1/alpha}` (using `q <= x^theta` with
`theta = 1-4eps`).  The terminal discrepancy must then be bounded by GRH
individually:

    |psi(Y;q,a) - Y/phi(q)| << Y^{1/2} log^2 x  ~  q^{1/(2 alpha)} log^2 x.

Summed over `q <= Q = x^theta` this is

    sum_{q<=Q} q^{1/(2 alpha)} ~ Q^{1 + 1/(2 alpha)}
                                  = x^{theta (1 + 1/(2 alpha))},

whereas Corollary 5 needs `<< x^{1-eps}`.  With `theta = 1-4eps` and
`alpha = 1/2 + eps/4`, the exponent `theta (1 + 1/(2 alpha))` exceeds
`1-eps` for every `0 < eps < 1/8`: at `eps = 1/8` it is
`0.5 * (1 + 1/1.0625) = 0.9706` versus `0.875`, and as `eps -> 0` it tends
to `2` versus `1`.  The per-`q` version fails as well
(`q^{1/(2 alpha)}` vs `sqrt(x/q) x^eps`).  Hence the terminal dyadic term
dominates; the `q`-cap extension alone cannot replace the pointwise
pair-correlation bound at scales `q ~ y^{1-eps}`.  This closes the dyadic
truncation route: KLM's Theorem 4 really needs the short-range C2/AC2 bound
uniformly down to `y ~ q`.

## 6.4 Averaged large sieve (Chandee--Lee--Liu--Radziwill) and its limits

Reference: V. Chandee, Y. Lee, S.-C. Liu, M. Radziwill, "Simple zeros of
primitive Dirichlet L-functions and the asymptotic large sieve",
arXiv:1211.6725 (copy in `refs/klm/clr_1211_6725.pdf`).  Their Theorem 2
(under GRH), for a fixed smooth `Phi` compactly supported in `(a,b)` and
`|alpha| <= 2 - eps`, gives as `Q -> infinity`:

    F_Phi(Q^alpha; W)
      := (1/N_Phi(Q)) sum_q W(q/Q)/phi(q) sum_{chi* mod q}
            | sum_{gamma_chi} Phihat(i gamma_chi) Q^{i alpha gamma_chi} |^2
       = (1+o(1)) [ f(alpha) + Phi(Q^{-|alpha|})^2 log Q (...)^{-1} ]
         + O(Phi(Q^{-|alpha|}) sqrt(f(alpha)) log Q),

with `f(alpha) = |alpha|` for `|alpha| <= 1`, `f(alpha)=1` for `|alpha| > 1`,
and `N_Phi(Q) = sum_q W(q/Q)/phi(q) sum_{chi*} sum_gamma |Phihat(i gamma_chi)|^2`.
The equivalent prime-sum form is Proposition 1:

    sum_q W(q/Q)/phi(q) sum_{chi*} | sum_n Lambda(n) chi(n) Phi(n/X)/n^{1/2} |^2
        ~ f(alpha) N_Phi(Q),        X = Q^alpha.

Relation to AC2: `|alpha| <= 2 - eps` means `X = Q^alpha < Q^2`, i.e.
`Q > X^{1/2}`, which is exactly the high-modulus regime `q > x^{1/2}`; so
CLR is an averaged pair-correlation asymptotic precisely where our §6.1
extended pointwise bound sits (though CLR is far stronger there in some
respects: it gives an asymptotic, not just an upper bound).

Why it does not imply AC2 directly:

1. **Average over characters, not `max_a`.**  By orthogonality,
   `sum_{chi*} |sum_gamma ...|^2` is the diagonal `chi_1 = chi_2` part,
   i.e. the average of `F_q(x,T;a)` over `a (mod q)`.  AC2 needs `max_a`,
   hence the off-diagonal character pairs `chi_1 != chi_2` weighted by
   `bar chi_1(a) chi_2(a)`; recovering `max_a` from the average over `a`
   loses at least `sqrt(phi(q))` per modulus.
2. **Average over conductors `q ~ Q` with smooth `W(q/Q)`, primitive `chi*`**;
   KLM needs all `q <= Q` and all characters mod `q` (non-primitive characters,
   i.e. all conductors dividing `q`), so separating by conductor adds divisor
   bookkeeping not present in CLR.
3. **Smooth weight `Phihat(i gamma)` vs sharp cutoff `|gamma| <= T`.**
   CLR fixes a smooth test function in the vertical variable (Fourier
   transform of compactly supported `Phi`); KLM's `F_q(x,T)` uses a sharp
   height cutoff.  Passing between them needs approximation of an indicator
   by functions of the form `Phihat(i gamma)` (exponential type) with a loss
   depending on `T`.
4. **Range.**  `|alpha| <= 2 - eps` covers `Q > X^{1/2}` only; the
   low-modulus range `q <= x^{1/2}` (and the `T <= x^{1/2}` bulk) is outside.

A restricted target implied by this direction: replace `max_a` in AC2 by the
**average over `a`** (i.e. the diagonal `chi_1=chi_2` sum) in the range
`q ~ Q > x^{1/2}`; that looks approachable via asymptotic large sieve /
Proposition 1.  But the `max_a` and the low-modulus range remain open, and
even the averaged-over-`a` version has the sharp-`T` conversion problem (3).

**Even an exact second moment does not give the EH sum by Cauchy--Schwarz.**
For `S_q := sum_a |psi(x;q,a) - x/phi(q)|^2`, one has
`max_a |D(q,a)| <= sqrt(S_q)`.  If pointwise C2 held, its size would be
`S_q <= phi(q) * (x/q) x^{2eps} ~ x^{1+2eps}`; summing `q <= Q = x^theta`
(`theta = 1-4eps`) and applying Cauchy--Schwarz over `q` gives

    sum_{q<=Q} max_a |D(q,a)| <= sqrt(Q * sum_{q<=Q} S_q)
        ~ x^{theta + 1/2 + eps}.

With `eps = (1-theta)/4` this is `x^{(3/4)(1+theta)}`, while the Corollary 5
target is `x^{1-eps} = x^{(3+theta)/4}`; the exponent differs by `theta/2 > 0`.
So a second-moment theorem over moduli (even a sharp one) loses `x^{theta/2}`
in the Cauchy--Schwarz step and cannot recover the EH sum near level `1/2`.
The pair-correlation input has to be used at the level of individual `a`
(or with a genuine `max_a` control), not merely via the diagonal second
moment.

### 6.5 The low-modulus range `q <= x^{1/2}` (`alpha >= 2`)

This range is untouched by all of the above:

- The trivial bound (8), `F_q << T (phi(q) log(qT))^2`, beats the AC2 target
  `phi(q) T x^eps` only when `phi(q) log^2 x << x^eps`, i.e.
  `q << x^eps/log^2 x`.  For any fixed `q` it works eventually (since
  `x^eps >> log^2 x`), but it fails for the growing range
  `x^eps/log^2 x << q <= x^{1/2}`.  Summing (8) over `q <= Q` gives
  `~ T (log x)^2 Q^3`, which exceeds the target `Q^2 T x^eps` by
  `Q (log x)^2/x^eps` (at `Q = x^{1/2}` this is `x^{1/2-eps}`).
- CLR Theorem 2 uses `alpha = log x/log q` (their `X = Q^alpha` with conductor
  `Q ~ q`) and is restricted to `|alpha| <= 2 - eps`, i.e. `q > x^{1/2}`.
  CLR explicitly state that the `alpha >= 2` range is open (they conjecture
  the same `f(alpha)=1` asymptotic for `alpha >= 2`).  So the low-modulus
  range is exactly the `alpha >= 2` part of the averaged pair-correlation
  problem.
- KLM Theorem 3 / Yildirim's Theorem 1 require `T >= x/phi(q) ~ x/q`
  (or `T >= (x/q) log x`).  For `q = x^theta` with `theta <= 1/2` (so
  `alpha = 1/theta >= 2`) this lower threshold is `T >= x^{1-theta} >= x^{1/2}`,
  while AC2 needs `T >= x^eps`; the gap is `x^eps <= T < x^{1-theta}`.
- More generally, for `q <= x^{1/2}` the ratio `alpha=log x/log q` ranges from
  `~2` to `~1/eps`; the required AC2 bound is a pair-correlation bound at
  these large `alpha` values, averaged or pointwise over `q`.
- The ordinary large sieve also falls short.  For `S_q = sum_a |D(q,a)|^2
  = (1/phi(q)) sum_chi |S_chi|^2`, the large sieve for Dirichlet characters
  gives, for `Q <= x^{1/2}`,
      sum_{q<=Q} S_q << (Q + x/Q) x log x  ~  (x^2/Q) log x,
  and `max_a |D| <= sqrt(S_q)` followed by Cauchy--Schwarz over `q` gives
      sum_{q<=Q} max_a |D| <= sqrt(Q sum_{q<=Q} S_q) << x sqrt(log x),
  independent of `Q` for `Q <= x^{1/2}`.  The Corollary 5 target at level
  `Q=x^theta` is `x^{(3+theta)/4}` (with `theta<1`), so this loses
  `x^{(1-theta)/4} >> 1` throughout the low-modulus range.  The loss is the
  same Cauchy--Schwarz factor seen above; an individual-`q` or `max_a`-level
  bound is needed, not a second moment.

**Not needed for EH: Bombieri--Vinogradov covers the low moduli.**  The above
concerns AC2 as stated (sum over all `q <= Q`).  For the EH conclusion
(Corollary 5) one may split the `q`-sum at `Q_0 = x^{1/2}/(log x)^B`: the
classical Bombieri--Vinogradov theorem gives

    sum_{q<=Q_0} max_a |psi(x;q,a) - x/phi(q)| <<_A x/(log x)^A

for every `A` (with `B=B(A)`), which is stronger than the target `x^{1-eps}`.
Hence only the high moduli `Q_0 < q <= x^{1-4eps}` need pair correlation;
these have `q > x^{1/2}/(log x)^B`, i.e.
`alpha = log x/log q <= 2 + O(log log x/log x)` -- precisely the edge of
CLR's `|alpha| < 2` range.  So the low-modulus `alpha >= 2` range can be
dropped from the needed target (the formally weaker `AC2_high` restricts the
sum to `q >= x^{1/2}/(log x)^B`).  It remains part of the stated AC2, but it
is not a barrier for `EH_Lambda`.

### 6.6 `max_a` / off-diagonal character pairs in the high-modulus range

With low moduli removed by BV, the remaining AC2 target lives on
`x^{1/2}/(log x)^B < q <= x^{1-4eps}`.  CLR controls only the diagonal
`chi_1 = chi_2` part, i.e. the average over `a (mod q)`; the `max_a` part
requires the off-diagonal pairs `chi_1 != chi_2`.  Deterministically one has
only

    max_a F_q(x,T;a) <= sum_a F_q(x,T;a) = phi(q)^2 S_q,
    S_q = sum_a |D(q,a)|^2 = (1/phi(q)) sum_chi ||g_chi||^2,

where `g_chi` are the zero sums in `D(q,a) = (1/phi(q)) sum_chi bar chi(a) g_chi`;
and at discrepancy level `max_a |D|^2 <= sum_a |D|^2 = S_q`.  This bound
can be saturated if the mass in `a` (`a`-space Fourier transform) is
concentrated at one residue class; the CLR diagonal sum contains no
information about such concentration.  Passing from `sum_a` to `max_a`
therefore needs either (i) a pointwise-in-`a`/`q` estimate, or (ii) a
fourth-moment/`L^4` control of the character sums, neither of which is
provided by the asymptotic large sieve.  CLR also averages over `q ~ Q`
with a smooth weight and over primitive characters only; KLM's `F_q` needs
all characters mod `q` (including imprimitive, i.e. all conductors dividing
`q`) and all `q <= Q`.  No reduction beyond these observations was found.

### 6.7 Twisted `EH_mu` / `Lambda x mu` attempt

The second input is

    sum_{k <= N^{theta'}} max_{(a,k)=1} | sum_{x == N (k)} Lambda(x) mu(N-x)
        - (1/phi(k)) sum_{x<N} Lambda(x) mu(N-x) | << N/log^A N,

with `theta' + theta > 1`.  The `k=1` average term alone is
`T_F(N) = sum_{x<N} Lambda(x) mu(N-x)`, an additive correlation of `Lambda`
with `mu` whose *shift is `N` itself*, growing with the cutoff:

- OpenAI (2026) and Lichtman (2026) prove fixed-shift/fixed-coefficient
  results; in the OpenAI quantitative proof the shift `h` must satisfy
  `log h < 3(log X)^{1/A}` with `A >= 1000` (structural cap, see
  `OPENAI_THRESHOLD.md`), which fails at `h = X = N`.
- After the diagonal substitution `x = N - k y`, `mu(N-x) = mu(k)mu(y)` and
  the inner sum becomes `sum_y Lambda(N - k y) mu(y)`; expanding
  `Lambda = mu * deg` leads to an affine two-point `mu x mu` correlation
  with coefficient `k` and shift `N`, again outside the fixed-coefficient
  theorems.
- There is no Bombieri--Vinogradov analogue for `Lambda x mu`: an averaged
  bound over `k <= N^{theta'}` would itself imply cancellation of shifted
  `Lambda x mu` correlations (and in particular the `k=1` term), which is
  the same parity-barrier problem.  No reduction or new mechanism found;
  the input stands as recorded in `Z_ATTACK.md` / `LITERATURE_2026.md` sec. 5.

### 6.8 Can CLR narrow `AC2_high`?  Only average-over-`a` / smoothed

One can try to insert a `T`-dependent test function into CLR's Theorem 2:
take `Phi_T` supported in `[1 - 1/T, 1 + 1/T]` (so `Phi_T` is concentrated in
the prime variable near `X` and its Fourier transform `Phihat_T(i gamma)` is
comparable to 1 for `|gamma| <= T` and decays for `|gamma| >> T`).  Formally
CLR's asymptotic (for fixed `Phi`, so uniformity in the `T`-dependent
constants is not asserted by the printed theorem) then predicts for
`1 < alpha < 2` (i.e. `x^{1/2} < Q ~ q <= x^{1-epsilon}`) a main term of size
`~ Q T log Q` for the diagonal sum `sum_{q~Q} W(q/Q)/phi(q) sum_{chi*}
|sum_{|gamma|<=T} ...|^2`, i.e. for the **average over a (mod q)** of the
zero-pair functional (with a smooth height cutoff).  This is indeed below the
AC2 target `phi(q) T x^eps` (since `log Q << x^eps`).

But it is only the diagonal `chi_1 = chi_2` part.  For the individual
`a`-transform `F_q(x,T;a) = || sum_chi bar chi(a) g_chi ||^2`, the averaged
information controls only `sum_a F_q(a) = phi(q)^2 S_q` (through the diagonal
quantity `S_q`), not the concentration of the mass at a single `a`; the
deterministic inequality `max_a F_q <= sum_a F_q` costs a factor `phi(q)`
(equivalently the Cauchy--Schwarz loss discussed in ���6.4-6.6), which is far
larger than the `x^eps` margin.  No `L^4`/fourth-moment estimate over `a`
is known that would recover `max_a` from the diagonal average, and the
conductor-average/primitive-character/smooth-cutoff gaps of ��6.4 must also
still be bridged for all `q <= Q`.  So CLR can at best yield an
averaged-over-`a`, smoothed version of `AC2_high`; it does not narrow the
`max_a` target needed for `EH_Lambda`.

## 7. Numerical verification (structural, no new numerics)

The averaging step is an algebraic use of Cauchy--Schwarz; no new numerical
computation is attached.  The existing enforcers are unaffected.

### 6.9 Attempt at `max_a` via a fourth moment

Write `D(q,a)` for the sharp truncated discrepancy
`(1/phi(q)) sum_chi bar chi(a) S_chi` (so `F_q(a) ~ phi(q)^2 |D(q,a)|^2`
up to the truncation weights, and AC2 needs `sum_{q<=Q} max_a |D(q,a)|`).
A natural route to `max_a` is the fourth moment
    S_4(q) := sum_a |D(q,a)|^4
             = (1/phi(q)^3) sum_{chi_1 chi_2 chi_3 chi_4: product=1}
                 S_{chi_1} bar S_{chi_2} S_{chi_3} bar S_{chi_4}.
Then `max_a |D| <= S_4(q)^{1/4}`.  Even granting the optimal pointwise
size from C2, `|D(q,a)| <= sqrt(x/q) x^eps` for all `a`, gives
    S_4(q) <= phi(q) (x/q)^2 x^{4 eps} ~ x^{2+4eps},
so summing `q <= Q = x^theta` and Cauchy--Schwarz over `q` gives
    sum_{q<=Q} max_a |D| <= Q^{3/4} (sum_q S_4(q))^{1/4}
        <= Q^{3/4} (Q x^{2+4eps})^{1/4}
         = Q x^{1/2+eps} = x^{theta+1/2+eps}.
The Corollary 5 target is `x^{(3+theta)/4}`; the exponent difference is
`(3theta - 1 + 4eps)/4 > 0` for `theta` near `1/2` (e.g. `theta=1-4eps`
gives `1/2 - 2eps > 0`).  So this CS-of-fourth-moments route loses a power
even with the pointwise C2 size built in.

Moreover no arithmetic fourth-moment theorem is available: CLR gives the
second moment over characters (diagonal `chi_1=chi_2`); `S_4` requires
quadruple character products and is not covered by the asymptotic large
sieve.  For arbitrary coefficients `g_chi` the fourth moment can concentrate
(`g_chi = chi(a_0)` makes `D` a delta at `a_0`), so arithmetic input on the
zero sums would be essential.  Thus the fourth-moment route to `max_a` is
not available and would in any case not yield the EH sum by Cauchy--Schwarz.
