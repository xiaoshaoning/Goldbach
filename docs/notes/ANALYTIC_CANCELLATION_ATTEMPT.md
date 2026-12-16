# Analytic attempt at the S2 off-diagonal / constrained Lambda x mu problem

This note records a structural reduction and the exact points where known
results (Sawin 2024, Sawin--Shusterman, Gou--Wang--Xu) stop.  No complete
proof is obtained.

## 1. gcd-kernel reformulation of S2

Fix monic `F` of degree `n`, `1<=e<n`, and put
    M_{<n} = {monic x : deg x < n}.
For `x in M_{<n}` set `y=F-x` (monic of degree n), and
    w(y) = Lambda(x) mu(y),   x=F-y.
Let
    K_e(y1,y2) = #{ k in M_e : k squarefree, (k,F)=1, k|y1, k|y2 }.
Then
    S2(F,e) = sum_{deg k=e} |T_F(k)|^2
             = sum_{y1,y2} w(y1) w(y2) K_e(y1,y2)
             = || B w ||^2,
where `B` is the incidence matrix `B_{k,y}=1_{k|y}` over squarefree
`k in M_e` coprime to `F`.  In particular `K_e` and `B^*B` are positive
semidefinite.

Using `K_e(y1,y2)=sum_k 1_{k|y1}1_{k|y2}` and splitting into diagonal
`y1=y2` and off-diagonal gives
    S2 = D + Off,
    D = sum_y w(y)^2 K_e(y,y),
    Off = sum_{y1 != y2} w(y1)w(y2) K_e(y1,y2).

## 2. The diagonal is already harmless

For each `y`, `K_e(y,y) <= tau(y)` (number of monic divisors of `y`), and
the function-field divisor bound gives `tau(y) <= q^{o(n)}` uniformly for
`deg y=n`.  Also
    sum_y w(y)^2 <= sum_{x in M_{<n}} Lambda(x)^2
                  <= n^2 |M_{<n}| = q^{n+o(n)}.
Hence
    D <= q^{n+o(n)}
unconditionally.  Thus the target `S2 << q^{n+o(n)}` is exactly the
statement
    Off <= q^{n+o(n)}.
This isolates the whole problem in the pair sum; the diagnostics
(`lemma_bc_second_moment.py`, `lemma_bc_offdiag_probe.py`) show that `Off`
is comparable in size to `D` and has mixed signs across `deg gcd` strata,
so it cannot be ignored or bounded by the diagonal alone.

## 3. Equivalent constrained affine-box form

For `k` squarefree `(k,F)=1`, put `d=n-e` and parameterize `y=kz`,
`z in M_d`, with the condition `x=F-kz` monic.  Then
    T_F(k) = mu(k) sum_{z in M_d: F-kz monic} Lambda(F-kz) mu(z)
             * 1_{(k,z)=1},
    W(k) = T_F(k) mu(k).
In the slice parameterization of Lemma BC (`F=a+kQ`, `z=Q-h`,
`h in M_D`, `D<d`),
    S_D(k) = sum_{h in M_D} Lambda(a+kh) mu(k(Q-h)).
Expanding `Lambda(a+kh) = -sum_{c|a+kh} mu(c) deg c` gives
    S_D(k) = -sum_c mu(c) deg c
        sum_{h in M_D, c|a+kh} mu(Q-h) 1_{(k,Q-h)=1}.
Since `(k,F)=1` and `a+kh≡F mod k`?  In fact any contributing `c` is
coprime to `k` (otherwise a prime dividing `c` and `k` would divide
`a+kh = x ≡ F mod k`, contradicting `(k,F)=1`).  So `k` is invertible
mod `c`, and the inner sum is a **mu sum over monic `h in M_D` in an
affine congruence class modulo `c`, with the shifted linear form `Q-h`**
(not `mu(h)`).  This is the constrained affine-box object.

## 4. What known analytic inputs give, and where they stop

1. **Sawin 2024, Thm. 1.1 (mu in AP):** bounds
   `sum_{f in M_N, f==rho mod c} mu(f)` for squarefree `c` and `deg c <=
   theta N`, with saving `(q^{N-deg c})^{1-delta}`, `delta ->
   1/2` as `q -> infinity`.  It does not apply directly to `mu(Q-h)`
   because:
   - the variable `h` has degree `D` while the constant term `Q` has
     degree `d>D`; `mu(Q-h)` is a shifted linear form with degree
     `d`, not `mu` of the variable `h`;
   - the condition `h in M_D` (monic) is a leading-coefficient slice of
     the affine space `F_q[t]_{<D+1}`, not a full `M_D` sum;
   - the congruence `c|a+kh` is a modulus constraint on `h`, not a
     condition on `Q-h`.
2. **Sawin 2024, Thm. 1.2 (Lambda in AP):** bounds `Lambda` sums over
   `M_n` in a residue class modulo squarefree `c`; here `Lambda` is on
   `a+kh` with variable degree `D`, and the `mu(Q-h)` factor is the
   second correlation factor, so a single-function estimate does not
   produce the product sum.
3. **Sawin--Shusterman Cor. 6.1 / Lemma BC:** applies when the Lambda
   coefficient degree is at most `alpha` times the variable degree;
   for the `D`-slices this handles the short-divisor part in principle,
   but the coprime restriction `(k,Q-h)=1` and the long/short divisor
   split in the expansion of `Lambda` leave the tail where either the
   congruence determines at most one `h` (no cancellation) or the
   coefficient degree exceeds the variable degree.
4. **Gou--Wang--Xu (arXiv:2611.18825, unvetted) Proposition 7.2/7.3:**
   gives square-root-type cohomological cancellation for products of
   two linear `mu`-forms `mu(a_1w+b_1)mu(a_2w+b_2)` over a full affine
   space `w in F_q[t]_{<L}`, with a determinant relation
   `a_1b_2-a_2b_1=D`, in the large-`q` range (and with Betti constants
   `10^{O(n)}`, requiring `q>10^{200}`).  Our constrained affine-box
   sum has one `mu`-form and a divisor congruence `c|a+kh`; it does not
   fit the two-form determinant configuration.  At fixed `q` near
   `75353 p^2`, the `10^{O(n)}` constants are also too large.
5. **Sawin--Shusterman polynomial-sequence / Chowla results** give
   cancellation for `mu` of polynomial sequences in a
   large-`q` regime, but not a uniform affine-box estimate with a
   growing polynomial modulus `c` and a Lambda correlation in the
   monic-`h` slicing at fixed small `q`.

## 5. A clean sufficient target (open)

The analysis reduces Lemma BC/S2 to the following concrete statement
(`AB` = affine-box Möbius cancellation):

    (AB) For monic Q of degree d, monic squarefree c of degree r<=d,
         residue rho mod c, and D<d, the sum over monic h in M_D with
         h==rho mod c of mu(Q-h) (with (k,Q-h)=1 if a coprime weight is
         present) enjoys a power saving over q^{D-r} which, after
         summing over the divisors c of a+kh with the weight
         mu(c) deg c, yields
             |S_D(k)| << q^{D(1-c_0)}
         for some c_0>0 (or after averaging over k, the bound
          sum_{deg k=e}|W(k)|^2 << q^{n+o(n)}).

Even (AB) is not proved by the cited single-function AP estimates:
it is a correlation of `mu(Q-h)` with a modulus condition in the
shifting variable `h`, with `deg Q>D`.  The diagonal bound above shows
that the failure is entirely in the off-diagonal correlation; the
off-diagonal grouping probe shows there is no single sign/gcd stratum
to isolate.  Thus any proof needs a genuinely new multi-variable
Möbius/affine-box cancellation estimate (or a different route through
the transfer theorem).

## 6. Spectral / random-sign diagnostics (`lemma_bc_offdiag_spectral.py`)

Let `B` be the incidence matrix `B_{k,x}=1_{k|F-x}` and `w(x)=Lambda(x)mu(F-x)`.
Then `S2=||B w||^2` and
    D = sum_x w(x)^2 K_e(x,x) = E[ S2 ]  under independent random signs
    on the active support of w.
So `D` is exactly the random-sign expectation of `S2`, and the open target
`S2 << q^{n+o(n)}` is equivalent to
    S2 <= n^{C} D
for some fixed `C` (since `D << q^{n+o(n)}`).
Diagnostics over `p=3 (n<=7)` and `p=5 (n<=6)`:
- `S2/D` across samples lies in `0.127--1.444` (both primes; max `1.444`),
  i.e. the actual Möbius signs give the same second moment as the
  random-sign model to within an `O(1)` factor on these small cases;
- the ratio `S2 / E_null[S2]` lies in `0.119--1.477`, with z-scores
  `-2.52` to `+1.41`, consistent with the random-sign null;
- spectral decomposition `B w = sum_j u_j s_j (v_j.w)`:
  participation ratio of the energy `S2` grows from `~1-2` (n=3-4) to
  `~5-8` at the largest n; the top-mode share falls from `1` to
  `~0.19-0.30`; the effective rank of `B` grows to `~11-14`.
Thus there is no low-dimensional mode/certificate or special deterministic
cancellation visible: the cancellation behaves like square-root
cancellation of random signs on a high-rank divisor-incidence matrix,
and an analytic proof must establish a **pseudorandom second-moment
bound for the actual Möbius signs** (a two-point Chowla-type estimate),
not a structural algebraic identity.

## 7. Finite verification / counterexample search (`lemma_bc_verify.py`)

- **Exhaustive over all monic `F`**:
  * `F_3`, `n=2..5` (`9,27,81,243` endpoints): no counterexample;
    `max S2/D = 1.00,1.80,4.83,3.87`; mean `1.00,0.90,0.94,1.25`.
  * `F_5`, `n=2..4` (`25,125,625`): `max S2/D = 1.00,2.78,6.86`;
    mean `1.00,0.76,0.73`.
  * `F_7`, `n=2..3` (`49,343`): `max S2/D = 1.00,2.00`; mean `1.00,0.64`.
  * max `S2/||w||^2` over these rows is `<=2.45`.
- **Sampled larger cases** (`p=3 n=8,9`, `p=5 n=6,7`, `p=7 n=4,5`, 2 `F`
  each): all `S2/D` in `0.295..1.934`, `S2/null` in `0.295..2.017`,
  z-scores `-2.53..2.39`; no growth blow-up.  Participation ratio reaches
  `27.5` (`F_5 n=7`) with top-mode share `0.093`, further supporting the
  high-rank/pseudorandom picture.
- **Exponent scan** (`F_3`, all `F`, `n=3..7`):
  `max S2/D = 1.80,4.83,3.87,7.34,6.62`;
  `log(max)/log n = 0.54,1.14,0.84,1.11,0.97`.
  Finite data are consistent with `S2 <= n^{1+o(1)} D` (e.g. `C` around
  1-2), but cannot establish any uniform `C` or exclude late growth.
- **Formalization (item 4):** blocked until an analytic proof exists;
  deterministic lemmas and prerequisites are listed in
  `FORMALIZATION_PLAN.md`.  Mathlib lacks the function-field `mu`/`Lambda`
  API and the analytic two-point estimate is the missing input; no Lean
  proof is claimed.

## 8. Status

No complete proof; the new content is the unconditional diagonal bound
`D << q^{n+o(n)}`, the exact reduction of the open gap to `Off<=n^C D`
(equivalently to (AB) after the divisor expansion of `Lambda`), the
spectral/random-sign evidence that the required estimate is a
pseudorandom second-moment/Chowla bound on a high-rank divisor-incidence
matrix rather than a low-rank identity, and exhaustive/sampled evidence
consistent with `S2 <= n^{1+o(1)} D` with no counterexample.  This is the
narrowest statement of the remaining analytic obstruction.

## 8. Exact conditional implication: hypothesis (AB-star)

Fix `q` odd, `0<theta'<1/2`, monic `F` of degree `n`, and `1<=e<=theta' n`.
Put
    K_e(F) = {k in M_e : mu(k)^2=1, (k,F)=1},   N_e(F)=|K_e(F)|,
    W_F(k) = sum_{x in M_{<n}, x==F mod k} Lambda(x) mu(F-x),
    w(x)   = Lambda(x) mu(F-x),
    D(F,e) = sum_{x in M_{<n}} w(x)^2
             #{k in K_e(F) : k | F-x}.
Then the exact identities are
    S2(F,e) := sum_{k in K_e(F)} W_F(k)^2
             = D(F,e) + Off(F,e),
    D(F,e)  = E[ S2 ]  under independent Rademacher signs on w(x),
    D(F,e) << q^{n+o(n)}   unconditionally.

### Hypothesis (AB-star)(C), pointwise affine-box square-root form

There is a constant `C>=0` (depending only on `q,theta'`) such that for
every large `n`, every monic `F` of degree `n`, every `1<=e<=theta'n`,
and every `k in K_e(F)`,
    N_e(F) * W_F(k)^2 <= n^C * D(F,e).          (AB-star)(C)
Equivalently, `|W_F(k)| <= n^{C/2} (D(F,e)/N_e(F))^{1/2}`.
(Intrinsically, `D/N_e` is the average-squared scale of `W_F(k)` since
`S2=sum_k W_F(k)^2`; the hypothesis says no exceptional `k` exceeds the
average square-root scale by more than `n^C`.)

This is a fixed-`q` two-point/affine-box Chowla hypothesis: it is a
uniform square-root bound for the affine-box correlation
    W_F(k) = sum_{z in M_{n-e}: F-kz monic, (k,z)=1}
             Lambda(F-kz) mu(z) * mu(k)
(for squarefree `k`), without choosing a specific algebraic identity for
`Off`.  It is strictly stronger than the desired averaged estimate and is
not asserted here.

### Conditional theorem (exact implication)

**Theorem.** If `(AB-star)(C)` holds, then for all large `n`, all monic `F`
of degree `n`, and all `1<=e<=theta'n`,
    S2(F,e) <= n^C D(F,e).

**Proof.**
Sum `(AB-star)(C)` over the `N_e(F)` elements `k in K_e(F)`:
    N_e(F) S2(F,e)
      = sum_{k in K_e(F)} N_e(F) W_F(k)^2
      <= sum_{k in K_e(F)} n^C D(F,e)
      = N_e(F) n^C D(F,e).
Since the asymptotic range has `N_e(F)>=1` (indeed `N_e(F) ~~ q^e`),
cancel `N_e(F)` to obtain `S2(F,e) <= n^C D(F,e)`.  Equivalently
`Off(F,e) <= n^C D(F,e)` (with a different constant).  Cob.

Remarks:
- The averaged version `(AB-star-avg)(C): S2(F,e)<=n^C D(F,e)` is
  equivalent to the target and hence tautological; `(AB-star)(C)` is the
  natural pointwise strengthening that packages the two-point/affine-box
  Chowla content.
- If one states the scale-only version
  `|W_F(k)| <= n^{C/2} q^{(n-e)/2}`, summing over `~q^e` moduli gives
  `S2 <= n^C q^n`; replacing `q^n` by `n^C D` additionally requires the
  lower bound `D >= q^n/n^{C'}` (numerically true, not proved here).

## 9. Which similar proofs can be imitated?

Checked against the closest available proof techniques:

1. **Sawin--Shusterman linear-form bound (Cor. 6.1 of SS22).**
   The model is
       sum_{g in M_D} Lambda(a+gM) prod_i mu(a_i+gM_i) << q^{D(1-c)}
   when deg M <= alpha D (and the mu-forms have suitable degree).
   - What imitates: for the **unrestricted** sum over z of
     `Lambda(F-kz) mu(z)` at fixed k, the slicing argument (`g=Q-z`,
     `z=Q-h`) gives exactly a Lambda-form `(a,k)` of degree `e` and a
     mu-form `(Q,-1)` of constant degree `d=n-e`; the condition
     `D>=max(delta d, e/alpha)` is possible for `e<d`, so the
     `c0=1` (monic-x) slice can be handled by the same proof.
   - Where it stops: the actual `T_F(k)` has `mu(F-x)=mu(kz)`, which
     equals `mu(k)mu(z)` only on `(k,z)=1`.  Expanding
     `1_{(k,z)=1}` by inclusion--exclusion gives terms with coefficient
     `k prod P^r`; those with coefficient degree above `theta'n` fall
     outside Cor. 6.1 and the trivial tail is too large.  Replacing
     `mu(kz)` by `mu(k(Q-h))` is a single mu-form of constant degree
     `n`, forcing `D>=delta n` and destroying the slicing range.
     So the proof cannot be imitated verbatim for the coprime/monic
     object; this is the Lemma BC gap.

2. **Gou--Wang--Xu discriminant cohomology (arXiv:2611.18825, Props.
   7.2--7.3).**
   - What imitates: their `s=1` bound applies to a single affine-box
     mu-form `mu(Q-h)` with `h` monic degree `D` and `deg Q=d>D`,
     giving `|sum_{h in M_D} mu(Q-h)| <= 10^{D+2d+O(1)} q^{3D/4+3}`.
     The square-root-type saving `q^{3D/4}` is the right shape.
   - Where it stops: the constant is `10^{O(d)}`.  At our threshold
     `q>75353 p^2` (e.g. `p=3`, `q~10^6`), `log_q 10 ~ 0.17`, so the
     `10^{2d}` loss is `q^{0.34d}`; it overwhelms the `q^{D/4}`
     saving when `D<d`.  Moreover our sum has a `Lambda(a+kh)` factor
     (expanding it introduces a divisor congruence `c|a+kh`) and the
     actual `s=2` family requires a determinant relation
     `a_1b_2-a_2b_1=Dconst` not present here.  Thus the cohomological
     proof can be imitated only in a much larger-`q` regime and still
     does not cover the Lambda factor/coprime condition.

3. **Sawin (Acta 2024) single-function levels of distribution.**
   - What imitates: the short-divisor inner `mu(Q-h)` or `Lambda(a+kh)`
     sums are single-function sums in squarefree progressions; their
     bounds are the right type for those individual pieces.
   - Where it stops: they do not give a **product** `Lambda x mu` bound
     or a `k`-averaged incidence second moment; applying them termwise
     leaves the divisor/long-divisor tail, and at small fixed `q` the
     stated thresholds are not satisfied for the small-`q` probes (only
     for `q` well above `75353 p^2` might the `theta~1/2` thresholds
     hold, but the product/coprime issue remains).

4. **Variance-of-primes-in-AP methods (Keating--Rudnick; Baier--Bhandari;
   Hall--Keating--Roditty-Gershon).**
   - What imitates: the character-orthogonality/large-sieve variance
     technology computes averages over moduli/residue classes for
     single functions.
   - Where it stops: our sum takes **one fixed class `F mod k`** per
     modulus and includes the `mu(F-x)` sign; summing over all classes
     gives a diagonal variance (`~q^{2n}` scale) that loses the required
     `q^n` saving by a factor `q^n`.  The fixed-class twisted correlation
     is not a variance computation.

5. **Integer analogues (Aoki (36), KLM AC2).**
   - They have the same structure: diagonal terms controlled by BV/large
     sieve, off-diagonal growing-modulus prime-pair correlation open.
     No proof can be copied from the integer side; there it is also open.

**Conclusion.** The parts that can be imitated are the single-function
square-root/short-divisor estimates (Sawin 2024, SS Cor. 6.1) and, in a
larger-`q` regime with `s=1`, the affine-box `mu` cohomology bound of
Gou--Wang--Xu.  None of these simultaneously handles (i) the product
`Lambda x mu`, (ii) the `(k,z)=1`/monic restriction, and (iii) the fixed
`q>75353 p^2` constants.  Hence no existing proof template yields the
needed `S2<=n^C D` implication.

