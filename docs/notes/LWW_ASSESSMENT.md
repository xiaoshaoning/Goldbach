# Lu--Wang--Wu (arXiv:2610.20242v2): what extends to twisted EH_mu?

Source: G. Lu, Z. Wang, J. Wu, "On the Hardy--Littlewood--Chowla conjecture",
arXiv:2610.20242v2 (Nov 2026), copy in `refs/hlc/hlc_2610_20242.pdf`.
Question: their Theorem 1 proves `sum_{p<=x} mu(p+2) = o(pi(x))`
(equivalently `sum_{n<=x} Lambda(n) mu(n+2) = o(x)`).  How much of this can
serve the twisted `EH_mu` input of Huang--Li/Cantarini?

## Architecture (what the proof uses)

- Section 2.1: weighted Vaughan decomposition of `Lambda` (Prop. 2.1) with
  `Z = exp((log x)^{0.24})`, `U = V = x^{1/5}`, sifted weights `R_Z`, plus an
  auxiliary weight `W` built from `K` prime sets `P_i` (with small harmonic
  masses `V_i ~ 1`, products), giving Type I (`T_1,T_2`) and Type II (`T_3`)
  sums.
- Prop. 2.2 (character--Mellin): for a Dirichlet character `chi` modulo `q`
  with `1 <= q <= (log x)^B` only, uniform bounds for `sum mu(d) R_Z(d) chi(d) d^{it}`.
  (Small-conductor characters only.)
- Section 2 (around (2.23)): applies the Bombieri--Vinogradov theorem for
  `mu`; the explicit input is (3.1):
      max_{q <= x^{1/2}/(log x)^B} max_{(a,q)=1} max_{y<=x}
          |sum_{n<=y, n==a (q)} mu(n)| <<_A x/(log x)^A.
- Prop. 3.1: Type I terms `T_1(F), T_2(F)` for `F(n) = mu(n+2) W(n+2)`
  are `<<_{A,K,eps} x/(log x)^A`; proof uses the above BV for `mu`, divisor
  expansions of `R_Z` and `W` (truncation at `R_0 = C log L`, factor
  `L/R_0!`), and the shift `+2` only through coprimality of divisors.
- Section 4 (Prop. 4.2, 4.6): large Type II/bilinear estimates (matrix
  counting, primitive vectors, character sums, mean squares); Section 5:
  major arcs (Lemma 5.2 sparse mean square, Prop. 5.3) and completion.
- Section 6 (Prop. 6.1): squarefree shifted primes for every fixed nonzero
  shift `h`, using Siegel--Walfisz for moduli `d^2 <= (log x)^{B+2}`;
  constants depend on prime divisors of `h`.

## What fits our needs

1. **Modulus range of BV.** Our twisted input allows `k <= N^{theta'}` with
   `theta' < 1/2` (in the Huang--Li transfer `theta' = 1-theta < 1/2`).
   This lies inside the Mobius BV range `q <= x^{1/2}/(log x)^B` of (3.1)
   (after choosing `B`), so the raw `mu`-in-AP input needed for the `mu` side
   is available in our modulus range.
2. **Fixed shift.** Prop. 3.1 / 6.1 are written with shift `2` but only
   coprimality of divisors with `h` and constants depending on `h` occur; for
   any fixed `h != 0` the proof structure should be unchanged (as Prop. 6.1
   shows for the squarefree-density side).
3. **Growing shift (authors' remark).** Remark 3 states that the general shift
   `h_1 <= x` should follow under the Quasi-RH for Dirichlet L-functions
   (details not carried out; only `h_1=2` is proved).  In our bookkeeping GRH
   for Dirichlet L-functions is a theorem (Alpoge 2026; OpenAI ERH Dec 2026),
   and GRH implies Quasi-RH, so qualitatively `k=1` with `h=N` is plausibly in
   range once the remark is made effective.

## What does NOT yet follow (gaps for twisted EH_mu)

(a) **Quantitative `N/log^A N` for every A.**  The proof only gives `o(x)`
    for the auxiliary-weight expression.  Remark 2 suggests that removing `W`
    with more delicate arguments should give
    `O(pi(x)/(log log x)^A)` (log-log saving), not `pi(x)/(log x)^A`.
    Huang--Li/Cantarini need arbitrary log powers `N/log^A N`; the present
    method and its expected refinement are far short of this, and no
    quantitative bookkeeping toward `log^A` is provided.

(b) **Arithmetic-progression restriction with growing (large) modulus.**
    Restricting primes `p == a (mod k)` with `k <= N^{theta'}` introduces
    Dirichlet characters modulo `k` (up to `x^{1/2}`).  LWW's character--Mellin
    estimate Prop. 2.2 is proved only for conductors `q <= (log x)^B`; their
    major-arc character sums are also for small `k`.  (Revised below: under
    GRH a high-conductor version of Prop. 2.2 is immediate; the actual
    difficulty is the small-denominator major-arc / Type I step.)  Equivalently,
    after the diagonal substitution `p = N - k y`, one needs the linear form
    `Lambda(N-k y) mu(y)` with *growing coefficient* `k`, not the
    fixed-coefficient/fixed-shift form `Lambda(n) mu(n+h)`.

(c) **Uniform `max_a` over residue classes and the sum over `k`.**  The
    theorem sums over all primes without tracking a residue class; `max_a`
    uniformity and the outer `sum_{k<=N^{theta'}}` (with absolute values) are
    not addressed.  Even if (a) and (b) were resolved for a fixed `a`, moving
    to `max_a` has the same obstruction as in AC2 (no `L^4`/pointwise control
    from a diagonal average).

(d) **Average term `T_F = sum_{x<N} Lambda(x) mu(N-x)`** (`k=1`).  Here the
    shift equals the cutoff (`h=N`).  Remark 3's Quasi-RH general shift
    addresses the qualitative `o(x)` statement, but not the quantitative
    `N/log^A` saving; and no AP/modulus is involved at `k=1`.

## Update after reading Props. 2.2, 3.1 and the major-arc section (5.2-5.3)

1. **High-conductor Prop. 2.2 is not the real obstruction under our GRH.**
   Prop. 2.2 is proved via the MSTT character-Mellin estimate (2.6) only for
   `q <= (log X)^{A_0}`, but its target is just
   `sup_{|t|<=x^C} |sum_{d in I} mu(d) R_Z(d) chi(d) d^{it}| << D L^{-A}`
   for `D ~ x`.  Under GRH, the explicit formula for a Dirichlet character
   `chi (mod q)` with `q <= x^{O(1)}` gives
   `<< sqrt(D) log^2(q(D+|t|)) << x^{3/4}` (for `|t| <= x^C`), which is much
   stronger than `x L^{-A}`.  Since GRH for all Dirichlet L-functions is a
   theorem in our bookkeeping (Alpoge 2026), a high-conductor analogue of
   Prop. 2.2 would follow immediately from GRH; it is not where the difficulty
   lies.
2. **The major-arc expansion is tied to small denominators.**  In
   Section 5.2 (5.7)-(5.8), the rational frequency `h/k` comes from a
   Farey/Dirichlet approximation with `k <= L^{A_0} = (log x)^{O(1)}`
   (`M_{-2}` in the definition of `H_{-2}`).  After replacing
   `e(h(bmn - ars)/k)` by six Dirichlet characters, all characters in (5.8)
   have modulus `k <= 2 L^{A_0}`.  Restricting the prime variable to
   `p == a (mod K)` with `K <= N^{theta'} ~ x^{1/2}` introduces additive
   twists of denominator `K` (or equivalently characters of conductor `K`
   into the prime sum).  Frequencies `r/K` with `K >> (log x)^{A_0}` are not
   among the major arcs of the argument; treating them requires a new
   large-conductor Type II / major-arc analysis, not merely a stronger
   character-Mellin estimate.
3. **BV for `mu` covers our modulus range.**  The Type I estimate (Prop. 3.1)
   uses the Mobius BV theorem (3.1) with `q <= x^{1/2}/(log x)^B`; this covers
   `k <= N^{theta'}` (`theta'<1/2`).  So the `mu`-distribution input itself is
   not the restriction; the problem is putting the large-modulus congruence
   into the circle-method decomposition.

## Verdict and next concrete subproblem

LWW is a major unconditional breakthrough for the fixed-shift parity barrier
and gives the `mu`-side input in the modulus range `k <= x^{1/2}/(log x)^B`;
for the first time the `k=1` term's qualitative cancellation (shift `h=N`
under Quasi-RH) is not ruled out by a parity barrier.  But twisted `EH_mu` as
used in Huang--Li/Cantarini still needs:

1. log-power quantitative refinement (`N/log^A N`, all `A`);
2. extension of the character--Mellin and Type II/major-arc estimates to
   large conductors `k <= N^{theta'}` (or to linear forms with growing
   coefficient `k`);
3. `max_a` uniformity and the `k`-sum.

Note added later: item 2 was subsequently revised -- under GRH the
high-conductor analogue of Prop. 2.2 is immediate (see the update below); the
actual obstruction is the small-denominator major-arc / Type I
shifted-character step, or the growing-coefficient linear form.  See the
final sections for the up-to-date status.

## Attempt: large-conductor Type II/major-arc (route 1) and diagonal linear form (route 2)

### Route 1: high-conductor Type II / major-arc analysis

Detailed reading of Prop. 5.3 and its proof (5.16)-(5.30) shows:

- The major-arc expansion (5.7)-(5.8) produces characters of modulus
  `k <= 2 L^{A_0}` only.  If an extra twist `psi (mod K)` is inserted on the
  prime variable, then in (5.16) the six characters `chi_1,...,chi_6` get
  multiplied by `psi` on the corresponding variables; their moduli become
  `lcm(k,K)` (large).  However:
  * Lemma 5.1 (mean square via Montgomery--Vaughan) uses only
    `|chi_j(n)| <= 1` and divisor bounds; it is uniform in the conductor.
  * Lemma 5.2 (sparse mean square / large values) is stated uniformly in an
    arbitrary Dirichlet character and coefficients `|v_p| <= 1`; its proof
    also uses only `|chi|=1`.
  * The only place Prop. 2.2 (small conductor `q <= (log x)^{A_0}`) is used
    is the bound `sup_{|t| <= 2X L^{B_1}} |M(t)| << L^{-A_2}` (line before
    (5.30)).  Under GRH the explicit formula gives this for any conductor
    `q <= x^{O(1)}` with room to spare (`sqrt(D) log^2(q(D+|t|)) << x L^{-A}`
    for `D ~ x`).
  Thus the Type II / major-arc estimate Prop. 5.3 plausibly extends to a
  **fixed high-conductor twist** `psi (mod K)`, `K <= x^{1/2}/(log x)^B`,
  assuming GRH, without new deep input.
- The obstruction appears instead in the **Type I reduction** (Section 2,
  (2.21)-(2.24)).  LWW replace the weighted prime sum by an average of
  `F_R(a+2)` over reduced residue classes `a (mod P)` using BV for `mu`,
  where `P` is the product of the auxiliary prime sets (`log P = x^{o(1)}`,
  `P ~ x^{o(1)}`).  With a twist `psi(p)` of conductor `K` (coprime to `P`),
  `psi` is not constant on a residue class mod `P`.  Including `K` in the
  average means summing BV over `K` classes (or over all `a (mod PK)` with
  weight `psi(a)`); the BV error term `x L^{-A}` is per progression, and
  summing over `K` classes costs a factor `K`, far larger than any log gain.
  Note `log(PK) = log K + x^{o(1)}`; for fixed `theta'<1/2`,
  `PK <= x^{1/2}/log^B` is still inside the BV modulus range, so the modulus
  size itself is fine; the issue is the `K` residues / absence of a
  character-weighted BV for `mu` in (3.1).
- Needed new ingredient: a **twisted BV for mu** with a Dirichlet character
  `psi (mod K)` of large conductor, e.g.
      sum_{q <= x^{1/2}/log^B} max_a |sum_{n<=x, n==a(q)} mu(n) psi(n)| ?
  or, more realistically, a BV that allows the character twist in the
  residue-class average without losing `K`.  Under GRH, individual
  `mu*psi` sums have square-root bounds, but BV averages over `q` (many
  moduli) and a uniform-in-conductor twist is not provided by (3.1).

Conclusion for route 1: the major-arc/Type II part is not the obstacle under
our GRH; the next hard point is a character-weighted (large-conductor) BV /
Type I averaging for `mu`.

### Route 2: diagonal linear form `Lambda(N - k y) mu(y)`

After the diagonal substitution `x = N - k y`, the inner twisted sum is
`mu(k) sum_{y<=N/k} Lambda(N - k y) mu(y)`, a linear form with coefficient `k`
and shift `N`:

- `k = 1`: `sum_y Lambda(N-y) mu(y) = sum_{n<N} Lambda(n) mu(N-n)` (after
  `n=N-y`), i.e. LWW's sum with shift `h = N` equal to the cutoff.  Remark 3
  of LWW states general `h_1 <= x` under Quasi-RH for Dirichlet L-functions
  (with GRH a theorem in our bookkeeping, Quasi-RH holds), but the details are
  not carried out, and the bound is only qualitative `o(x)`, not
  `x/log^A x`.  So even `k=1` is not yet quantitatively covered.
- `k >= 2` growing up to `N^{theta'}`: the prime variable `n = N - k y` runs
  through an arithmetic progression mod `k` (or the argument of `Lambda` has
  a growing multiplicative coefficient `k`).  This is outside the
  fixed-coefficient/fixed-shift theorems (OpenAI/Lichtman) and outside LWW's
  fixed-shift formulation; no uniformity in `k` is known.  Applying BV for
  `mu` to the `y`-sum (modulus `q` small) still leaves the prime variable
  masked by `mu(y)` and the coefficient `k` growing; cannot be reduced to
  LWW's `Lambda(n) mu(n+h)` form.
- The sum over `k <= N^{theta'}` with `max_a` and absolute values adds the
  same `max_a`/fourth-moment obstruction as in AC2.

Conclusion for route 2: `k=1` is qualitatively promised by LWW Remark 3
(under Quasi-RH/GRH) but lacks the log-power saving; `k>=2` with growing
coefficient is a genuinely new linear-form-in-primes problem (uniformity in
growing `k` and `N`), not covered by any current theorem.

## Character-weighted BV for `mu`: formulation, GRH status, literature

### What one would like

For the AP-restricted twisted sum `sum_{p<=x, p==a(K)} Lambda(p) mu(p+h)`
one would naturally insert Dirichlet characters `psi (mod K)` on the prime
variable and ask for a Mobius Bombieri--Vinogradov theorem strong enough to
absorb the twist in the Type I averaging of LWW (Section 2, (2.21)-(2.24)).
Two candidate statements:

(CBV-same)  `sum_{q<=Q} max_{(a,q)=1} |sum_{n<=y, n==a(q)} mu(n) psi(n)| <<_A x/(log x)^A`,
            uniformly in `psi (mod K)`;
(CBV-shift) the same with `mu(n) psi(n-h)` (a **shifted** character twist on
            the `mu` side, `h=2` or `h=N`).

### (CBV-same) is easy under GRH

For fixed `q` and `psi (mod K)`,
  max_a |sum_{n<=y, n==a(q)} mu(n)psi(n)|
    <= (1/phi(q)) sum_{chi mod q} |sum_{n<=y} mu(n)(psi chi)(n)|.
Under GRH for `L(s,psi chi)` (uniformly for conductors `qK <= x^{O(1)}`), the
explicit formula bound for the partial sums of `mu psi chi` gives
  `|sum_{n<=y} mu(n)(psi chi)(n)| << sqrt(y) log^2(K q y + 2)`
uniformly in `chi,psi`.  Therefore each `q` contributes `<< sqrt(x) log^2 x`,
and summing over `q <= x^{1/2}/(log x)^B` gives
  `<< x (log x)^{2-B}`;
choosing `B = A + 2` yields (CBV-same) for every `A > 0`, uniformly for
`K <= x^{O(1)}`.  So (CBV-same) is **not** an obstruction under GRH.

### (CBV-shift) does not follow

In LWW's `F(n) = mu(n+h)W(n+h)`, the character `psi` arising from the AP
restriction is on the prime variable `n`, while `mu` is evaluated at `n+h`.
After the change of variable `m = n+h`, the twist becomes `psi(m-h)`, a
**shifted** character on the `mu` side, not a Dirichlet character in `m`.
There is no multiplicativity / Euler product for `mu(m) psi(m-h)`; GRH for
Dirichlet L-functions does not bound its sums.  If instead one includes the
modulus `K` in the residue-class average over `a (mod P)` in (2.21)-(2.24),
the BV error `x L^{-A}` is multiplied by the number of `K` classes (or by
`K` in the worst case), which is much larger than any logarithmic gain.

### Literature check (OpenAlex / arXiv, 2026-12-15)

No character-weighted / large-conductor Mobius BV of the required form was
found.  Closest items:

- W. D. Banks, I. E. Shparlinski, "Sums with the Mobius function twisted by
  characters with powerful moduli", Trans. AMS 372 (2019): pointwise bounds
  for `mu(n)chi(n)` for characters with powerful conductor, not averaged over
  moduli and not a BV theorem.
- K. Halupczok, B. Suger, "Partial sums of the Mobius function in arithmetic
  progressions assuming GRH" (2013): explicit GRH bounds for fixed modulus `q`.
- X. Shao, J. Teravainen, "The Bombieri-Vinogradov theorem for nilsequences"
  (2021): BV with nilsequence twist, not a high-conductor Dirichlet twist.
- O. Klurman, A. P. Mangerel, J. Teravainen, "Multiplicative functions in
  short arithmetic progressions" (2023): short AP averages, not this BV.
- M. Cantarini, arXiv:2607.09110: weighted averages of the Mobius-twisted EH
  discrepancy (not a character-weighted BV).
- A 2026 Zenodo item (KenRui Lin, "Subexponential Prime-Modulus
  Bombieri-Vinogradov Bounds for Two-Point Chowla Correlations...") appeared
  in the search but is unvetted/preprint-only and not related to character
  twists; not used.

Conclusion: the AP/diagonal route through LWW needs either a **shifted-character
BV for `mu`** (not known, and not a consequence of GRH) or the diagonal
linear-form formulation `Lambda(N-ky)mu(y)` with growing `k` (route 2), which
avoids the character twist but leaves growing coefficient/shift uniformity
open.

## Quantification toward `x/log^A x`: where the loss comes from (Remark 2)

(Note: this section analyses LWW's original auxiliary-weight proof; for
fixed affine forms the final Hughes update below bypasses `W` entirely and
achieves `xL^{-1/2+eta}` / `xL^{-1+eta}`.  The same caveat applies to the
following two sections on `b`-packing and single-weight variance.)

Reading Section 5.3 and Proposition 2.3:

1. **With the auxiliary weight `W`, the bound is already log-power
   quantitative.**  Equation (5.33) proves, for every `A > 0`,
       sum_{x<p<=2x} (log p) mu(p+2) W(p+2) = O(x L^{-A}),
   where `L = log x`.  The proof uses Type I (Prop. 3.1), Type II
   (Prop. 4.2) and the major-arc Prop. 5.3, each stated with arbitrary
   `A > 0` and constants depending on `A, K, eps`.  So the circle-method
   estimates themselves are not what limits the saving.

2. **The loss appears when removing `W`.**  They average `b` independent
   weights `W_j` (`j = 1,...,b`) using Proposition 2.3:
       (1/x) sum_{x<p<=2x} log p
           | (1/b) sum_j W_j(p+2)/m_j - 1 |^2
             <= C_{K,eps}/b + o(1).                              (2.16)
   Cauchy--Schwarz then gives
       |sum mu(p+2) log p| <= x sqrt( C_{K,eps}/b + o(1) ) + O(x L^{-A}).
   To get `x L^{-A}` from the first term one needs `b ~ C_{K,eps} L^{2A}`;
   even to get `pi(x)/(log log x)^A = x/(L (log L)^A)` one needs
   `b ~ C_{K,eps} L^2 (log L)^{2A}`.

3. **Why `b` cannot be that large in this construction.**  The sets `P_{j,i}`
   are defined from intervals of `log log p`:
       P(a) = { p : exp(L^a) < p <= exp(2 L^a) },
   with `a` in the fixed window `(1/10, 1/5)` and `1/10 < a_{j,1} < ... < a_{j,K} < 1/5`.
   Two such prime sets are disjoint only if their `y = L^a` intervals
   `[L^a, 2 L^a]` are disjoint, i.e. `y` intervals of multiplicative ratio 2.
   Inside `y in [L^{0.1}, L^{0.2}]` there are at most
       O(log_2(L^{0.1})) = O(log L)
   disjoint ratio-2 intervals.  Since `K` is fixed (chosen from Prop. 4.2),
   this caps `b K << log L`, i.e. `b << log L = log log x`.
   Then `sqrt(C_{K,eps}/b) >= c / sqrt(log L)`, so (2.16) yields at best an
   `x / (log L)^{1/2} = x / (log log x)^{1/2}` saving from this bound, far
   from `x/L = x/log x` (let alone `x L^{-A}`).  Even the `Remark 2` target
   `pi(x)/(log log x)^A = x/(L (log L)^A)` would require
   `b >> L^2 (log L)^{2A}`, which this packing does not allow.

4. **Other error terms are harmless for log powers.**  The truncation error in
   `F - F_R` is `O(L/R!)` with `R = log L`, which is smaller than any
   `L^{-A}`; the BV error in (2.23) is `o(1)` from (3.1) and can be taken
   `L^{-A}` by choosing the BV exponent.  So the bottleneck is specifically
   the size of `b` / the second-moment averaging in Prop. 2.3.

5. **General shift `h <= x` (Remark 3).**  Only `h_1 = 2` is proved.  For
   growing `h`, the divisors `d | p+h` have `gcd(d,h)` restrictions and the
   Siegel--Walfisz step (6.4) uses constants depending on `h`; obtaining
   uniformity in `h <= x` would need the Quasi-RH/GRH input indicated in
   Remark 3 and a full reworking of Sections 2 and 6.  Even if made
   qualitative, the quantitative bottleneck (3) remains, and `h=N` would
   need the stronger `x/log^A x` saving.

**Bottom line for Remark 2**: the `x/log^A x` quantitative target is blocked
by the auxiliary-weight removal (2.16) and the packing limit `b << log log x`
on disjoint prime sets in the fixed exponent window (giving only
`x/(log log x)^{1/2}` from (2.16)), not by the circle-method
Type I/II/major-arc estimates.  The expected `pi(x)/(log log x)^A`
refinement likewise cannot come from merely enlarging `b`; it requires a
different derandomisation/removal of `W`, a concrete open subproblem.

## Can the `b`-packing bound be improved or bypassed?

(Historical analysis of LWW's `W`-based construction; see the Hughes update
above: the amplifier removes the need for `b` copies.)

The bound `b << log L` comes from the geometry of the prime sets
`P(a) = {p : exp(L^a) < p <= exp(2L^a)}` and the requirement that the
`bK` sets be pairwise disjoint.  Attempts to bypass it:

1. **Narrow the intervals (ratio `1+delta` instead of `2`).**  If `P(a)` uses
   `log p in [y, (1+delta)y]` (`y = L^a`), then `V_i = sum_{p in P(a)} 1/p ~ delta`.
   To fit `b ~ L^{2A}` disjoint intervals in `y` one needs
   `delta <= O(log L)/b ~ L^{-2A} log L`, i.e. `delta` polylogarithmic in `p`
   (`log p = y ~ L^a`).  The corresponding interval in `p` has relative length
   `delta y ~ L^{a-2A} log L = (log p)^{-2A+a+o(1)} o(1)`.
   Even under GRH, the best known prime-counting asymptotic in short intervals
   `[P, P+H]` requires `H >> sqrt(P) log^2 P` (relative length
   `P^{-1/2+o(1)} = exp(-y/2+o(y))`), vastly larger than any
   `(log P)^{-C}`.  So the prime sets `P(a)` cannot be made thin enough to
   pack `L^{2A}` disjoint ones; also `V_i ~ delta -> 0` invalidates the bounds
   in Prop. 2.3/5.3 which use `V_i ~ log 2`.

2. **Widen or shift the exponent window.**  The total multiplicative range of
   `y = L^a` for `a in (1/10, 1/5)` is `L^{1/10}`, so its logarithm is
   `(1/10) log L`.  The number of disjoint ratio-2 intervals is always
   `O(log L)`; allowing `a` anywhere in a fixed subinterval of `(0, 1)` gives
   only `O(log L)` still (the log of the range is `O(log L)`).  To get
   `b ~ L^{2A}` disjoint fixed-ratio intervals one would need the `y` range to
   be `exp(L^{2A})`, far outside any fixed exponent window (and outside the
   range where `L^a` is meaningful).

3. **Reuse the same prime sets for different `j`.**  Prop. 2.3 requires all
   `P_{j,i}` pairwise disjoint because the CRT product `P = prod_{j,i} prod_{p in P_{j,i}} p`
   and the divisor decompositions rely on coprimality/disjointness.  Reusing
   sets makes the weights `W_j` correlated, so the second moment in (2.16) no
   longer decays like `1/b`; independence (or at least pairwise independence)
   of the `b` copies is essential to the averaging argument.

4. **Derandomise the weight.**  The role of the `b` average is to replace the
   random weight `W(p+2)/m` by a deterministic `1`.  A single deterministic
   weight would need `|W(n)/m - 1|` small uniformly over all `n` (or at least
   on primes), which is impossible for weights built from divisibility
   indicators (`W(n)` can be `0` or `prod 1/V_i`); a different, deterministic
   cancellation mechanism (e.g. a sieve/moment method not requiring `b`
   independent copies) would be needed.

Conclusion: the `b << log L` cap is structural to this auxiliary-weight
construction (prime sparsity in very short multiplicative intervals + fixed
exponent range + independence requirement).  The quantitative target
`x/log^A x` cannot be reached by enlarging/tuning `b`; it needs a new
derandomisation/removal of the auxiliary weight `W`.

## Single-weight variance test (can `K` replace the `b` average?)

(For LWW's `W`; Hughes's amplifier avoids this weight completely.)

The weight is (2.13)
    W(n) = prod_{i=1}^K  rho^{omega_i(n)-1} omega_i(n)/V_i,
where `omega_i(n) = sum_{p in P_i} 1_{p|n}`, `V_i = sum_{p in P_i} 1/p = log 2 + o(1)`,
and `0 < rho < 1` is fixed.  Its residue mean is (2.14)
    m_W = 2^{K(rho-1)} + o(1).
So `W/m_W` has mean 1 over residues `a mod P`, and Prop. 2.3 bounds
`E[(W(a+2)/m_W - 1)^2] <= C_{K,rho}` for the single weight (`b=1`).

This variance does **not** become small when `K` grows; it grows exponentially:

- For a random residue `a mod P`, the events `p | a+2` (`p in P_i`) are
  independent with probability `1/p`.  Hence
      P(omega_i(a+2)=0) = prod_{p in P_i}(1 - 1/p) = exp(-V_i)(1+o(1)) = 1/2 + o(1).
  Therefore `W(a+2) = 0` as soon as some `omega_i=0`; this happens with
  probability `1 - prod_i P(omega_i >= 1) = 1 - (1/2+o(1))^K -> 1`.
- Since `E[W/m_W] = 1` while `W/m_W = 0` on almost all residues, the positive
  mass must be huge on the rare event that all `omega_i >= 1` (probability
  about `2^{-K}`); indeed `E[(W/m_W)^2]` is exponentially large in `K`
  (at least `~ 2^K` by Cauchy--Schwarz/Paley--Zygmund, and (2.15) gives
  `C_{K,rho}` growing with `K`).

Thus a single deterministic weight `W` cannot concentrate near 1; choosing
`K` larger makes the variance worse, not better.  Averaging `b` independent
copies is essential: the variance of `(1/b)sum_j W_j/m_j` is
`~ Var(W)/b`, so the error is `sqrt(C_{K,rho}/b)`, and to reach `L^{-2A}` one
would need `b >> C_{K,rho} L^{2A}` with `C_{K,rho}` already exponential in
`K`.  This rules out the "single-weight variance" bypass; the loss is
intrinsic to the rare-event structure of the auxiliary weight.

Where `W` enters: `W(n+2)` is the weight of `F(n)=mu(n+2)W(n+2)` in the
Vaughan decomposition Prop. 2.1; Type I (Prop. 3.1) uses only `|W| <= C^K`,
Type II (Prop. 4.2 / 5.3) uses `|F| <= W`; removing `W` is needed only to
convert the weighted theorem (5.33) into an unweighted statement about
`mu(p+2)`, and that removal is exactly where the `b`-average appears.

## Update: Hughes (arXiv:2612.15815v1, 9 Dec 2026) bypasses the auxiliary weight

A new preprint by Scott D. Hughes, "Two-point Chowla and multiplicative functions
at shifted primes" (copy in `refs/hughes/hughes_2612_15815.pdf`), directly
addresses the LWW quantitative bottleneck:

- **Theorem 1 (fixed affine forms, nonproportional):** for fixed
  `0 < eta < 1/2`, integers `a1,a2 >= 1`, `b1,b2` with `a1 b2 != a2 b1`, and
  multiplicative `f,g : N -> D` with `|f|,|g| <= 1` and
  `g(p) = -1` for all primes `p > exp(L^{1-eta})`,
      sum_{n<=x} g(a1 n + b1) f(a2 n + b2) <<_{eta,forms} x L^{-1/2+eta}.
- **Theorem 2:** if both factors are Mobius-type (Mobius/Liouville on large
  primes), the saving doubles:
      << x L^{-1+eta}.
- **Theorem 3 (prime-Mobius / Cramer model):** for fixed `a >= 1`, nonzero
  `nu`, any multiplicative `f` with `|f| <= 1`, and
  `L^{B0} <= w <= exp(L^{1/2})`,
      sum_{p<=x} (log p) f(a p + nu)
        = sum_{n<=x} Lambda_w(n) f(a n + nu) + O(x L^{-1/2+eta}).
  `Lambda_w(n) = prod_{q|n, q<=w} q/(q-1)` is the Cramer model sifted to `w`.
- **Corollary 10:** for fixed `nu != 0`,
      sum_{p<=x} mu(p+nu) << pi(x) L^{-1/2+eta},   sum_{p<=x} lambda(p+nu) << pi(x) L^{-1/2+eta}.
  Proposition 4 shows the `x/L` uniform-in-`f` lower barrier, so the exponent
  `1/2 - eta` cannot be improved uniformly in `f` by this approach.

**How it bypasses `W`:** the proof adapts the determinant/operator method of
LWW but replaces the `b`-copy averaging (and its packing limit) by an
**amplifier** that makes the shifted side bilinear, plus a tensor-product
moment bound; the determinant/operator construction treats every fixed shift
at once.  Remark 40 lists exactly what disappears from the LWW auxiliary
weight construction (ghost operators/damping/truncations), and Remark 41
explains where the exponent `1/2` comes from.  Remark 45 allows bounded
weights of fixed period (including Dirichlet characters of fixed modulus) and
archimedean twists `n^{iv}` with `|v| <= x L^{-2}`.  Remark 44 warns that the
implied constants and threshold for `x` depend on the forms/shift, so this is
**not** uniform in a growing shift or growing modulus.  A Lean 4.35
formalization (with explicit literature hypotheses) is archived at
`github.com/scottdhughes/chowla-shifted-primes-lean`.

**Impact on our twisted `EH_mu`:**
- The fixed-shift `Lambda x mu` quantitative saving is now at
  `x L^{-1/2+eta}` (Corollary 10), much stronger than LWW's `o(x)` and the
  expected `log log` saving; the fixed-shift W-removal bottleneck is solved
  (for a *fixed* exponent `1/2 - eta`, not for every `A`).
- Still missing for Huang--Li/Cantarini:
  1. saving `x L^{-A}` for **every** fixed `A` (Hughes has one exponent
     `1/2 - eta` or `1 - eta`; Remark 41 suggests improving past `1/2` in this
     implementation is not claimed and may not be a barrier, but arbitrary `A`
     is not proved);
  2. uniformity in **growing shift** `h = N` (Hughes's forms and constants
     depend on the fixed shift; Remark 44 explicitly cautions about growing
     residues/shifts);
  3. **growing modulus** arithmetic progressions `k <= N^{theta'}` uniformly
     in `k` and `max_a` (Remark 45 only allows bounded fixed period `Q`);
  4. the `max_a` and outer `k`-sum in twisted `EH_mu`.

## Dependence on the forms, shift and modulus in Hughes (step 1)

Reading Section 2 (proofs of Theorems 1-3) and Remarks 39/44/45:

1. **Parameters independent of the forms, but the proof normalises by them.**
   Remark 39: `c, eta, delta, K_0, A_0, E, B, C` are chosen before `x` and
   do not depend on `a1, a2, b1, b2, nu`; the forms only affect implied
   constants and the threshold for `x`.  The reductions use:
   - `x1 = a1 x + b1`, with the convention `log y1 ~ L/3` for dyadic blocks
     `y >= x1^{1/2}/2`; this requires `log a1 = O(1)` and `b1 = O(1)` in the
     scale of `x` (fixed forms);
   - character detection modulo `a2` with total coefficient mass at most
     `a2`;
   - the condition that no band prime divides `a1 a2 (a1 b2 - a2 b1)`.
   Thus the dependence on the forms is not merely in an unspecified constant:
   growing `a1,b1` shifts the logarithmic scale (`L -> L + log a1`) and breaks
   the dyadic/threshold comparisons, while growing `a2` multiplies the
   detection mass.  There is no effective rate for the threshold in the
   forms (constants are ineffective, Remark 46), so no uniform
   `h = N` statement follows.

2. **Remark 45 (fixed period `Q`).**  Splitting `n = Q m + r` gives forms
   `a_i Q m + a_i r + b_i` with determinant `Q(a1b2 - a2b1) != 0`; the
   theorem applies to these new forms with a smaller `epsilon`.  The proof's
   coefficient mass is now at most `a2 Q` and the threshold depends on `Q`.
   For fixed `Q` this is harmless, but for `Q = x^{theta'}` (our growing
   modulus `k <= N^{theta'}`) the coefficient mass loses at least a factor
   `Q` (and the forms have size `x^{theta'}`, no longer fixed), so the saving
   `x L^{-1/2+eta}` is destroyed.  Growing modulus is therefore not covered.

3. **Growing shift `h = N`.**  In our setting the shift enters as the constant
   term (`b2 = -N` etc) of size `x`; Hughes's fixed-form reductions
   (`x1 = a1x+b1`, `L` comparison, band-prime coprimality, fixed `a2` mass)
   all assume `a,b` are `O(1)`.  Even the qualitative LWW Remark 3 (h<=x under
   Quasi-RH) has no written uniformity, and Hughes's quantitative version
   does not remove this dependence.

Conclusion of step 1: **Hughes's method is intrinsically fixed-form**.  The
obstruction to growing shift/modulus is not just the exponent `1/2`; the
normalisation by `a1`/`a2` and the form-dependent threshold/constants block
any `h = N` or `k = x^{theta'}` application.  Getting uniformity in growing
coefficients would require a new reworking of the affine reductions and the
band-prime coprimality conditions, a separate research problem.

## Orientation obstruction: backward shift `mu(N-p)`

There is a second, structural mismatch between Hughes/LWW and our twisted
`EH_mu` average term `T_F(N) = sum_{x<N} Lambda(x) mu(N-x)` (or the diagonal
`sum_y Lambda(N-k y) mu(y)`):

- Hughes's forms are `g(a1 n + b1) f(a2 n + b2)` with **positive leading
  coefficients** and `f` evaluated on positive integers (terms with
  nonpositive argument are omitted).  Theorem 3 is `f(a p + nu)` with fixed
  nonzero integer `nu`; `p + nu` is eventually positive.
- In `T_F(N)` the prime variable is `p = x` and the Mobius argument is
  `N - p`, i.e. a **negative shift** `nu = -N` in `p + nu`; for `p < N` the
  argument is positive only because we are looking at the backward side of
  the shift, and `p + nu` is negative (hence omitted) for `p < N`.  Setting
  `y = N - x` makes the Mobius argument positive, but then the prime argument
  is `N - y`, an affine form with **negative leading coefficient**, again
  outside Hughes's hypotheses.
- LWW's Remark 3 (general positive shift `h_1 <= x`) concerns
  `Lambda(n) mu(n + h_1)`, not `Lambda(n) mu(N - n)`.  The symmetry
  `mu(-m) = mu(m)` is not part of the positive-integer Dirichlet series
  framework and does not convert the backward shift into a positive one.

Thus even apart from uniformity in growing `h`, the `k = 1` average term has
the wrong orientation relative to the existing LWW/Hughes theorems.  Any
application needs either a backward-shift version of the theorem (primes `p`
with `N - p` squarefree for `p < N`), or working with the diagonal linear
form `Lambda(N - k y) mu(y)` with growing coefficient `k`, which is the
positive-argument version but with growing coefficients.

Conclusion: for twisted `EH_mu` the Hughes/LWW line is blocked on **three**
independent fronts: (i) only one fixed log exponent (not `x log^{-A} x` for
all `A`), (ii) fixed forms/shift with no uniformity in growing `h` or
modulus `k`, and (iii) backward orientation of the average term.

## Lean 4.35 statement audit (checked from the public repository)

Fetched `scottdhughes/chowla-shifted-primes-lean@main` files `README.md`,
`docs/STATEMENTS.md`, and `src/MobDefs.lean` (saved in `refs/hughes/`).  The
formal statements confirm the fixed-form and orientation limitations exactly:

- `MobBody` (Theorem 1) quantifier order:
  `∀ η a1 a2 b1 b2, ... → ∃ C x0, ∀ x ≥ x0, ∀ f g, ...`
  i.e. `C` and the threshold `x0` depend on `η` and the **fixed forms**
  `a1,a2,b1,b2`; there is no uniformity as the forms grow with `x`.
- `atInt f m := if 0 < m then f m.toNat else 0`, implementing the paper's
  convention that terms at nonpositive integers are omitted.  Thus for our
  backward average term `mu(N - p)` with prime variable `p`, the shift
  `nu = -N` gives nonpositive argument for all `p < N` (the whole sum), and
  the formal theorem cannot apply; reversing the variable makes the prime
  form have negative leading coefficient, also excluded by `1 ≤ a1,a2`.
- The repository's `docs/STATEMENTS.md` lists 32 audited Lean terms
  (Theorems 1,2,3,5,7,12,36, Proposition 4, Corollaries 6,8,9,10,11,13,37)
  checking only Lean's three standard axioms with literature hypotheses
  explicitly stated.  A local full build was not attempted (needs Lean
  4.35 + its pinned Mathlib manifest and network); the excerpt confirms the
  printed statements match the formal ones.
- Its `docs/ERRATA-AND-DEVIATIONS.md` (saved as `refs/hughes/lean_ERRATA.md`)
  reports **0 errata** for the 15 main paper results and Lemma 19; three
  presentation deviations: (i) the formal proofs avoid Shiu's theorem,
  (ii) Bombieri--Vinogradov, Selberg's sieve and the fundamental lemma are
  proved inside the repo rather than assumed, (iii) the Lean kernels certify
  the formal statements under the eight listed literature hypotheses (the
  prose proofs were not translated line by line).  There is a one-point
  convention note for Corollary 8 (`p+nu=0` counted as `0^2+0^2` when `-nu`
  is prime, changing the count by at most 1); and an explicit `x>=2`
  hypothesis in `ArcsMS.SWIK` (Iwaniec--Kowalski (5.80) omits repeating
  `x>=2`).  No change affects the main statements used here (Theorems 1-3,
  Corollary 10), and the omission of nonpositive integer arguments is
  confirmed (matching the backward-shift obstruction above).

## How much uniformity in the forms could this method tolerate?

Even optimistically, the affine reductions in Hughes require the forms to be
small compared with `x`:

- The normalisation `x1 = a1 x + b1` changes `L = log x` by `log a1 + O(b1/x)`.
  For dyadic blocks `y >= x1^{1/2}/2` to preserve the large-prime threshold
  `exp(L^{1-eta})` and the `w`-range `w <= exp(L^{1/2})`, one needs
  `log a1 = o(L)` and `b1/x -> 0`.  More precisely, the proof compares
  `(log y1)^{1-eta}` with `L^{1-eta}`; a fixed `eta`-margin can absorb a
  polylogarithmic factor `a1 <= L^C` (giving `log a1 = C log L`), but not a
  constant-term shift `b1` of size comparable to `x`: for the shifted side
  `b1 = N` (our `h = N`) one has `x1 = a1 x + N` with `N` fixed at the same
  scale as the cutoff `x`, not `o(x)` relative to it inside the dyadic
  boxes.
- Character detection modulo `a2` costs factor `a2`; a modest polylog
  `a2 <= L^C` can be absorbed into `L^{-1/2+eta}` only if `C < eta` (so
  `C` must be tiny relative to the fixed saving exponent), while `a2` of
  power size `x^{theta'}` definitely cannot.  Fixed period `Q` in Remark 45
  has the same issue: coefficient mass `a2 Q` costs a factor `Q`, so only
  `Q <= L^{o(1)}` could conceivably be absorbed, and even then only if the
  form-dependent threshold permits.
- The backward shift `mu(N-p)` is not a uniformity issue at all: with
  `nu = -N`, the argument `p + nu` is nonpositive for the whole range
  `p < N`, and the formal `atInt` definition (`0` at nonpositive integers)
  makes every term vanish; reversing to `y = N-p` introduces a negative
  leading coefficient.

Thus even a best-case "uniform in polylogarithmically growing forms" upgrade
of Hughes/LWW would not reach our needs: `h = N` has shift/constant term of
size `x`, and `k <= N^{theta'}` has coefficient of power size.  One would
need uniformity in forms of polynomial size `x^delta`, far beyond the
normalisation `x1 = a1x+b1` and the character-mass loss `a2` in the method.

This closes the "can Hughes/LWW be pushed by better uniformity bookkeeping?"
question: no; a new method is required.

## Update: GRH makes the twisted mu-BV hurdle much weaker

GRH for all Dirichlet L-functions is a theorem in our programme (Alpoge 2026,
OpenAI ERH 2026).  For a fixed twist psi (mod K) with K<=x^{O(1)} and a
modulus q<=x^{O(1)}, orthogonality gives
    sum_{n<=y, n==a (q)} mu(n) psi(n)
      = (1/phi(q)) sum_{chi mod q} bar{chi}(a)
            sum_{n<=y} mu(n)(psi chi)(n).
For each character psi chi (reduced to primitive conductor <=Kq), GRH gives
the classical explicit-formula Mertens bound
    sup_{y<=x} |sum_{n<=y} mu(n) theta(n)| << sqrt(x) (log (K q x))^2
(with zero multiplicities handled by counting zeros with multiplicity;
principal characters via PNT/GRH and Euler factors at primes dividing Kq).
Taking absolute values in the character sum and dividing by phi(q) gives
    max_{(a,q)=1} sup_{y<=x} |sum_{n==a(q), n<=y} mu(n) psi(n)|
        << sqrt(x) (log(Kqx))^3
        << x / (log x)^A
for every fixed A>0, uniformly for q<=x^{O(1)} and K<=x^{O(1)}.
This is *much stronger* than the x/L^A BV-type bound used in LWW Type I
and covers the large-conductor twist psi (mod K), K<=N^{theta'}.

Caveats: the implied constant may be ineffective (Siegel/zero
exceptions are irrelevant under GRH); principal characters need the
elementary Euler-factor treatment at primes dividing Kq; the log power
depends only on divisor/zero-counting and not on A.  Thus the Type I
"twisted BV for mu" obstacle recorded earlier is not a real barrier once
GRH is available; the remaining adaptation is the major-arc / Type II
operator argument with fixed shift h and bands above Z.

## Finite growing-shift Goldbach probe

scripts/z_goldbach_shift_probe.py computes the k=1 growing-shift correlation
    C(N)=sum_{n<N} Lambda(n) mu(N-n)
via FFT convolution for even N<=200000.  Block diagnostics:
  N-block       mean|C|/N    rms(C)/sqrt(N)   max|C|/N
  1e3-5e3       0.0441        3.209            0.369
  5e3-2e4       0.0210        3.109            0.264
  2e4-5e4       0.0122        3.014            0.173
  5e4-1e5       0.00835       2.994            0.109
  1e5-2e5       0.00597       2.987            0.068
The rms(C)/sqrt(N) stays near 3.0 while mean|C|/N decays ~N^{-1/2}:
finite behavior consistent with square-root cancellation (GRH/Chowla scale),
but this is a diagnostic only, not a proof; it supports pursuing a
growing-shift bound C(N)=o(N) (any fixed log saving would already be enough
for positivity).

## Finite AC2 (q=1) zero-pair probe

scripts/ac2_zero_probe.py computes the first 250 zeta zero ordinates via
mpmath and evaluates the Lorentzian pair sum (x=1, q=1,a=1 analogue of KLM
F_q)
    F(T)=sum_{gamma_i,gamma_j<=T} 4/(4+(gamma_i-gamma_j)^2).
Outputs:
  Tcut   N(T)   F(T)      F(T)/T   F(T)/(N(T)log T)
   20      1      1.00     0.050    0.334
   40      6      8.50     0.213    0.384
   80     21     42.72     0.534    0.464
  120     38     89.85     0.749    0.494
  160     58    152.80     0.955    0.519
  200     79    224.14     1.121    0.536
The finite data show F(T) growing roughly linear in T (consistent with
the diagonal/main term, with small pair-correlation contribution) and
F/(N log T) around 0.5; this is only a q=1 diagnostic, not an averaged
max_a theorem.  It can be extended to primitive Dirichlet L-functions
once their zero ordinates are generated, but finite data cannot prove
AC2.
