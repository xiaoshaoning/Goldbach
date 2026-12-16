# Route 3 attempt: divisor expansion of the FF boundary second moment

Goal: expand the uncentered second moment
    U = sum_{deg k=e, k squarefree, (k,F)=1} |T_F(k)|^2,
    T_F(k) = sum_{x monic, deg x<n, x==F mod k} Lambda(x) mu(F-x),
using the divisor identity Lambda(f) = -sum_{a|f} mu(a) deg a and look for a
factorisation or divisor-switching identity.  Outcome: no factorisation; the
obstruction is the same one recorded in COMMON_BLOCKER, now in exact form.
The attempt also exposed a convention/coprimality caveat in the proof of
Lemma BC (ff_goldbach_note.tex), recorded in section 3.

## 1. Exact expansion

For squarefree k with (k,F)=1 and x==F mod k, write F-x = kz with z monic
of degree d=n-e; the condition x monic is equivalent to F-kz monic.  Since
k is squarefree,
    mu(F-x) = mu(kz) = mu(k) mu(z) * 1_{(k,z)=1}
(and is 0 if z is not squarefree).  Therefore
    T_F(k) = mu(k) sum_{z monic deg d: F-kz monic, (k,z)=1}
                         Lambda(F-kz) mu(z).
Because mu(k)^2=1 for squarefree k,
    U = sum_{k in K_e} | sum_{z: x=F-kz monic, (k,z)=1}
                         Lambda(F-kz) mu(z) |^2.

Insert Lambda(F-kz) = -sum_{a | F-kz} mu(a) deg a:
    U = sum_{a,b} mu(a) deg a mu(b) deg b
        sum_{z1,z2} mu(z1) mu(z2)
        #{ k in K_e : a | F-k z1,  b | F-k z2,
                      F-k z_i monic,  (k,z_i)=1 }.
The k-sum is a divisor count of the simultaneous congruences
    k z1 == F (mod a),   k z2 == F (mod b),
with the coprimality and monicity constraints.  There is no sign on k
(only the squarefree indicator), so the divisor-switching identity
sum_{k|m} mu(k) deg k = -Lambda(m) cannot be applied to it.

Equivalently, expanding |T_F(k)|^2 directly:
    U = sum_{x1,x2 monic deg<n} Lambda(x1) Lambda(x2)
            mu(F-x1) mu(F-x2)
            #{ k in K_e : k | (F-x1), k | (x1-x2) }.
The inner count is a degree-e divisor count of gcd(F-x1, x1-x2), not a
multiplicative character sum; large-sieve methods control sums of |sum
Lambda|^2 with a diagonal main term, but here the mu(F-x_i) signs are
outside the k-sum and destroy the diagonal.

## 2. Why other orderings do not close it

- Expanding mu(F-x_i) is not possible (Mobius has no divisor expansion with
  a scalar weight; it is already the Mobius function).
- Replacing mu^2(k) by sum_{d^2|k} mu(d) still leaves |T_F(k)|^2 inside the
  d-sum, so no cancellation in d.
- Writing 1_{k|m} by additive characters leads to conductor k ~ q^{n/2}
  character sums; individual GRH/Weil bounds summed over q^e moduli lose the
  polynomial saving, and the mu signs on z1,z2 remain outside.
- Even the weaker first-moment target (F1) has the same absolute-value
  obstruction; divisor switching only handles the signed aggregate
  sum mu(k) C_0(F;k).

## 3. Caveat found in the boundary-lemma proof (Lemma BC)

While checking the dictionary T_F(k) <-> sum_z Lambda(F-kz) mu(z), the
following line in the proof of Lemma BC (ff_goldbach_note.tex, Step 2) needs
care: for x=F-kz with z monic degree d, x monic corresponds to the c0=1
slice g=Q-z monic in the proof (not the full sum over c0 in F_q^*), and
mu(F-x)=mu(kz) equals mu(k)mu(z) only when (k,z)=1.  Explicitly, for
F=t^2+1, k=t+1 over F_3[t]:
  - direct T_F(k) (monic x, mu(F-x)) = 0;
  - the unrestricted sum sum_{z in M_1} Lambda(F-kz) mu(z) = -1
    (the z=k term has F-x=k^2 non-squarefree, so mu(F-x)=0 while mu(z)!=0).
Thus the termwise equality T_F(k)=mu(k)sum_z Lambda(F-kz)mu(z) is false as
written (`ff_goldbach_note.tex` line ~625; see also `AOKI_FF.md` line 125),
and the all-c0 scalar sum in Lemma BC differs from the monic-x sum by the
c0!=1 slices.

This is a proof-presentation gap rather than a counterexample to the FF
theorem: in the slicing proof, each fixed c0 (in particular c0=1) obeys the
same Cor. 6.1 bound, so the monic-x restriction is harmless; the coprimality
(k,z)=1 can in principle be removed by inclusion-exclusion over divisors
a|k (writing z=aw and applying the lemma or a trivial bound depending on
deg a), but the resulting bookkeeping must be checked.  The numerical
tables in `ff_aoki_check.py` / `ff_universality.py` use the correct
mu(F-x) convention (lookup in the mu-table of kz), not mu(z).

## 4. Attempt to repair the Lemma BC coprimality restriction

Let W_all(k):=sum_{z in M_d: F-kz monic} Lambda(F-kz) mu(z), which is the sum
bounded by the slicing argument in Lemma BC (for the c0=1 slice; the c0!=1
slices are extra).  The actual quantity needed in Step 2 is
  W(k)=sum_{z in M_d: F-kz monic, (k,z)=1} Lambda(F-kz) mu(z),
and T_F(k)=mu(k) W(k).

1. Inclusion-exclusion over primes P|k:
   W(k)=sum_{a|k} mu(a) sum_{z: F-kz monic, a|z} Lambda(F-kz) mu(z).
   Writing z=a w gives weight mu(a w), not mu(w); on w divisible by a this
   weight is 0 while the substitution mu(a)mu(w) would be nonzero.  Iterating
   the coprimality condition for each prime of a produces divisor chains of
   length up to omega(k), with coefficient degree increasing at every step.
2. For a single prime P, exact recursion is possible:
   A(k):=W_all(k), B(k):=sum_{(P,z)=1} ...;
   A(k)=B(k)-B(kP) (since z=P w gives mu(Pw)=-mu(w)1_{P does not divide w}),
   hence B(k)=A(k)+A(kP)+... up to the terminal degree.
   Each A(kP^r) has coefficient degree e+r and variable degree d-r.  The
   slicing argument applies only while e+r <= theta' n (more precisely while
   (e+r)/(n-e-r) stays below alpha(1-c')); for larger r one must use the
   trivial bound, which at the boundary r~theta'n-e is q^{d-r}n and does
   not decrease enough to be absorbed into q^{d(1-c)} for all large n.
3. Iterating over all P|k multiplies these tails over omega(k); even the
   divisor count 2^{omega(k)} is subexponential in e, but the loss from the
   trivial tails is polynomial/exponential in the wrong direction.

Thus the inclusion-exclusion bookkeeping does **not** close cleanly with
the stated parameters.  In particular, we could not repair Lemma BC/Step 2
without either (a) a new bound for the coprime-restricted Lambda x mu sum,
(b) applying Cor. 6.1 to the linear form k(Q-g) whose constant term has
degree n (which requires D >= tilde delta n and fails for the chosen
tilde delta=0.99), or (c) modifying the transfer proof.  The paper's
ff_goldbach_note.tex now carries an explicit erratum remark (Remark
rem:bc-gap) and the PDF has been rebuilt, but the proof itself is NOT
repaired; its Theorem thm:dEH/Step 2 should be regarded as having this gap
until a repair is written out.

## 5. Coding probe (`scripts/lemma_bc_probe.py`)

Checks over F_3[t]:
- confirms the counterexample `F=t^2+1`, `k=t+1`: `T_F(k)=0`, `mu(k)=-1`,
  `sum_z Lambda(F-kz)mu(z)=-1`, so `mu(k)*sum_z=1 != T_F(k)`;
- verifies the exact single- and multi-prime recursion
      W(k) = sum_{r_P >= 0 for P|k} A(k * prod P^{r_P}),
      A(c) = sum_{w: F-cw monic} Lambda(F-cw) mu(w),
  truncated when deg(c)>n (variable degree <0), for sample F and k
  (including k=(t+1)(t+2), two primes);
- measures the tail with coefficient degree > n/2: it is nonzero in general
  (e.g. F=t^3+t^2+1, k=t+1, n=4: terms=3, tail absolute sum 3), so
  termwise truncation to the Lemma BC range does not bound W(k).
The expansion is exact but has a combinatorial number of terms and a
nonzero high-degree tail; no cancellation argument was found.

### Direct linear-form slices (bounded coding session, option 1)

The script also evaluates the alternative route that avoids factoring
`mu(k(Q-h))` into `mu(k)mu(Q-h)` and keeps the full linear form
`k(Q-h)` in the `mu`-factor.  Slices are
    S_D(F,k) = sum_{h in M_D} Lambda(a+kh) mu(k(Q-h)),  F=a+kQ,
with `D=0..n-e-1`; all slices sum to `T_F(k)`.
- `p=3, n=6, F=t^6, k=t+1`: `T_F(k)=8`,
  `S_D = -1,-1,0,1,9` for `D=0..4`; `|S_D|/q^D` at high `D` is `9/81=0.111`.
- `p=5, n=5, F=t^5, k=t+1`: `T_F(k)=1`,
  `S_D = -1,-2,12,-8` for `D=0..3`; `|S_D|/q^D` at high `D` is `8/125=0.064`.
So the high-`D` slices do show cancellation (`|S_D| << q^D`) but small `n`
does not test the asymptotic threshold; this is only consistency, not proof.

Parameter check for applying Cor. 6.1 to the linear form `k(Q-h)`:
its constant term `kQ` has degree `n`, so the `mu`-form threshold requires
`D >= delta' n`; for the trivial band `D<delta' n` to be absorbed by
`q^{d(1-c)}` with `d=n-e` and `e<=theta'n`, one needs
`delta' < 1-theta'` (approximately `1-theta'` as `c->0`).  Evaluating the
assembly formula for the dEH branch (common field-degree prefactor omitted,
`beta->0`, `epsilon->infty`, `alpha` just above `theta'/(1-theta')`):
- old choice `delta=0.99`: `min C = 6154.4` at `eta=0.02630`;
- direct choice `delta'=1-theta'`: `min C = 15009.3` at `eta=0.02630`;
- threshold factor `2.439`.
Since the old dEH branch constant is `<69500`, the direct route would push
it to about `169000`, exceeding the claimed `75353 p^2` threshold.  Choosing
`delta'` smaller worsens `2/delta'`; thus this route cannot preserve the
paper's constant with the current parameters.  It also still requires a
Cor. 6.1-type theorem for a linear form with constant-term degree `n`.

## 7. Scaling probe and average-over-k target (`lemma_bc_scaling.py`)

For `p=3` (`n<=8`) and `p=5` (`n<=7`), sampling 3 monic `F` at each `n` and
all squarefree `k` coprime to `F` with `1<=e<=floor(0.478 n)`, the script
compares the restricted sum `W(k)=T_F(k) mu(k)` with the unrestricted
`A(k)=sum_z Lambda(F-kz) mu(z)` by `rms/q^d` and the effective exponent
`c_eff = 1 - log_q(rms)/d`, where `d=n-e`.

Boundary rows (`e=floor(0.478 n)`):
- `F_3`: `(n,e,d)=(5,2,3),(6,2,4),(7,3,4),(8,3,5)` give
  `c_eff(W)=0.465,0.434,0.509,0.438` and `rms(W)/q^d` decreasing from
  `0.216` to `0.090`;
- `F_5`: `(5,2,3),(6,2,4),(7,3,4)` give `c_eff(W)=0.495,0.497,0.507`
  and `rms(W)/q^d` from `0.092` to `0.038`.
The unrestricted `A(k)` has nearly the same `c_eff` (e.g. `0.42,0.39,0.49`
for `F_3` n=6,7,8), so the coprimality restriction does not visibly worsen
the scaling.  At these tiny sizes `c_eff` saturates near `1/2`, consistent
with square-root cancellation `rms(W) ~ q^{d/2}` (evidence only).

Decomposition at the boundary (`n=8` for `p=3`, `n=7` for `p=5`, largest-|W|
modulus): slices `S_D` have `max_D |S_D|/q^D = 0.667` (`F_3`) and `0.800`
(`F_5`), and the prime-power series has negligible/visible high-degree tails
(`tail_abs(deg>n/2)=0,21` for `F_3`, `66,14` for `F_5`).  The slices still
cancel strongly even at small `n`.

The scaling suggests a concrete **average-over-k** reformulation instead of
the pointwise Lemma BC: if one proves the second moment
    sum_{deg k=e} |W(k)|^2 << q^{n + o(n)}   (e <= theta' n),
then Cauchy--Schwarz over the `~q^e` moduli gives
    sum_{deg k=e} |W(k)| <= q^{e/2} (sum_k |W(k)|^2)^{1/2}
                         << q^{(n+e)/2} = q^{n-(n-e)/2},
an exponential saving over `q^n` sufficient for Step 2 of Theorem dEH.
Numerically `rms(W)^2 ~ q^d`, so `sum_k |W(k)|^2 ~ q^e q^d = q^n`; this
target is consistent with the data.  Proving it is still a growing-modulus
second-moment estimate (closely related to the common blocker in
COMMON_BLOCKER.md), so it is a reformulated open target, not a proof.

### Diagonal/off-diagonal decomposition (`lemma_bc_second_moment.py`)

Writing `w(x)=Lambda(x)mu(F-x)` and expanding `W(k)^2` over pairs
`(x1,x2)` gives
    S2(F,e) = sum_{x1,x2} w(x1)w(x2)
              #{k in K_e : k | F-x1, k | F-x2},
so the diagonal is `diag=sum_x w(x)^2 #{k in K_e : k|F-x}` and the rest
is `off=S2-diag`.  The script computes `S2` directly, `diag`, and `off`
for `p=3` (`n=3..8`) and `p=5` (`n=3..7`), two `F` per `n`, at the
boundary degree `e=floor(0.478 n)`:
- `S2/q^n` stays `O(1)` across all rows (`0.012-0.819` for `F_3`,
  `0.029-0.621` for `F_5`), consistent with the target
  `S2 << q^{n+o(n)}`;
- `diag/q^n` is also `O(1)` (`0.032-1.162` for `F_3`, `0.048-0.811`
  for `F_5`), but `off/diag` is usually negative and comparable in size
  (`-0.86` to `+0.18`, mostly between `-0.3` and `-0.86`; e.g. `F_3`
  `n=8`: base `S2/q^n=0.343`, `diag/q^n=1.162`, `off/q^n=-0.819`,
  `off/diag=-0.70`);
- therefore a proof cannot discard the off-diagonal term: substantial
  pair cancellation is needed to bring `S2` down from `diag` to `q^n`.
This is diagnostic only; it narrows the second-moment target to showing
the off-diagonal pair sum is negative/controlled at scale `q^{n+o(n)}`.

### Off-diagonal grouping probe (`lemma_bc_offdiag_probe.py`)

Two finer decompositions of `off` at boundary `e=floor(0.478 n)`:
- **Per modulus `off_k=W(k)^2-sum_{x:k|F-x}w(x)^2`, split by `mu(k)`:** no
  uniform `mu(k)` sign.  For `F_3` `n=7`: `off(mu=+1)=-410`,
  `off(mu=-1)=-358`; for `F_3` `n=6`: `+406` vs `-316`; for `F_5`
  `n=6`: `-2796` vs `-2920`.  Most individual `off_k` are negative
  (`11/14`, `14/16`), but the sum can change sign (`F_3 n=6`).
- **Pair contributions grouped by `r=deg gcd(F-x1,F-x2)`** (small `n`,
  unordered pairs weighted by `2w1w2 * #{common degree-e k}`):
  contributions cancel **across different `r` classes**, not in one class
  (e.g. `F_3 n=6`: `r=2:+224`, `r=3:-176`, `r=4:+40`, `r=5:+2`;
  `F_5 n=4`: `r=1:-346`, `r=2:+96`, `r=3:+24`).
Thus there is no single sign class or single gcd-degree range to isolate;
an analytic proof needs cancellation across divisor-degree strata.  This
is diagnostic only and does not prove the estimate.

## 6. Status

Route 3 is closed as an algebraic route: no divisor identity for U was found,
and the exact expansion above isolates the growing-modulus prime-pair
divisor count.  The FF numerical evidence (B_e ~ c q^n, c order one, across
q=3,5 and multiple F) remains evidence only.  The Lemma BC/Step 2 caveat is
an unresolved proof gap, not merely a presentation issue; any use of
Theorem thm:dEH in the FF paper should note it until repaired.  The paper now
contains an explicit erratum remark and the rebuilt PDF flags the gap.
