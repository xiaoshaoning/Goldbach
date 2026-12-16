# Averaged S2/Off via Dirichlet characters and large-sieve/Kuznetsov

Target: for monic `F`, `deg F=n`, boundary modulus degree `e≈θ' n`,
\[
  S_2(F,e)=\sum_{\substack{k\ \text{monic sqfree}\\ \deg k=e,\ (k,F)=1}}
     |T_F(k)|^2,\qquad
  T_F(k)=\sum_{\substack{x\in M_{<n}\\ x\equiv F\ (k)}}\Lambda(x)\mu(F-x),
\]
prove `S_2(F,e)\le q^{n+o(n)}` (equivalently `Off` after subtracting the
diagonal `D`).

## 1. Character expansion

For squarefree `k` with `(k,F)=1`, orthogonality on `(A/k)^\times` gives
\[
  1_{x\equiv F\ (k)}
   =\frac{1}{\phi(k)}\sum_{\chi\bmod k}\overline{\chi(F)}\,\chi(x),
\]
where `\chi(x)=0` if `(x,k)>1`.  Put
\[
  w(x)=\Lambda(x)\mu(F-x),\qquad
  C_k(\chi)=\sum_{x\in M_{<n}} w(x)\chi(x).
\]
Then
\[
  T_F(k)=\frac{1}{\phi(k)}\sum_{\chi\bmod k}
           \overline{\chi(F)}\,C_k(\chi),
\]
and consequently
\[
  S_2(F,e)=\sum_{\deg k=e}\frac{1}{\phi(k)^2}
    \sum_{\chi,\psi\bmod k}
      \overline{\chi(F)}\psi(F)\,C_k(\chi)\overline{C_k(\psi)}.
\]
Splitting `\chi=\psi` (character-diagonal) and `\chi\ne\psi` (cross):
- Character-diagonal: by character orthogonality
  \[
    \sum_{\deg k=e}\frac{1}{\phi(k)^2}\sum_\chi |C_k(\chi)|^2
    = \sum_{\deg k=e}\frac{1}{\phi(k)}
       \sum_{a\in (A/k)^\times}
       \Bigl|\sum_{x\equiv a\ (k)} w(x)\Bigr|^2 .
  \]
  This is the average over all unit residue classes; if each twisted sum
  `C_k(\chi)` had size `O(q^{n/2+o(n)})` uniformly, the diagonal would be
  \[
    \ll \sum_{\deg k=e}\frac{\phi(k)\,q^{n+o(n)}}{\phi(k)^2}
    \ll q^{n+o(n)}\quad
    \Bigl(\sum_{\deg k=e}\phi(k)^{-1}=n^{O(1)}\Bigr),
  \]
  exactly the target scale.
- Character cross term: its trivial bound is
  `\#\{k\} q^{2e} q^n / q^{2e}=q^{n+e}`, too large; one needs cancellation
  in the double character sum over `\chi\ne\psi` (or orthogonality over
  the moduli `k`, i.e. a Kuznetsov/large-sieve input).

## 2. What is needed

Two new inputs would suffice:

**(TChar) Uniform twisted correlation.** For all monic squarefree `k`
of degree `e≈θ'n`, all `\chi\bmod k`, and all monic `F` of degree `n`,
\[
  |C_k(\chi)|=\Bigl|\sum_{x\in M_{<n}}\chi(x)\Lambda(x)\mu(F-x)\Bigr|
     \le q^{n/2+o(n)}.
\]
This is a **character-twisted `\Lambda\times\mu` shifted correlation**.
Sawin--Shusterman's polynomial-sequence/linear-forms theorems control
un-twisted forms `(\Lambda(a+kg),\mu(F-x))`; a multiplicative Dirichlet
twist `\chi(x)` is not a polynomial linear form and is not covered by
that theorem.

**(Cross) Character-cross large sieve.** The double sum over `\chi\ne\psi`
must cancel down to `q^{n+o(n)}`.  Standard large sieve controls
`\sum_k\sum_\chi |C_k(\chi)|^2` (diagonal/all residues) but not the
fixed-residue cross-character phase `\overline{\chi(F)}\psi(F)`.  A
function-field Kuznetsov/Petersson-type formula or a large-sieve bound
with the fixed phase `F` is required.

## 3. Historical analogy and obstruction

- In the integer setting, Kloosterman/Kuznetsov sums provide precisely
  this kind of cancellation over moduli/characters for shifted
  correlations; the diagonal is controlled by a large sieve and the
  off-diagonal by Kuznetsov.
- Over `F_q[t]`, an explicit Kuznetsov formula for this `\Lambda\times\mu`
  correlation is not available in our setup.  The character twist
  destroys the polynomial-linear-form structure needed for SS22 Cor. 6.1.
- Naive application of the FF large sieve gives only the all-residue
  bound `S_2^{all}≪q^{n+e}`, losing the factor `q^e`; the fixed class
  `F mod k` and the `\overline{\chi(F)}\psi(F)` phase are the obstruction.

## 4. What was checked

- The character-expansion identities are exact and formal.
- Existing finite data (`lemma_bc_second_moment.py`) show `S2/q^n=O(1)`
  for small `p=3,5`, consistent with `TChar`+cross cancellation, but no
  proof of `TChar` or cross cancellation was obtained.
- This route is therefore a clean **two-part sufficient target**:
  `(TChar)` + `(Cross)` ⇒ `S2≪q^{n+o(n)}`, sharper than the original
  pointwise Lemma BC but still requiring a genuinely new twisted
  large-sieve/Kuznetsov input.

## Finite-field TChar probe (`scripts/ff_tchar_probe.py`)

For `F=t^n+t^{n-1}+1`, irreducible `k` of degree `e≈n/2`, we computed
all characters of the cyclic group `(F_p[t]/k)^\times`, the Fourier
coefficients `C_k(chi)`, and `T_F(k)=weights[log(F mod k)]`:
- max `|C_k(chi)|/p^{n/2}`: `0.192, 1.222, 1.316` for
  `p=3,n=3,4,5`; `0.358, 1.105` for `p=5,n=3,4`;
- `|T_F(k)|/p^{(n-e)/2}`: `0.333, 0.333, 0.192` (p=3) and
  `0.400, 0.400` (p=5).

Thus finite data are consistent with `TChar` (`max |C| = O(q^{n/2})`,
ratios of order 1) and with the required fixed-residue scale
`q^{(n-e)/2}`.  The character-diagonal/cross split shows strong
cross-character cancellation in several cases (`diag` vs `cross`
e.g. `32.375` vs `-31.375` at `p=3,n=5,e=2`), confirming that cross
cancellation is essential and empirically present.

## Status / next attempt

The character route is now split cleanly:
1. prove the twisted correlation bound `TChar` (`C_k(chi)≤q^{n/2+o}`);
2. prove the cross-character large-sieve/Kuznetsov cancellation.
Neither is proved.  The finite probe supports both but also shows
cross terms can be large positive/negative (`diag=32.375,
cross=-31.375`), so a trivial Cauchy bound cannot work; genuine phase
cancellation over `chi ≠ psi` is required.

If this route stalls, fall back to the twin two-form slicing variant
(remove SS22 Thm 4.5 `epsilon,delta<1/alpha0` via fixed-`h` change of
variables) or to the independent Z-side Twin Type II / AC2 / residual
fixed-`q` problems.

## Extended TChar probe (step 1)

`ff_tchar_probe.py` extended to larger cases:
- `p=3,n=6,e=3`: `max|C|/q^{n/2}=2.455`,
  `|T_F|/q^{(n-e)/2}=0.770`, `diag=47.654`, `cross=-31.654`;
- `p=3,n=7,e=3`: `max|C|/q^{n/2}=2.532`,
  `|T_F|=0.111 q^{(n-e)/2}`, `diag=174.077`, `cross=-173.077`;
- `p=5,n=5,e=2`: `max|C|/q^{n/2}=1.645`,
  `|T_F|=0.716 q^{(n-e)/2}`, `diag=105.208`, `cross=-41.208`.
Thus `max|C|/q^{n/2}` is slowly growing in these small cases
(`1.32 -> 2.53` as `n=5 -> 7` at p=3) but still of moderate size;
finite data do not yet refute `TChar` or establish the exact growth.
Cross terms remain large and negative in the large-overlap cases,
confirming the necessity of phase cancellation.

## Twisted Vaughan/Weil attempt (step 2)

Using the FF identity `mu(f)=-sum_{d|f,d<f} mu(d)` (Möbius inversion of
`sum_{d|f}mu(d)=delta_{f=1}`) with a hyperbola split on `deg d` gives
bilinear decompositions of
`C_k(chi)=sum_x chi(x) Lambda(x) mu(F-x)`.
The multiplicative character gives factors `chi(c)` on divisors, and the
remaining inner sum is still a product/linear-form character sum with
conductor `deg k~n/2`.  Splitting does not remove the character twist nor
produce a form covered by SS22 Cor. 6.1; it merely reorganizes `C_k`
into twisted Type II/III sums.  No Weil/large-sieve bound for these
twisted bilinear sums was obtained.

## Cross-character cancellation attempt (step 3)

The cross term is `S2 - diag_char`, where
`diag_char=sum_k phi(k)^{-2} sum_chi |C_k(chi)|^2`
`=sum_k phi(k)^{-1} sum_{a mod k} |sum_{x==a}w(x)|^2`.
This is the all-residue energy minus the fixed-residue second moment.
Standard large sieve controls the all-residue energy; the fixed-residue
cross term requires a Kuznetsov/Petersson-type dual family or a
large-sieve inequality retaining the phase `bar chi(F) psi(F)`.  Finite
data show it is large and cancels only between positive/negative terms;
no proof obtained.

## Twin fallback check (step 4)

For the twin `FF-EH^h_mu` AP sum, `x==a mod k` and `mu(x+h)`.  Changing
`y=x+h` gives `y==a+h mod k`; writing `y=a+h+k g` reintroduces the
modulus degree `e` in the `mu` form `(a+h)+kg`.  Thus the SS22 Thm 4.5
constraint `tilde_eps,tilde_delta<1/alpha_0` is intrinsic to this AP
slicing; a naive change of variable does not remove it.  An alternative
would need to treat the congruence by characters/Fourier or a different
slicing entirely.

## Pivot options (step 5)

If `TChar`/cross stall, pivot to:
- Z-side Twin Type II weighted LWW/QY operator;
- AC2/OFF-CHAR pair correlation with sharp `T`;
- fixed-`q` residual fields (new argument needed);
- or return to twin analytic slicing only with a genuinely new
  character/Fourier treatment of the progression.

## Extended TChar scaling to n=9 (step 1)

`ff_tchar_probe.py` now includes:
- `p=3,n=8,e=3`: `max|C|/q^{n/2}=2.020`, `|T_F|=0.513 q^{(n-e)/2}`,
  `diag=464.077`, `cross=-400.077`;
- `p=3,n=9,e=3`: `max|C|/q^{n/2}=3.136`, `|T_F|=1.593 q^{(n-e)/2}`,
  `diag=2368.731`, `cross=-519.731`.
The max character coefficient ratio is growing slowly (`2.02 -> 3.14`)
rather than exploding exponentially; this remains compatible with
`q^{n/2+o(n)}` (a polynomial/log factor is allowed).  `|T_F|` also stays
within a small factor of `q^{(n-e)/2}`.  Cross terms are large negative
at n=9 (`-519` against `2369` diagonal), underscoring the need for
cross-character cancellation.

## Twisted L-function / Rankin--Selberg attempt (step 2)

`C_k(chi)=sum_x chi(x) Lambda(x) mu(F-x)` is a shifted convolution of a
Dirichlet-twisted von Mangoldt sequence and Möbius.  Function-field
L-functions satisfy RH, but RH controls individual L-function zeros, not
the shifted convolution with `mu(F-x)` and a conductor `deg k~n/2`.
Analogous integer literature (`TWISTED_MU_LITERATURE.md`) shows even
under GRH the uniform twisted/mu square-root scale is unavailable:
Davenport gives only `N/L^A`, Zhang/Baker--Harman have `q^{1/2}` losses,
and GRH does not provide uniform AP square-root bounds.  No new
Rankin--Selberg/Kuznetsov identity for this FF shifted convolution was
found.

## Exact cross-character large-sieve target (step 3)

The desired cross estimate is
\[
  \sum_{\deg k=e}\frac{1}{\phi(k)^2}
  \sum_{\chi\ne\psi\bmod k}\bar\chi(F)\psi(F)
  C_k(\chi)\overline{C_k(\psi)}
  \ll q^{n+o(n)}.
\]
Equivalently, `S2 - diag_char << q^{n+o(n)}`.  The finite single-`k`
data show cross terms of comparable size to diagonal with sign changes;
no pointwise Cauchy bound can control them.  A function-field
Kuznetsov/Petersson formula for characters with the fixed phase
`bar chi(F) psi(F)` is the missing dual object.  Summing over all
squarefree `k` of degree `e` in small finite fields would be the next
finite check of this inequality, but no proof is available.

## Decision point and fallback (steps 4-5)

`TChar`/cross remain plausible but unproved.  If the next focused attempt
does not produce a twisted-bilinear/Weil bound or a cross-character
large-sieve identity, pivot to independent fronts:
- Z-side Twin Type II weighted LWW/QY operator (`km-dl=h`, mu weights);
- AC2/OFF-CHAR pair correlation with sharp `T`;
- fixed-`q` residual 4515 fields (new idea required);
- twin analytic slicing only with a genuinely new Fourier/character
  treatment of the AP congruence.

## All-squarefree-k finite check (step 1)

`ff_cross_allk_probe.py` sums over ALL monic squarefree `k` of degree
`e` for generic `F=t^n+t^{n-1}+1` over `F_3`, without enumerating
characters: for each `k`,
`diag_char = (1/phi(k)) sum_{a unit} |sum_{x==a}w(x)|^2`,
`cross = |T_F(k)|^2 - diag_char`.

Observed:
```
p n e #k   S2/q^n   diag/q^n  cross/q^n  cross/S2
3 4 1  2    0.099     0.302     -0.204    -2.062
3 4 2  4    0.185     0.523     -0.338    -1.825
3 5 1  2    0.070     0.267     -0.198    -2.824
3 5 2  4    0.893     0.767      0.126     0.141
3 6 2  3    1.016     1.087     -0.070    -0.069
3 6 3 11    0.384     0.659     -0.274    -0.715
```
All `S2/q^n` are `O(1)` (max 1.016); `cross/q^n` is mostly negative
and smaller than or comparable to diagonal, and `cross/S2` is between
-2.8 and +0.14.  This supports the target decomposition and shows that
cross characters often produce strong negative cancellation; still no
proof.

## Twisted bilinear expansion (step 2)

Using the exact FF divisor identity
`Lambda(x) = -sum_{c|x} mu(c) deg c` gives
\[
  C_k(\chi) = -\sum_c \mu(c)\deg c\,\chi(c)
     \sum_{\deg y<n-\deg c} \chi(y)\mu(F-cy),
\]
with `c` restricted to `(c,k)=1` (otherwise `\chi(c)=0`).  This is a
twisted bilinear sum with conductor `deg k~n/2`; inner sum still has
multiplicative character `χ(y)` and shifted `μ(F-cy)`.  The character
twist destroys polynomial-linear-form structure, and summing over `c`
does not bound the inner sums by Weil/Deligne without a new twisted
large-sieve input.

## Kuznetsov/Petersson target (step 3)

The exact cross estimate is
\[
  \mathrm{Cross}=\sum_{\deg k=e}\frac1{\phi(k)^2}
   \sum_{\chi\ne\psi}\bar\chi(F)\psi(F)C_k(\chi)\overline{C_k(\psi)}
   \ll q^{n+o(n)}.
\]
Finite all-k data show Cross is often negative and at most ~0.3 q^n in
the tested range, but no dual family/formula for the fixed phase
`\bar\chi(F)\psi(F)` is known.  This remains the missing large-sieve/
Kuznetsov theorem.

## Decision: pivot to Z-side Twin Type II / AC2 (steps 4-5)

Since `TChar` and the cross large-sieve identity remain unproved after
the finite checks and twisted-bilinear analysis, the FF averaged-`S2`
route is on hold.  Pivot to independent fronts:
- Z-side Twin Type II: sign-preserving weighted LWW/QY operator for
  `km-dl=h` with Möbius weights, or minor-arc Kloosterman;
- AC2/OFF-CHAR: pair-correlation with sharp `T` / maximal bound;
- fallback fixed-`q` residual 4515 fields only with a new idea.
Maintenance: enforcers/Lean clean; commit locally; no push.
