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
