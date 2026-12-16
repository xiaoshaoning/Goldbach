# Langlands/geometric counterpart of the AC2 zero-pair kernel

## What the AC2 object is on the Langlands side

A Dirichlet character `chi mod q` is a `GL_1` automorphic
representation / 1-dimensional Artin representation over `Q`.  Its
L-function `L(s,chi)` has local Hecke/Frobenius eigenvalues `chi(p)` at
finite primes and additive Euler factor at infinity; its analytic zeros
`rho=1/2+i gamma` are zeros of the L-function, not local Frobenius
eigenvalues.

The AC2 kernel
\[
  K_{ij}=\sum_{\gamma\in Z_i,\gamma'\in Z_j}
   \frac{4}{4+(\gamma-\gamma')^2}e^{iL(\gamma-\gamma')}
\]
is a **two-point spectral kernel of the family of GL1 L-functions**.
Under Langlands functoriality:
- a pair `(chi_i,chi_j)` spans the principal-series representation
  \[
  \pi_{i,j}=\operatorname{Ind}_{B}^{GL_2}(\chi_i,\chi_j)
  \]
  of `GL_2(A_Q)`, with standard L-function
  `L(s,pi_{i,j})=L(s,chi_i)L(s,chi_j)`;
- the tensor ratio `chi_i^{-1}chi_j` is the `GL_1` twist (the
  tensor-square Frobenius already represented in `C_{Z,q}`);
- the four-prime product congruence in the explicit formula is the local
  Hecke/Rankin--Selberg coefficient structure of `GL_2` principal series
  and its Rankin--Selberg convolution
  `L(s, pi_{i,j}\times pi_{k,l})`, whose local factors are products of
  four Dirichlet L-functions of character products.

Thus the natural Langlands counterpart of the AC2 off-diagonal fourth
moment is not a finite-field Frobenius cohomology, but a **relative
trace formula / Kuznetsov--Petersson spectral identity on `GL_2`** for
principal-series Eisenstein data, with the zero-pair kernel playing the
role of a two-point spectral test function.  The family symmetry is the
abelian `GL_1` family, whose Katz--Sarnak symmetry type is unitary
(`U(1)`); pairs/tensor products move to `GL_2` principal series.

## What plays the role of Frobenius weights/purity

- At finite `p`, local Frobenius eigenvalues are the Hecke characters
  `chi(p)` (already absorbed by `T_{p,chi}=chi(p)T_p`).
- Zeros `1/2+i gamma` and their pair correlation are analytic spectral
  data; their purity/repulsion would follow from **GRH** and the
  **Ratios/moment conjectures** or a Kuznetsov/relative trace formula,
  not from finite-field Frobenius purity.
- The function-field analogue is genuine: `GL_1` characters over `F_q[t]`
  have Frobenius eigenvalues and Deligne/Weil purity; Katz--Laumon and
  Sawin--Shusterman prove L-function/Mobius bounds geometrically.  Over
  `Q`, the corresponding `GL_1` Artin motives have no finite-field
  Frobenius trace; their zero statistics are governed by the conjectural
  automorphic spectral/relative trace formula.

## Closest known Langlands objects

1. **Rankin--Selberg method for GL2 principal series**:
   `L(s, Ind(chi_i,chi_j) x Ind(chi_k,chi_l))` factors into four GL1
   L-functions; the diagonal subtraction corresponds to removing the
   identity/constant term; the off-diagonal fourth moment is a
   Kuznetsov/relative trace formula spectral sum.
2. **Kuznetsov/Petersson trace formula on GL2**: the spectral side is a
   sum over GL2 automorphic forms/eigenvalues; the geometric side is a
   sum of Kloosterman sums.  Our product congruence `mr==ns mod q` is the
   toric/determinant condition on the geometric side; the missing
   necessary ingredient is a Kloosterman-fraction/relative-trace
   expansion, which the flat product phase does not provide.
3. **Relative trace formula for torus periods** (Waldspurger/Gross--Zagier/
   Jacquet--Rallis): natural home for determinant conditions, but the
   test function must encode the short log window and `Lambda` weights,
   and level-aspect `q<=x^{1-eps}` uniformity is unavailable.
4. **Katz--Sarnak symmetry / random matrix**: the family of `GL1`
   characters has unitary symmetry; pair-correlation predictions come
   from `U(N)`/GUE, but this is a model, not an arithmetic Frobenius
   theorem over `Q`.

## Verdict

The Langlands counterpart is:
\[
  \boxed{\text{Kuznetsov/relative-trace spectral identity for }GL_2
  \text{ principal series } \operatorname{Ind}(\chi_i,\chi_j)}
\]
together with the Rankin--Selberg factorization of four GL1 L-functions
and the `GL_1` Hecke/Frobenius eigenvalues `chi(p)`.

There is no known **finite Frobenius-weight cohomology over `Z`**
realizing this zero-pair kernel: over `Q`, the analog of Frobenius
eigenvalues at finite primes are Hecke eigenvalues, while zeros and their
pair correlation are analytic spectral data controlled (conjecturally)
by GRH and relative trace formulas, not by a finite-field Weil bound.
A genuine finite Frobenius-weight model would amount to a new geometric/
Langlands realization of Dirichlet L-function zeros over `Z` and would
imply major zero-correlation/GRH-level results.
