# Attempt to adapt Gou-Wang-Xu's discriminant-cohomology tail to Lemma BC / S2

Scope: bounded literature/analytic check of whether the long-divisor
cohomological method in Gou--Wang--Xu (arXiv:2611.18825, unvetted), Section 7,
can repair the Lemma BC coprime-restricted sum or prove the average
second-moment target `S2 << q^{n+o(n)}`.

## 1. What Gou--Wang--Xu actually do

For prime-pair/Goldbach sums `S_sigma = sum_{F in M_n} Lambda(F) Lambda(D+sigma F)`
(their notation `G=D+sigma F`), they:
1. Expand `Lambda(G)=-sum_{C|G} mu(C) deg C` and split at `K=floor(5n/6)`.
2. For `deg C<=K`, apply Sawin [Acta Math. 2024, Prop. 8.16 at level
   theta=5/6] to the inner `Lambda(F)` sum in `F == -sigma D mod C`:
       sum_{F==... mod C} Lambda(F) = q^n/phi(C) + O_q(q^{(n-j)(1-delta_q)}),
       delta_q = 1/2 - log_q(352 e).
3. For the long-divisor tail `j=deg C>K`, they use divisor switching on
   `Lambda(F)` and write `F=QZ`, `G=BC=D+sigma QZ`.  Fixing `B,Q`, solutions
   are parameterized by a single polynomial variable `w in F_q[T]_{<L}` with
   `L=j-k-(m-n)>=n/3`:
       C = u + QV,  Z = sigma(Bu-D)/Q + sigma BV,  V=V_0+w.
4. In this parameterization both Mobius factors `mu(C)` and `mu(Z)` become
   `mu(a_i w+b_i)` (`s=2`) with the determinant relation
   `a_1 b_2 - a_2 b_1 = D` and `(a_1a_2,D)=1`, `(a_1,b_1)=1`.
5. Their Proposition 7.2 proves vanishing of compactly supported cohomology
   of the squarefree/local-system locus for such affine families in a linear
   range (via Das--Howe inclusion--exclusion), and Proposition 7.3 turns it
   into the bound, for `w in F_q[T]_{<L}`,
       |sum_w prod_i mu(f_i(w))| <= 10^{L+2r+e+1} q^{3L/4+3}
   (`r=sum n_i`, `e=deg D`).  Together with the short-divisor estimate this
   yields their error `O_q(q^{23n/24})` for `q>10^{200}` (Theorems 1.5/1.6).

Key structural inputs: (a) Sawin's single-function `Lambda`-in-AP estimate
at level `theta=5/6`; (b) an affine **two-Mobius-form** family with a
determinant/resultant relation; (c) very large `q` to absorb the
`10^{O(n)}` Betti-bound constants.

## 2. Why it does not directly repair Lemma BC / S2

The actual boundary object is, for squarefree `k` with `(k,F)=1`,
    T_F(k) = mu(k) W(k),
    W(k) = sum_{z in M_d: F-kz monic, (k,z)=1} Lambda(F-kz) mu(z),
    d = n - deg k.
Equivalently, in the slice parameterization `z=Q-h`,
    S_D(k) = sum_{h in M_D} Lambda(a+kh) mu(k(Q-h)),
with `F=a+kQ`, `D<d`.

Attempts to put this into the Gou--Wang--Xu framework:
- **Expand Lambda(a+kh)** via `-sum_{c|a+kh} mu(c) deg c`.  Then
  `S_D = -sum_c mu(c) deg c sum_{h in M_D, c|a+kh} mu(Q-h)`.
  For `deg c <= D` (and `deg c <= theta D`), Sawin Thm. 1.1 (mu in AP over
  monic `h`) can bound the inner `mu(Q-h)` sum only after the leading
  coefficient/monicity restriction on `Q-h` is handled; `Q-h` is a **linear
  form with constant term of degree d>D** (`Q`, not a monic variable of
  degree D), and the condition `h` monic fixes the leading coefficient of
  `Q-h` at degree `D` (an affine hyperplane, not a full `M_D`).  Splitting
  by `D` and parameterizing `h` as an affine variable is possible, but the
  modulus condition `c|a+kh` is a congruence on `h`, not the determinant
  relation required by Gou--Wang--Xu; for `deg c>D` the congruence
  determines at most one monic `h`, so the inner sum has no cancellation,
  and summing over `c` reconstructs the original `Lambda` sum (no gain).
- **Apply Prop. 7.2 directly to `S_D`:** it applies to sums of products
  `prod_i mu(a_i w+b_i)` over a full polynomial affine space
  `w in F_q[T]_{<L}`.  `S_D` contains `Lambda(a+kh)` (not a product of
  `mu` linear forms) and `mu(k(Q-h))` (a product `mu(k)mu(Q-h)` only on
  `(k,Q-h)=1`); after expanding `Lambda`, the second factor is a μ-form but
  the first is a divisor sum `mu(c)` with the **divisibility constraint**
  `c|a+kh`, not an independent linear form sharing the same affine
  parameter in the determinant configuration.  Thus Prop. 7.2's
  cohomology vanishing does not apply to the `(c,h)` family as written.
- **Average second moment `S2(F,e)=sum_{deg k=e} W(k)^2`:** expanding
  `W(k)^2` gives the divisor count
  `#{k in K_e : k | gcd(F-x1,F-x2)}`; no linear-form determinant
  parameterization over a common `w` appears, and the outer sum is over
  the moduli `k` themselves, not over a cohomological family.

## 3. What could still be borrowed

- The **short-divisor** part of `S_D` (if one expands `Lambda`) is a
  sum of `mu(Q-h)` over an affine box with a modulus congruence; Sawin's
  `mu`-in-AP theorem (Thm 1.1) is of the right type for `deg c<=theta D`,
  provided the leading-coefficient/monicity slice is treated by a separate
  short-box estimate.  The **long-divisor** part cannot be controlled
  termwise (at most one `h` per `c`) and would require either a new
  cohomological argument for the constraint `c|a+kh` or a different
  divisor-switching direction.
- Gou--Wang--Xu's cohomology method is engineered for the **double-Mobius
  long-divisor tail of a prime pair** (`mu(C)mu(Z)` with `BC=D+sigma QZ`);
  our Lemma BC boundary is a **single `Lambda x mu` affine-box sum**.
  At fixed `q` near `75353p^2`, the `10^{O(n)}` Betti constants of Prop. 7.3
  are also far too large (their theorem only covers `q>10^{200}`).

## 4. Status

No adaptation to Lemma BC or `S2` is obtained; the cohomological tail
method closes a different (two-Mobius, determinant-relation) tail of the
FF prime-pair proof in the huge-field range.  Lemma BC and the average
second-moment target remain open.  Sawin's single-function estimates also
remain a potential input for the short-divisor/AP part only.
