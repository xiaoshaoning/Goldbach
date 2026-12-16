# Adding divided powers, spectral zeros, and growing-q compression for AC2

This note attempts the three extensions identified after applying the
Z-side correspondence to AC2 off-diagonal energy.

## 1. Divided-power/symmetric sector for prime powers and Lambda weights

The exterior model `Lambda^*(V)` has generators `e_p` with `T_p^2=0`,
so it only sees squarefree integers.  To represent higher prime powers
and `Lambda(p^k)` one must pass to a divided-power/symmetric bicomplex.

For each prime `p` introduce divided-power generators `e_{p,r}`
(`r>=1`) with:
\[
  T_{p,r} T_{p,r'}=\binom{r+r'}{r}\,T_{p,r+r'} ,
\]
and define the prime-power suspension `T_{p,r}([m])= [m p^r]` on
prime-to-`p` part, with `T_{p,r}` annihilating `m` if `p|m` only for
exterior squarefree; in divided powers, repeated suspensions are
allowed.  The grading `D` extends by
`D(T_{p,r}U)=p^r T_{p,r}D(U)`, and the twisted crosscut becomes
\[
  \rho_{s,\chi}(T_{p,r}U)
    =\frac{\chi(p)^r}{p^{rs}}\,\rho_{s,\chi}(U).
\]
Then the local Euler factor is represented by the full geometric
series
\[
  V_\chi=\prod_{p}\left(\sum_{r\ge0}\chi(p)^r e_{p,r}\right),
  \qquad
  \rho_{s,\chi}(V_\chi)
   =\prod_p (1-\chi(p)p^{-s})^{-1}
   =L(s,\chi),
\]
and its logarithm produces `Lambda(p^r)\chi(p)^r p^{-rs}`, recovering
the prime-power/Lambda coefficients in the explicit formula.

What this gives: an exact algebraic divided-power receptacle for all
prime powers and `Lambda` weights, including the local Frobenius/Euler
factor and the formal `L'/L` prime-power expansion.

What it does not give:
- finite rank or small Betti: `Gamma^*(V)` is infinite-rank in the
  symmetric/divided-power direction;
- a purity/weight theorem or Weil bound;
- the additive zero-pair/Hermitian kernel needed for AC2;
- uniform control in growing modulus `q`.

## 2. Spectral zero complex with Frobenius eigenvalues

Define a formal spectral two-term complex
\[
  C_{\rm spec}^{0}
   =\{\text{test functions } h\text{ on zeros}\},\qquad
  C_{\rm spec}^{1}
   =\bigoplus_{\chi}\bigoplus_{\gamma\in Z_\chi}\mathbb C\,u_{\gamma},
\]
with differential `d h = sum_\chi sum_\gamma h(\gamma) u_{\gamma}` (or
the dual evaluation complex).  The Frobenius/exponential operator is
\[
  \mathcal F_L u_{\gamma,\chi}=e^{iL\gamma}u_{\gamma,\chi}.
\]
The AC2 kernel is the off-diagonal block of the Hermitian tensor-square
operator on `C_spec^1 \otimes \overline{C_spec^1}`:
\[
  K_{ij}=\sum_{\gamma\in Z_i,\gamma'\in Z_j}
   \frac{4}{4+(\gamma-\gamma')^2}
   e^{iL(\gamma-\gamma')}.
\]
Formally, `||K_off||_F^2` is the squared Hilbert–Schmidt norm of the
off-diagonal block of `F_L` paired with the Lorentzian kernel; the
spectral complex explains the algebraic structure of the operator.

But the complex is **not finite**, and its cohomology depends on exact
zero locations.  To prove `||K_off||_F^2 << T^2 log^C(qT)` one needs:
- an explicit formula/large-sieve control of the zero-pair eigenvalues;
- a zero-repulsion/Hodge-weight bound at the Lorentzian kernel scale;
- uniformity in `q<=x^{1-eps}`.
None of these follows from the formal spectral complex; it is only a
bookkeeping model for the zero-pair kernel.

## 3. Growing-q compression / small-model attempt

Taking the direct sum over all q<=Q of `C_{Z,q}` (and its tensor-square
spectral extension) gives total dimension
\[
  \sum_{q\le Q}\phi(q)^2 \asymp Q^3,
\]
and character labels are not shared across different moduli; the
compositum cyclotomic field has degree `exp(cQ)` in the worst case.
Any compression must therefore use:
- restriction to common divisors/conductors (only partial symmetry);
- averaging over q (turns product congruences into divisor counts);
- or a small-model/Hodge bound that kills most character pairs.
None of these is available.  In particular, a finite model whose size
is polynomial in `log Q, T` would be a major new representation-stability/
cohomology theorem (analogous to `T2` bounded-conductor phenomena on the
FF side), and no such compression exists in the current correspondence.

## Verdict

- Divided-power sector: can be constructed algebraically and recovers
  prime-power Euler factors/Lambda formally, but is infinite-rank and
  supplies no purity/bound.
- Spectral zero complex: formalizes the zero-pair Frobenius kernel, but
  the analytic zero-repulsion/Weil estimate remains exactly the open
  input.
- Growing-q compression: direct dimension `~Q^3`; no small model or
  uniform bound exists.

Thus the three proposed extensions are **constructible as algebraic
bookkeeping objects**, but none yields the missing AC2 analytic bound.
The gap remains the zero-pair/off-diagonal fourth moment bound
`||K_off||_F^2 << T^2 log^C(qT)` uniformly in `q<=x^{1-eps}`.
