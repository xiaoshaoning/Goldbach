# Diophantine input needed for almost-periodic shell coherence

The shell kernel is a finite exponential sum
\[
 K_{\rm shell}(L)=\sum_p w_p e^{iLd_p},
 \qquad d_p=\gamma_p-\delta_p,\quad L=\log x.
\]
Its frequencies are real differences of zero ordinates.  Finite numerical
optimization finds shell energy maxima close to Ddiag for L<=10^4, but
Kronecker density allows alignment of many phases at astronomical L,
approaching the coherent ceiling
\[
 \sum_p w_p,\qquad
 D_{\rm coh}/D_{\rm diag}=64.7,\ 124.6,\ 235.1
\]
for shells (0.5,1], (1,2], (2,4] at q=43,T=100.

A uniform-in-L bound `D_shell(L)<<Ddiag` is therefore false for fixed
zero sets unless the frequencies have rational relations; a proof must use
either:

1. a **Diophantine lower bound** on linear combinations of zero ordinates,
   e.g. for nonzero integer vector `k` and integer `m` with
   `max |k_j| <= L`, a bound
   \[
     \left|\sum_j k_j\gamma_j - 2\pi m\right|
       \ge \exp(-C(\log L+\log q+\log T)^A)
   \]
   (or a suitable inhomogeneous version), which would limit how early and
   how strongly the orbit can align; or
2. a **quantitative equidistribution/discrepancy estimate** for the
   frequency orbit on the relevant torus, strong enough for the shell
   energy average over the AC2 range; or
3. direct arithmetic input (explicit formula/Type III) controlling the
   zero-pair sums without going through L-equidistribution.

What x^eps room means:
- If an alignment occurs only at `L >= L0(q,T)`, then
  `x^eps = exp(eps L)` can absorb the coherent amplitude once
  `L >= log Dcoh / eps`.
- In the AC2 range `T>=x^eps=e^{eps L}` and `q<=x^{1-eps}=e^{(1-eps)L}`,
  the number of zero frequencies grows like `T log(qT)` which is itself
  exponential in `L`; a Dirichlet/Diophantine alignment estimate with
  constants depending on q,T could easily require L far larger than the
  given x, but proving that requires explicit Diophantine bounds on zero
  ordinates.
- No such bounds follow from GRH, zero counts, or current pair-correlation
  theorems; zero ordinates are not known to satisfy any quantitative
  algebraic independence.

Thus the almost-periodic ceiling adds a new independent analytic
obstruction: a Diophantine/equidistribution theorem for linear
combinations of Dirichlet L-zero ordinates.  Without it, finite-L
equidistribution cannot establish a uniform-in-x AC2 bound.
