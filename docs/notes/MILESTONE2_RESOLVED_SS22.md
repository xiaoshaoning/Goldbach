# Milestone 2 is already covered (up to weak form) by Sawin--Shusterman 2022

Important correction to earlier notes: Sawin--Shusterman, *On the Chowla and
twin primes conjectures over F_q[T]*, Ann. of Math. 196 (2022) (arXiv:1808.04001),
Theorem 1.7, treats **all moduli M** (no squarefree restriction):

> Theorem 1.7 (SS22). Fix eta>0. For an odd prime p and q=p^e with
>   q > p^2 e^2 (2/eta - 1)^2,
> for coprime M,a in F_q[T] and real X with X^{1-eta} >= |M|,
>   sum_{f in F_q[T]^+, |f|<=X, f==a mod M} mu(f) = o(X/|M|),
> with a power saving (as stated immediately after the theorem).

## Application to the t-adic residue sum

Take M=t^L and a a unit residue mod t^L (e.g. a=sR with R(0)=1 and
s in F_q^x), n=d, X=q^n.  The condition X^{1-eta} >= |M| becomes
    L <= (1-eta)n.
For L <= theta' n with theta'<1/2, choose eta=1-theta' (e.g. eta~0.522),
so factor (2/eta-1)^2 ~8.1.

The q-condition is satisfied by our main threshold q>75353 p^2:
q/p^2 = p^{e-2} > 75353; for p=3 this forces e>=13 and
3^{e-2}>9e^2 (and 9>8.1); for e<=12, 8.1e^2<=1171<75353<p^{e-2};
larger p/e only increase p^{e-2}.  Hence the hypothesis holds.

By SS22 Theorem 1.7, for any fixed q satisfying this (in particular the FF
main threshold), any theta'<1/2, there exists delta>0 (depending q,theta')
such that uniformly in d,L (L<=theta' d) and unit residues a mod t^L,
    |sum_{f in M_d, f==a mod t^L} mu(f)|
      <= C(q,theta') q^{(d-L)(1-delta)}
(up to the standard cumulative-degree difference; subtracting degrees <d
changes only a constant factor at the same power-saving scale).

Thus the **single-mu prime-power t^L phased L-infinity bound with a
positive power saving** (milestone 2 in weakened form) is **already a
theorem of Sawin--Shusterman 2022**, not open.

## What remains open

1. The **full square-root** saving delta->1/2 (with constant independent
   of L,d at fixed q) exceeds what SS22 Theorem 1.7 gives (delta depends
   on q,eta and is <1/2).  For repairing Lemma BC/dEH, however, any
   positive delta suffices.
2. The **product Lambda x mu / divisor-congruence** version:
   S_D(k)=sum_{h in M_D} Lambda(a+kh) mu(k(Q-h)).
   SS22 Theorem 1.7 bounds single mu in AP mod arbitrary M, including
   t^L, but not this product with Lambda and fixed-high-coefficient slice.
3. Mapping S_D(k) to a single SS AP sum would require controlling the
   fixed-high-coefficient (monic-x) slice and the divisor expansion; the
   affine-fibration recursion still loses q^s / requires joint (w,u)
   cancellation.
4. The v_t=1 part of the reciprocal slice needs separate handling, but
   it reduces to the same kind of arbitrary-modulus AP sum.

## Consequence for the project

The narrowest analytic target (milestone 2, single-mu prime-power) is
essentially **known**.  The genuinely open core is the **product
Lambda x mu analogue** (and the square-root refinement if the stronger
S2/UABS formulation is desired).  Literature/status notes claiming no
non-squarefree-modulus analogue should be corrected: SS22 covers
arbitrary moduli with a power saving under the stated q condition.
