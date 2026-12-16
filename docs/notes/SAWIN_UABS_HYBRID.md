# Combining Sawin 2024 with UABS / incidence homology

## 1. Important weakening of UABS

The square-root UABS target
    |S_D(k)| <= C(q) q^{D/2}
was invented for the exact S2<=n^C D/L-infinity formulation.  For repairing
Lemma BC and Theorem dEH Step 2, a much weaker pointwise power saving is
enough:
    (UABS-delta) |S_D(k)| <= C(q) q^{D(1-c0)}
for some fixed c0>0, uniformly in d.
Indeed summing over D and k gives
    sum_{deg k<=theta'n}|T_F(k)|
      <= C sum_{e<=theta'n} q^e sum_{D<d} q^{D(1-c0)}
      << q^{n-c0 d},
an exponential saving over q^n, enough to beat q^n/n^A.
Full square-root c0=1/2 is not needed for the paper; it was only needed
for the stronger S2<=n^C D/average formulation.

## 2. What Sawin 2024 supplies

Sawin (Acta Math. 2024, Thm 1.1) for **squarefree** modulus g of degree m:
    |sum_{f in M_n, f==a mod g} mu(f)|
      <= C(q,theta,delta) (q^{n-m})^{1-delta},
where m<=theta n, delta>0 depends only on q,theta,
    delta = 1/2 - log_q(e(1+theta)/(1-theta)).
At q>75353p² and theta~1/2, delta is a positive constant (~0.34 for p=3)
independent of n.  Via character orthogonality this is exactly a phased
L-infinity bound for the single-mu affine/residue sum, with a positive
power saving (not necessarily 1/2).

Thus Sawin supplies the **shape** of the needed power-saving bound for a
single squarefree modulus; the full square-root UABS is stronger than what
the FF proof needs.

## 3. Where combining with our machinery still stops

To get UABS-delta from Sawin + our incidence homology/affine fibration:

1. **Non-squarefree modulus t^L.** CORRECTION: Sawin-Shusterman
   Ann. Math. 2022 Theorem 1.7 DOES cover arbitrary moduli M (including
   t^L) with a positive power saving, under q>p^2 e^2 (2/eta-1)^2
   (satisfied by q>75353p^2).  Thus the single-mu prime-power bound is
   already known in weakened power-saving form; see
   MILESTONE2_RESOLVED_SS22.md.  The full square-root delta=1/2 and the
   product Lambda x mu remain open.
2. **Product Lambda x mu.** Our actual slice is
       S_D(k)=sum_h Lambda(a+kh) mu(k(Q-h)).
   Sawin's theorem bounds single mu sums (or single Lambda sums), not the
   product.  Expanding Lambda introduces a divisor congruence c|a+kh and
   a coprime condition (k,Q-h)=1; the variable polynomial Q-h is a
   fixed-high-coefficient affine box, not the full monic AP coset in
   Sawin's theorem.  Even a non-squarefree single-mu theorem does not
   automatically bound this product/divisor-weighted sum.
3. **Fixed-high slice.** Sawin bounds all monic f in M_n in a residue
   class mod g; our affine box fixes the high coefficients of Q-h and
   varies only low D coefficients (a t-adic congruence after reciprocal).
   The monic-slice/full-coset mismatch remains.

The affine-fibration recursion does not remove this: separate w-box
bounds sum to a factor q^s (losing the exponential saving), and separate
u-cancellation loses q^{(D-s)/2}; joint (w,u) cancellation is required.

## 4. Precise hybrid target (open)

A natural weakened theorem to aim for is:

**(Sawin--UABS-delta)** There exist c0>0 and C=C(q,theta') such that for
all n, monic F degree n, squarefree k degree e<=theta'n with (k,F)=1,
and all D<n-e,
    |sum_{h in M_D} Lambda(a+kh) mu(k(Q-h))|
      <= C q^{D(1-c0)}.

This implies Lemma BC/dEH (exponential saving) and hence repairs the FF
paper.  Its single-mu analogue (without Lambda/coprime) is the
prime-power t^L version of Sawin 2024; its product version is genuinely
stronger.  Sawin's squarefree theorem suggests the right shape and
amplification/cohomological method, but neither the non-squarefree
modulus nor the product/divisor-congruence extension is currently proved.
