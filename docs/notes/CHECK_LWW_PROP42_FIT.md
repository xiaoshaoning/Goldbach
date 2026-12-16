# Checking LWW Type II engine (Prop. 4.2) for km - d ell = h

We read LWW §§4.1-4.3 (arXiv:2610.20242v2) to test a direct application to
our signed twin Type II equation.

## 1. What LWW Prop. 4.2 handles

LWW T3(F) (pair of prime sets P_i, products a,b of K primes from sets,
m,r in M-scale, n,s in N-scale) produces QY:
    QY = sum_{a,b} sum_{m,r,n,s}
         alpha_m alpha_r beta_n beta_s 1_{ mn+2/a = rs+2/b }.
After removing (a,b)>1 they replace the equality of fractions by
    b m n - a r s = 2(a-b)                              (4.12)
and compare QY with the major arc model QY^maj using the kernel
    H_{-2}(t;a,b) = (1/M_{-2}) sum_{t in M_{-2}} e_Y(t+2b-2a).
Prop. 4.2 proves QY - QY^maj << XY L^{-A} under:
  - M,N >= x^{1/5}, X=MN ~ x,
  - coefficients supported in dyadic intervals with
    |alpha_m| <= L^C R_Z(m), |beta_n| <= L^C R_Z(n);
  - weights a,b from auxiliary prime-band products.
The proof uses:
  - Cauchy-Schwarz reduction of T3 to QY (4.6)-(4.8);
  - removal of (a,b)>1;
  - major-arc rational approximation of 1_{mn+2 over a ...};
  - primitive-vector/SL2 matrix operators (Props 4.3-4.6), moments and
    congruence counts.

## 2. Comparison with our Type II term

Our weighted Vaughan on Lambda(km-h) produces
    sum_{k<=K, m, d>U, ell>V, km - d ell = h}
        mu(d)R_Z(d) c_V(ell)R_Z(ell) mu(m) R_Z(km-h) 1_{k<=K}.
Differences from LWW QY:

(i) **No auxiliary prime-band products a,b.**
    LWW's shift 2(a-b) and major-arc approximant depend on choosing
    a,b products from K prime sets; their Prop4.2 is designed for that
    setting.  Our shift is the fixed h (e.g. h=2), and there are no a,b:
    the equation is simply
        k m - d ell = h.
    Setting a=b=1 in (4.12) would force h=0, not our h.  One must redo the
    major-arc construction with fixed shift h (kernel H_h(t) without a,b)
    and check whether the primitive-vector/moment estimates in Props
    4.3-4.6 remain valid; this is not a direct citation.

(ii) **Weights on all four variables and coupling.**
    LWW has coefficients alpha_m,beta_n (two sequences) and sets r,s
    unweighted (bounded) after their prime-condition setup.  Our sum has
    arithmetic weights on all four variables: mu(d)R_Z(d), c_V(ell),
    mu(m), and R_Z(km-h), plus the cutoff 1_{k<=K}.  Although all are
    bounded by divisor-size functions L^{O(1)} R_Z, the roughness
    R_Z(km-h) couples k and m, and Möbius weights sit on both sides of the
    determinant; this does not literally match the coefficient hypotheses
    of Prop4.2.

(iii) **Scale/range mismatch for k support.**
    Prop4.2 requires M,N >= x^{1/5} for the two dyadic blocks.  In our
    sum, k can range from 1 to K=N^{theta'}; on a dyadic block k~M with
    M may be <=N^{1/5} (small k).  The range k<=N^{1/5} would need separate
    treatment (fixed modulus/small-k region).  For k>N^{1/5}, m~N/k>N^{4/5},
    so M,N conditions can be arranged, but the support 1_{k<=K} as a
    truncated coefficient and the coupling to m via km<=N must be
    incorporated.

(iv) **Type II shift divisor weights.**
    LWW T3 has weight c_V(r) on one factor of dr=n; our T3 has c_V(ell)
    on ell and mu(d) on d, with d>U, ell>V.  The Type II condition is the
    same product structure but the coefficients differ; Props 4.2-4.6 use
    only boundedness/roughness and Cauchy-Schwarz, so this may be the most
    adaptable part.

## 3. Conclusion of the check

LWW Prop. 4.2 is NOT directly applicable as a black box: it handles a
different determinant-type equation (auxiliary prime products and shift
2(a-b)) with only two coefficient sequences and no k-support/roughness
coupling.

However, the primitive-vector/SL2 moment framework in §§4.2-4.7 is
structurally suitable for the determinant equation km-d ell=h:
- the main missing adaptation is replacing the auxiliary a,b shift
  2(a-b) by fixed h and allowing Möbius/roughness weights on all four
  variables (plus support k<=K);
- if this modified Prop4.2 holds, the signed twin Type II term closes;
- the small-k range k<=N^{1/5} must be split off separately.

Next concrete work: attempt to redo LWW §4 for the simplified equation
km-d ell=h with fixed h, using the primitive-vector/matrix operators and
major-arc kernel H_h(t) without a,b, checking whether the moment estimates
require the extra a,b degree of freedom.  No proof yet.
