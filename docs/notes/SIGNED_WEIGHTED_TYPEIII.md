# Signed weighted sum via Type I/II; FF parallel and absorption of log m

## 1. Exact cancellation of mu(k) with mu(f+h)

In the large-divisor part of the twin transfer:
    S2 = - sum_{k<=K} mu(k)
           sum_{f+h==0(k)} Lambda(f) mu(f+h) (log(f+h)-log k),
where K=N^{theta'} and f+h=k m. On squarefree f+h (otherwise mu=0) and
(k,m) coprime? Actually mu(f+h) mu(k)=mu(f+h) mu(k); squarefree f+h means
f+h=k m with μ(k)μ(m) nonzero only when (k,m)=1 and k,m squarefree; if
not squarefree μ product already 0. Then
    mu(k) mu(f+h) = mu(k)^2 mu(m) = mu(m)
(with value 0 on non-coprime/nonsquarefree consistent with mu).
Also log(f+h)-log k = log m. Therefore
    S2 = - sum_{k<=K} sum_{m<=N/k} mu(m) Lambda(k m - h) log m.
The external μ(k) disappears into μ(m); the remaining weight is log m
(with |log m| log(N)).

This is exactly the signed twin sum with an extra coefficient log m on the
cofactor m.

## 2. FF parallel: how the degree/log weight is handled there

In F_q[t], the analogous S2 is
    S2 = - sum_{deg k <= (1-theta)n} mu(k) [deg k - n]
           sum_{x==F(k),deg x<n} Lambda(x) mu(F-x)
      = - sum_k mu(k)(deg k - n) T_F(k).
The FF transfer bounds the inner discrepancy (FF-dEH_mu) directly with
q^n n^{-A} for arbitrary A; multiplying by |deg k-n|<=n is absorbed by
choosing the A in the hypothesis larger by 1.  Equivalently, the
pointwise FF Cor. 6.1 bound q^{(n-e)(1-c)} summed over k has exponential
saving q^{n(1-c(1-theta'))} which beats any n^A including degree weights.
Thus the log/degree weight is harmless in FF because the saving is
exponential in n (arbitrary n^{-A} available).

## 3. Z Type I/II handling of log m

Apply LWW weighted Vaughan decomposition to Lambda(km-h) with the extra
weight log m multiplying mu(m).  All LWW Type I/II coefficient hypotheses
allow |alpha_m| <= L^C R_Z(m) for some fixed C; |mu(m) log m| <= L
satisfies this with C=1.

The resulting Type I/II terms:
- Type I: coefficient mu(d), and μ(m) log m;
- Type II: determinant equation
      k m - d ell = h
  with weights mu(d) R_Z(d), c_V(ell), mu(m) log m, 1_{k<=K}.
The extra log m only increases divisor-size exponent C by 1; it does NOT
change the determinant structure or introduce a new lost log if the
LWW Type II engine (which gives XY L^{-A} for arbitrary A) is adapted to
the fixed shift/extra variable k.  The earlier separate "A2>1 for
twisted EH_mu" was an artifact of bounding S2 after already taking an
absolute EH_mu sum; doing Type I/II before absolute summation absorbs
log m into the coefficient class.

## 4. What remains

- The hard core is still the uniform-in-growing-k Type I/II estimate for
  the determinant equation km-dell=h with the four weights and k<=K
  (fixed-shift/weighted LWW Prop. 4.2 adaptation, Type I uniformity, and
  growing coefficient threshold).
- The log m weight is no longer a separate obstacle: Type I/II estimates
  with arbitrary A absorb it as in the FF proof.
- In FF the corresponding special step was solved by Frobenius/trace
  bounds (SS Cor. 6.1) producing exponential saving; over Z we rely on
  the LWW Type I/II arbitrary log saving, whose uniform growing-k
  adaptation is the remaining gap.

## 5. Conclusion

The signed weighted sum is naturally handled by the Type I/II determinant
decomposition; the prime-to-prime cancellation mu(k)mu(f+h)=mu(m) removes
mu(k), leaving log m, which fits the LWW coefficient class and causes no
extra log loss.  Thus if the fixed-shift weighted LWW Type II/Type I
engine is successfully adapted uniformly in k<=N^{theta'}, it yields
arbitrary fixed log saving and automatically meets the finite transfer
target (no need for A*=2 or weighted EH_mu separately).
