# Literature check: twisted Möbius exponential sums

We followed the proposed next step: search historical bounds for
    S_mu(alpha;Y)=sum_{n<=Y} mu(n)e(alpha n)
and compare with what the T3W spectral representation needs.

## 1. Known classical bounds

- **Davenport (1937)**: for every A>0,
      max_{alpha in [0,1]} |S_mu(alpha;Y)| <<_A Y (log Y)^{-A}.
  This is uniform in alpha, with arbitrary fixed log saving, but only
  O(Y/L^A) pointwise—not square-root.
- **Hajela--Smith**: if all Dirichlet L(s,chi) mod l have no zeros in
  sigma>a, then
      max_alpha |S_mu(alpha;Y)| << Y^{(a+2)/3+eps}.
  Under GRH a=1/2 this is Y^{5/6+eps} (standard).
- **Baker--Harman**: improved conditional bounds using rational
  approximation alpha=a/q:
      S_mu(alpha;Y) << Y^a? + q^{1/2}(1+Y|alpha-a/q|)^{1/2}
  (exact exponents in the paper), and rational-frequency bounds via
  zero-density estimates.
- **Wei Zhang, arXiv:2204.04613v2 (2022)** "On an exponential sum related
  to the Möbius function": improves Baker--Harman for certain ranges;
  Theorem 1.1 gives max_alpha |S_mu(alpha;Y)| << Y^{b+eps}, where for
  zero-free exponent a in [1/2,4/7],
      b = 8a/(7a? ) ... (explicit formula in paper; under a=1/2 it is
      still >1/2; for a in [1/2,4/7] improves classical exponent).
  It relies on zero-density estimates and L-function information, not on
  a sheaf/trace-function bound for integer mu.
- **Fouvry--Shparlinski--Xi (arXiv:2610.28822)** (unvetted, 2026):
  short sums of Möbius over coefficient boxes in function fields; not
  integer additive twists.
- **OpenAI/LWW/Hughes (2026)**: fixed-shift μ×μ/Λ×μ correlations via
  determinant/amplifier methods; not uniform additive twists with growing
  denominator.

## 2. Why Davenport-type bounds are not enough

T3W=(1/M) sum_r Fhat_K(r) Ghat(r)* e(rh/M) with
  Fhat_K(theta)=sum_{k<=K,m} mu(m)logm e(theta k m),
  Ghat(theta)=sum_{d,ell} mu(d)cV(ell)W(d ell)e(theta d ell).
Applying Davenport to each fixed frequency could bound
  |S_mu(k theta; N/k)| << (N/k)L^{-A},
and summing over k<=K gives |Fhat_K(theta)| << N L^{-A+2}.
Similarly expansion of G can give |Ghat(theta)| << N L^{-C}.
But:
- pointwise bounds N/L^A are **much larger than sqrt(N)**;
- DFT/Parseval correlation of two sequences bounded in Fourier by N/L^A
  only gives N^2/L^{2A}, not N/L^A (Cauchy in frequency gives
  ||F||_2||G||_2 ~ N L^C, positive log power, not N/L^A);
- what is needed is either
  (i) a uniform square-root bound |Fhat_K(theta)| << sqrt(N)L^{-A}
      (for mu additive twists, equivalent to GRH-quality uniform in alpha;
      GRH gives only individual rational frequencies via AP, with q losses),
  or
  (ii) a **phase/spectral correlation** bound like Kuznetsov/DI for the
      integral of Fhat_K(theta)Ghat(-theta), not just pointwise size.

Davenport's unconditional uniform log-saving is thus a strong classical
result but insufficient for the product-correlation estimate.

## 3. Faithful reading of Wei Zhang's result

Zhang (2022) improves Baker--Harman conditional exponents using
zero-density estimates; under GRH it gives Y^{b+eps} with b>1/2 (in the
range around 3/5-5/6 depending on zero-free a), not sqrt(Y).  This
confirms that even under GRH the uniform twisted-mu problem is not known
at the square-root scale; denominator losses q^{1/2} appear in
Baker--Harman rational bounds.

## 4. Next concrete target

Either:
1. prove a spectral/Kuznetsov phase-correlation estimate for the product
   integral bypassing pointwise twisted-mu bounds (the DI/BFI route), or
2. prove a uniform square-root twisted-mu bound for rational
   alpha=a/q with q<=N^{theta'} under GRH (not available from GRH alone;
   Baker--Harman has q^{1/2} loss), or
3. accept Davenport pointwise bounds and find a different L2/Cauchy
   arrangement where N/L^A pointwise Fourier bounds suffice (currently
   loses N^{3/2} or N²).

No proof obtained; literature confirms the gap is genuine.

## 5. Finite probe of twisted Möbius exponential sums

scripts/twisted_mu_exp_probe.py computes for Y=5000 (nonzero mu count 3042),
primes q=5..37:
    max_{a mod q} |sum_{n<=Y} mu(n) e(a n/q)|,
    rms_a |sum mu(n) e(a n/q)|.
Outputs:
  q    max|S|   rms|S|   max/sqrtY   max/sqrt(qY)
  5     29.78     23.00     0.42       0.19
  7     53.53     34.66     0.76       0.29
 11     66.51     36.08     0.94       0.28
 13     62.49     47.81     0.88       0.25
 17    102.61     58.89     1.45       0.35
 19     80.80     54.83     1.14       0.26
 23     78.73     47.23     1.11       0.23
 29     99.64     49.44     1.41       0.26
 31    103.25     52.35     1.46       0.26
 37    104.52     58.73     1.48       0.24
Observations (finite diagnostic only):
- max|S| stays of order sqrt(Y) (0.42-1.48 sqrtY), far below the
  GRH/Gauss-sum triangle sqrt(qY) (ratio 0.19-0.35).
- RMS over a is also 0.33-0.83 sqrtY, consistent with random square-root
  Fourier coefficients and not with sqrt(qY) growth.
- This suggests that the q^{1/2} loss in the Gauss-sum/character triangle
  is a proof artifact in practice and that an averaged/large-sieve
  character argument might recover square-root behavior; but finite data
  cannot prove uniformity q<=N^{theta'}.
