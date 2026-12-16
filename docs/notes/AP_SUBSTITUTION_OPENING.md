# AP substitution: progress on obstacle 4 and remaining uniformity/log-power gaps

We examine obstacle 4 (1/k normalization under character orthogonality and
N^{theta'/2} large-sieve loss) in the twin twisted EH_mu target.

## 1. Direct AP substitution removes the 1/k normalization for fixed k,a

For fixed modulus k and residue a mod k, write n=a+k m. Then
    Lambda(n) mu(n+h) = Lambda(a+k m) mu(a+h+k m),
a pair of nonproportional integer affine forms in m:
    a1=k, b1=a;  a2=k, b2=a+h;  a1 b2 - a2 b1 = k h != 0.
The variable m runs up to about N/k (number of terms ~N/k, values ~N).

The fixed-form two-point results (Hughes/LWW/OpenAI) apply for each FIXED
k,a,h and give a bound relative to the progression length:
    |sum_{m<=N/k} Lambda(k m+a) mu(k m+a+h)| << (N/k) (log N)^{-c}
(up to prime-power contributions negligible), with c=1/2-eta in
Hughes/LWW and a fixed absolute exponent in OpenAI two-point.

Summing over k<=K=N^{theta'} then gives
    sum_{k<=K} (N/k) (log N)^{-c} << N (log K) (log N)^{-c},
with NO N^{theta'} loss and NO 1/k normalization loss.  The character
orthogonality factor 1/phi(k) is automatically respected by working directly
in the progression variable m; the ordinary large-sieve N^{theta'/2} loss is
not present in this per-progression formulation.

Thus the normalization part of obstacle 4 can be resolved conditionally on
uniformity in k,a.

## 2. Remaining obstructions after this substitution

(1) Uniformity in growing k and a.
    The Hughes/LWW/OpenAI theorems are stated for fixed forms/period; the
    implied constants depend on k,a,h.  Remark 45 of Hughes says a bounded
    weight of fixed period Q reduces to splitting into classes and applying
    the fixed-form theorem; constants depend on Q, and the threshold in the
    variable m depends on exp((log Q)^A)-type quantities.  For k up to
    N^{theta'} and all a<k, no uniform bound is available.  This is the
    same growing-coefficient cap (A>=1000, optimistic A>22; moduli/period
    cap log Q <= O((log X)^{15/A}) in the OpenAI/LWW block comparison).
    Uniformity in a mod k also covers max_a; a non-uniform constant would
    give no useful max_a bound.

(2) Arbitrary logarithmic saving.
    The twisted EH_mu target needs
        << N / (log N)^A   for every fixed A>0.
    Current fixed-form results give only a FIXED logarithmic exponent:
    - Hughes/LWW: Lambda*mu saving L^{-1/2+eta} (or mu*mu L^{-1+eta});
    - OpenAI two-point: L^{-c} with an absolute c>0 depending on the
      bounded-independence parameters (c ~ 1/(6 W delta A), A>=1000, very
      small).
    None yields arbitrary A.  One would need either a method whose log
    exponent can be made arbitrarily large, or an amplification/tensor-power
    iteration that boosts a fixed log saving to arbitrary log saving without
    losing in the modulus/forms.  The error in EH summation over k adds only
    log K, so a saving L^{-c} with c>1 would handle all A=1?  No: to beat
    N/L^A for arbitrary A one needs c>A+1; a single absolute c cannot.

(3) The average term / main term for each progression.
    The fixed-form theorem gives correlation sum, not the difference from
    (1/phi(k)) sum_n Lambda(n)mu(n+h) required by EH_mu.  The average term
    needs the k=1 fixed-shift sum (also only fixed-form saving L^{-c}, not
    arbitrary A); subtracting does not change the log exponent.

(4) Growing shift for Goldbach.
    For n=N-km, the forms are m and N-km; the constant N grows and the
    shift/coefficient cap fails even for k=1 (OpenAI/Hughes sub-polynomial
    shift requirement log h<3(log X)^{1/A}).  Twin with fixed h is the
    easier case handled by the AP substitution above.

## 3. Conclusion

AP substitution solves the 1/k / large-sieve normalization issue in
principle: summing over progressions loses only log K, not N^{theta'}.
What remains is:
  - uniform fixed-form two-point estimate in growing modulus k<=N^{theta'}
    and all residues a mod k (max_a), and
  - arbitrary log-power saving (all A), not just one fixed exponent;
  - growing shift h=N for the Goldbach diagonal case.
No current theorem supplies these; they are the refined form of the twisted
EH_mu gap.
