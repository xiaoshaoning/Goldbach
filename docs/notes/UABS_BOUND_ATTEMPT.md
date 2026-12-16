# Attempt to bound the uniform t-adic residue / UABS constant as d,L -> infinity

We try to prove a bound of the form
    |a_d(r)| <= C(q) q^{(d-L)/2}     (uniform in d, L~d/2)
for the residue sums modulo t^L, or more generally a polynomial-in-d
relaxation
    |a_d(r)| <= d^C q^{(d-L)/2},     C fixed,
which would still suffice for UABS/Theorem dEH (the q^{-d/2} exponential
saving beats any fixed power of d).

## 1. Plancherel gives only an L2 average

With G=(F_p[t]/t^L)^x, characters Lambda mod t^L,
    a_d(r) = (1/|G|) sum_Lambda conj(Lambda(r)) c_d(Lambda),
    c_d(Lambda) = [z^d] 1/L(z,Lambda),
Plancherel gives
    (1/|G|) sum_Lambda |c_d(Lambda)|^2 = sum_r |a_d(r)|^2.
This is the exact L2 norm of the residue-sum vector, not an L-infinity
bound.  Applying Cauchy--Schwarz over characters to recover one r gives
    |a_d(r)|^2 <= (1/|G|) sum_Lambda |c_d(Lambda)|^2 = sum_s |a_d(s)|^2,
losing up to sqrt(|G|)~q^{L/2}; at L~d/2 this loses q^{d/4}, exactly the
square-root factor needed to reach the target q^{(d-L)/2}~q^{d/4}.
Trivial estimates on sum_s |a_d(s)|^2 give only q^{2d-L}, worse.

## 2. Character-side individual bounds

For nonprincipal primitive Lambda mod t^L, L(z,Lambda) is a polynomial of
degree M<=L whose roots have |alpha_i|=sqrt(q).  Therefore
    |c_d(Lambda)| <= binom(d+M-1, M-1) q^{d/2}.
With M~L~d/2, binom(d+M-1,M-1) ~ exp(O(d)) = d^{O(d)}, far larger than
any fixed power d^C; summing absolute values over characters cannot help
(and the 1/|G| factor cancels the number ~q^L of characters).

## 3. Local/t-adic and recursion attempts

- **Recursion on L:** `a_d(r mod t^L) = sum_{c in F_p} a_d(r + c t^L mod t^{L+1})`.
  This is a sum of p branches; only a trivial p^{\Delta L/2} bound if
  branches cancel; no deterministic sign/orthogonality.
- **Line in the scalar parameter s (reciprocal form):**
  Disc(C+sA) has degree <=2d-2 in s, so Weil gives O(d sqrt(q)) after
  summing over s, hence only O(d sqrt(q) q^{D-1}) after summing over the
  other q^{D-1} free top coefficients; recursive application returns
  `(2d)^D q^{D/2}`, not `d^C q^{D/2}`.
- **Affine transformations:** translation is exact but one parameter;
  scaling only the subgroup lambda^{d-D}=1; reciprocal reduces v_t=1 to
  degree d-1 and leaves a homothetic slice.  None reduces the effective
  cohomological dimension by a growing amount.
- **Effective Betti bounds:** Pan--Zhang--Zhang/Hu--Teyssier give
  O((2d)^D) or O(d^D) with D~d/2, i.e. super-polynomial in d; the sharp
  generic-hypersurface examples show cohomological Betti bounds alone
  cannot give d^C.

## 4. What would be needed for a proof

A new fixed-q uniform average theorem over Witt-vector characters of
growing conductor is required, of one of the following forms:
1. an L-infinity inverse-Fourier bound: for all residues r (or the
   reciprocal slice line) and all d,L,
       |a_d(r)| <= d^C q^{(d-L)/2};
2. equivalently a uniform bound on `[z^d]1/L(z,Lambda)` after averaging
   **with phases** over Lambda mod t^L (not the phase-free Plancherel
   average);
3. a uniform vertical Sato--Tate/large-sieve theorem for the t-adic
   character family with conductor L growing at fixed q (the fixed-L
   `q->infty` theorem of Sawin 2018 does not provide this).

No such theorem is available in the literature searched; the finite
probes remain consistent with a constant C(q) of order 5, but no
asymptotic bound in d,L is proved.
