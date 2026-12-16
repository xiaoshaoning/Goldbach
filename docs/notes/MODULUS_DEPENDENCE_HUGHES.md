# Quantifying Hughes dependence on modulus/residue (option 1)

We inspected the actual source of Hughes (arXiv:2612.15815, universal.tex)
for the fixed-form estimate and its period/modulus dependence.

## 1. What Hughes proves and where the constants depend on the forms

- Theorem 1: for fixed integers a1,a2>=1, b1,b2 with a1b2 != a2b1, and
  multiplicative f,g with g(p)=-1 for p>exp(L^{1-eta}), eta<1/2,
      sum_{n<=x} g(a1 n+b1) f(a2 n+b2) <<_{eta,forms} x L^{-1/2+eta}.
- The proof uses the uniform cofactor estimate (2.2): for every A>0 there
  exist K0,B,C_flat (not depending on fa,nu) with
      sum_{x<n<=2x} g(n) Fb(fa n+nu) << x L^{-A}
  uniformly in start w1, T, multiplicative xi on A_T, arbitrary gamma,
  g of Mobius type, and L^B <= w <= Z, provided x is large enough that
  L > fa|nu| and no band prime divides fa nu.

## 2. Applying to our AP-substituted twin correlation

For fixed modulus k, residue a, fixed shift h:
    n = a + k m,   m <= N/k,
    Lambda(a+km) mu(a+h+km),   forms (a1,b1)=(k,a), (a2,b2)=(k,a+h).
Then:
- gcd e0=(a1,a2)=k; reduced a1'=a2'=1;
- Delta = a2'b1 - a1'b2 = -h (the residue a cancels!);
- reduced cofactor parameters in (2.2) are fa=1, nu=h (fixed, independent
  of k and a!).  Thus the condition L>fa|nu| and no band prime dividing
  fa nu impose no growing-k restriction.
- The interval variable is m<=N/k; after N1=k m+a, the outer interval has
  length ~N, but Theorem1 is stated with x = m cutoff (number of terms ~N/k).

Uniformity in residue a: a enters only through y1=a1 x+b1 ~N+a? With
a<k<<N, scale change O(1) in L; no extra factor from a in the reduced
cofactor problem.  Thus uniformity in a should be available once modulus k is
controlled.

## 3. The growing-modulus cost and threshold

The only growing-k factor comes from enforcing the congruence modulo
a2=k in the reduction from Theorem1 to (2.2):
- the proof expands the periodic congruence via Dirichlet characters psi
  modulo k;
- total coefficient mass is at most a2=k;
- applying (2.2) with A>0 gives a bound k * x * L^{-A}.
To obtain the final saving x L^{-1/2+eta}, one needs
    k L^{-A} <= L^{-1/2+eta},
i.e. roughly
    L >= k^{1/(A-(1/2-eta))}   (and with A=1: k <= L^{1/2-eta}).
Equivalently the threshold in x is
    log x >= C k^{1/(A-(1/2-eta))}   (at best log x >= k^{2+O(eta)}),
so x > exp(c k^c).

For polynomial growing modulus k = N^{theta'} = x^{theta'} (actually
x~N/k):
- k grows polynomially in N, while log x ~ log N;
- to absorb k for fixed final log exponent 1/2-eta, one would need
  A = (1/2-eta) + log k / log L ~ theta' log N / log log N, which grows
  with N;
- A is not allowed to grow with N inside the uniform estimate (K0,B,C_flat
  and the threshold depend on A), and the required threshold
  x > exp(c k^{1/(A-...)}) already fails for any fixed A at polynomial k.
Thus no fixed-A version of Hughes is uniform for k<=N^{theta'}.

This quantifies the cap: the obstruction is the factor k = a2 from
expanding the progression congruence, forcing log x to be exponential in
k.  It is the direct mechanism behind Remark45's "implied constants
depending also on Q" and the OpenAI/LWW period cap.

## 4. Log saving cap

Separately, Theorem1's final exponent for Lambda*mu is 1/2-eta (Theorem2
mu*mu gives 1-eta), from the unmarked-integer/sieve term in the proof
(theta=1/2-eta/4 and gamma0 cap).  Internal (2.2) can be made L^{-A} for
fixed forms, but the final unmarked contribution caps the exponent; no
arbitrary-A version is claimed.  Even if modulus k were fixed, reaching all
log powers requires improving this last sieve term.

## 5. Conclusion of option 1

- The residue a cancels in the reduced determinant Delta=-h; uniformity in
  a is not the main problem.
- The growing modulus enters as a factor k (character expansion mass
  modulo a2=k).  To keep a fixed log saving one needs log x >> k^{c} or
  A growing like log k/log log x, so polynomial k=N^{theta'} is far outside
  the uniform range.
- The final log exponent is capped at 1/2-eta (Lambda x mu) / 1-eta
  (mu x mu), not arbitrary A.
AP substitution removes the 1/k normalization but leaves a fundamental
uniformity wall in growing modulus and arbitrary log powers.
