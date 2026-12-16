# Adapting the LWW Möbius/trace engine: inserting the auxiliary weight W

We consider how to use the LWW analytic engine (weighted Vaughan + BV for mu
+ Type II primitive-vector/moment) for the signed twin determinant term
    T3 = sum_{k<=K} sum_{m,d,ell: km-d*ell=h}
           mu(d)R_Z(d) c_V(ell)R_Z(ell) mu(m) log m
           (times 1_{k<=K} and k<=K).

## 1. Why direct copying of LWW Prop. 4.2 fails

LWW T3(F) for F(n)=mu(n+2)R_Z(n+2) (with auxiliary weight W(n+2)) reduces
by Cauchy-Schwarz to
    QY = sum_{a,b (products of band primes)} sum_{m,r,n,s}
            alpha_m alpha_r beta_n beta_s
            1_{mn+2/a = rs+2/b},
and after (a,b)=1 to the determinant equation
    b m n - a r s = 2(a-b).
The auxiliary prime products a,b are crucial:
- they provide the positive (or bounded complex) weights for the
  Cauchy-Schwarz square;
- their difference 2(a-b) gives the shift in the determinant equation;
- the prime-band structure gives the major/minor arc decomposition and
  the primitive-vector matrix argument (Props 4.2-4.6).

Our T3 has no a,b: it is a pure four-variable determinant sum
    km - d ell = h
with Möbius/roughness weights on all four variables.  A naive Cauchy in k
would square the sum and create 8 variables without any product-of-primes
structure; a direct Cauchy is worse than LWW's structured QY.

## 2. Inserting LWW's auxiliary weight W on our variables

Idea: multiply our T3 by 1 = W(.) + (1-W(.)) on one of the variables
where LWW's W is designed to be near 1 except on a sieved exceptional set,
then expand W as a sum over subsets of band primes T.  For example attach
W(m) (or W(ell), or R_Z(km-h)) using LWW's definition
    W(n) = sum_{T subset ...} ... prod_{p|n in bands} ...
(or its normalized product over marked primes with a trivially small
probability of >=1 marked prime since sum 1/p in bands <<1).

Then T3 * W becomes a sum over products a of selected band primes dividing
the chosen variable; each term has a squarefree product a in it, which can
serve as LWW's auxiliary product in the Cauchy-Schwarz reduction to a
QY-type sum.

What would be needed:
1. Prove a recovery identity T3 = T3*W + error where the error (numbers
   with marked band prime factors not captured by the first few subsets)
   is bounded by sieve/BV for mu; LWW does this for mu(n+2)W(n+2) using
   its decomposition of Lambda(n) and the smooth/band structure.  For our
   T3, the variable m is the Möbius quotient, and ell is a prime-divisor
   cofactor; attaching W to m or ell changes the Type II weights and may
   be compatible with the primitive-vector engine.
2. Adapt the LWW Cauchy-Schwarz QY to the determinant equation
   km - d ell = h after introducing the prime-product a from W:
   e.g. W(m) expansion yields sums with a|m, so write m=a u; equation
   k a u - d ell = h; Cauchy over (k,u) and (d,ell) etc. gives a
   QY-type pair of determinant equations with shift h; if a is squarefree
   product of band primes, the primitive-vector/matrix machinery may apply
   with fixed h replacing 2(a-b).
3. Control the k<=K support cutoff; k behaves like one of the matrix
   variables and its dyadic block K<=k<=2K can be inserted as coefficient.
4. Verify the Type I terms and recovery error with BV for mu.

## 3. Obstacles

- Inserting W on m or ell does not automatically provide the second prime
  product b needed in QY = sum_{a,b} ...; one may need W on two variables
  or a Cauchy square generating b from the other side.  Attaching W twice
  (one to each Cauchy factor) is natural but changes the coefficient class.
- The recovery error for T3*W involves numbers with many marked band
  primes; for mu(m) or c_V(ell) this needs the same sieve/BV inputs as LWW
  Type I, plus uniform-in-k cutoff.  LWW's W is tailored to F(n)=mu(n+2)
  and its major-arc square; adapting W to product km-h is nontrivial.
- Even with W, the determinant shift h is fixed instead of 2(a-b); the
  major-arc kernel/matrix estimates still need the fixed-shift adaptation
  noted in CHECK_LWW_PROP42_FIT.md.
- The k<=N^{theta'} truncation and four-variable Möbius weights remain.

## 4. Status

This is a concrete possible route into the LWW engine: use LWW's auxiliary
weight W (on one or two of our variables) to recreate the prime-product
structure needed for the Cauchy-Schwarz/primitive-vector Type II bound.
No proof yet; the adaptation of W to T3, recovery error, and fixed-shift
matrix estimates are all open.  Direct invocation of Prop. 4.2 without W
is not possible.

## 5. Finite recovery probe (coded)

scripts/lww_w_recovery_probe.py constructs a small LWW-style W from two
disjoint prime bands (P1={5,7}, P2={11,13,17,19,23,29,31}, rho=0.5) with
the exact formula W(n)=prod_i rho^{omega_i(n)-1} omega_i(n)/V_i, and
evaluates the Type II determinant sum
  T3 = sum_{k<=K,m} sum_{d*ell=km-h, d>U, ell>V}
          mu(d)c_V(ell)mu(m)log m
for N=20000,K=50,h=2,U=V=7.
Outputs (rho scan, terms=139330, T3=-3360.16):
  rho   meanW(m)   T3*W(m)/T3   error/T3   T3*W(ell)/T3
  0.1    0.4855      -21.10       22.10       0.205
  0.2    0.5135      -22.01       23.01      -0.143
  0.3    0.5428      -22.82       23.82      -0.490
  0.5    0.6055      -24.11       25.11      -1.184
  0.7    0.6735      -24.99       25.99      -1.879
  0.9    0.7468      -25.46       26.46      -2.573
Finite data show W is supported on only ~11% of m but amplified values
(W grows with omega_i/V_i) reshape the signed sum strongly; the pointwise
recovery error T3(1-W) dominates for every rho.  W is not an approximation
to 1, so LWW must use its average/major-arc normalization rather than a
pointwise split; recovering T3 via W will require LWW's full structured
major-arc averaging (Section5), not a simple identity T3=T3W+T3(1-W).
Finite diagnostic only; no asymptotic conclusion.

## 6. Finite structured residue-average probe

scripts/lww_structured_recovery_probe.py uses the smaller band modulus
P1={5}, P2={7,11}, P=385, h=2, and computes exact
    m_W := average_{(a,P)=1} W(a+h)
by enumerating reduced residues mod P, then normalized Wbar=W/m_W.
At N=10000,K=40,U=V=6 (terms=64600, T3=-1491.43), the finite scan gives:
  rho  m_W     mean(Wbar)  var(Wbar)  T3*Wbar(m)/T3  T3*Wbar(ell)/T3
  0.2  1.2833  1.0000      15.3889     -27.2707        -4.2318
  0.5  1.3368  1.0000      15.0000     -25.8633        -4.1260
  0.8  1.3903  1.0000      15.3314     -24.5641        -4.0282
The exact residue mean identity mean(Wbar)=1 on reduced classes holds to
machine precision, but the variance is very large (~15), and weighted T3
on m or ell is still far larger than T3.  Thus LWW's use of W cannot be a
simple per-integer recovery; the full residue-class/major-arc averaging
(LWW Section 5) with its sparse mean-square structure is essential.
Finite diagnostic only.

## 7. Divisor-expansion verification

scripts/lww_divisor_expansion_check.py verifies the LWW binomial/divisor
identity
    W(n)=sum_{d|n} c_d,
where for squarefree d supported on the bands with ell_i primes in P_i,
    c_d=prod_i [ ell_i (rho-1)^{ell_i-1}/V_i ],
and 0 unless all ell_i>=1.
Finite check P1={5,7}, P2={11,13,17,19}, rho=0.5, n<=50000:
- 45 nonempty squarefree band divisors; max |c_d|=10.4432,
  sum|c_d|=422.9516;
- exact identity mismatches=0 for n=1..50000;
- average |W|=0.8253;
- average pointwise truncation error R=1 is 0.1741, R=2 is 0.0028
  (rapid factorial-type decay, consistent with LWW's R=ceil(log L)).
This validates the divisor expansion direction: W can be replaced by a
finite divisor sum with moderate coefficients in its support, the same
mechanism LWW uses before applying BV/major-arc estimates.  The remaining
issue is embedding sum_{d|m} c_d into the determinant Type II engine and
controlling the uniform k cutoff; the expansion itself is exact and decays
rapidly with R.

## 8. Which variable can carry W? and finite embedding test

Important restriction: in the weighted Vaughan T3 term for Lambda(km-h),
the factorization is km-h=d*ell with R_Z(d)=R_Z(ell)=1, where
R_Z(n)=1_{P^-(n)>Z}.  The LWW band primes satisfy p<=exp(2L^{a_K}) with
a_K<1/5<0.24, while Z=exp(L^{0.24}); hence all band primes are <=Z and
R_Z(d)=R_Z(ell)=1 forces d and ell to have NO band prime factors.  Therefore
W(d)=W(ell)=0 identically in the asymptotic T3!  W must be attached to a
variable not constrained to be Z-rough: m or k.

Finite embedding test for W(m):
scripts/lww_typeiii_divisor_embed.py uses P1={5,7},P2={11,13,17,19},
rho=0.5, N=10000,K=40,h=2,U=V=6, and verifies
    T3*W(m) = sum_{q (band squarefree)} c_q * (T3 restricted to q|m)
with direct and expanded values equal to machine precision:
  base T3=-1491.427076, direct_terms=64600,
  direct T3*W(m)=44346.426931,
  expanded sum=44346.426931, mismatch=0.0,
  expanded_terms=4911, max combined coefficient k*q=9945 (finite probe;
  asymptotically band-divisor product q<=x^{o(1)}, so k*q stays <=K*x^{o(1)}).
Thus expanding W(m) turns each term into a determinant term with m=q*u
and coefficient k*q; the small-divisor expansion is an exact finite
identity.  The remaining analytic tasks are to bound the expanded
determinant sums uniformly in k*q (sub-polynomial enlargement of k) and
control the truncated R factorial error as in LWW.

## 9. Absorbing the W(m) divisor expansion into the Type II range

From the finite identity checked in §8, write
    W(m)=sum_{q|m, q in band-divisor set} c_q.
Then every T3 term with W(m) becomes (m=q u)
    k q u - d ell = h,
with coefficient c_q and the original weights μ(d)R_Z(d)c_V(ell)
R_Z(ell) μ(q u) log(q u).

Two quantitative observations:
1. Band divisors q are products of primes in the LWW bands, so asymptotically
   q <= exp(4 K R L^{1/5}) = N^{o(1)} (with R~log L), and the total
   coefficient mass satisfies sum_q |c_q| <<_{K,rho} L^{O(K)} (LWW's
   bounds: |c_d|<<_{K,rho}R^{2K}, and only divisors q<=x^{o(1)} occur).
   The enlarged coefficient k'=k q therefore stays <= N^{theta'+o(1)},
   which lies in N^{theta''} for any fixed theta''>theta' (choose
   theta'<theta''<1/2).  So the sub-polynomial q enlargement does not
   qualitatively enlarge the modulus range; the log-power coefficient mass
   is absorbed into the arbitrary log saving if the TypeII estimate is
   uniform in theta''.
2. More serious mismatch: LWW Prop. 4.2 coefficient hypotheses include
   roughness R_Z(m) on the dyadic variables, whereas our variables m
   (and expanded u) are not Z-rough: μ(m) is supported on all squarefree
   m, including small primes <=Z.  One would need to split
       m = m_{<=Z} m_{>Z}
   into its Z-smooth and Z-rough parts; the smooth part is constrained by
   the m<=N/k range (number of Z-smooth multiples is small on average but
   not pointwise), and sum over smooth parts with μ weights.  This is
   another non-automatic adaptation of LWW's coefficient class.

Thus W(m) expansion reduces the auxiliary-weight step to an expanded
determinant sum with coefficient class L^{O(K)} but requires:
  (a) uniform TypeII bound for k'<=N^{theta''} (θ''>θ'),
  (b) removing/controlling the R_Z roughness hypothesis for m/u,
  (c) Type I and recovery truncation R~log L.
The finite embedding identity itself is verified; these analytic
adaptations remain open.

## 10. Candidate fix for roughness mismatch: put LWW bands above Z

Recall the conflict: in T3, R_Z(d)=R_Z(ell)=1 and n=km-h=d ell is
Z-rough, so W(n)=W(d)=W(ell)=0; attaching W to m is allowed but then
W(m) is supported on integers divisible by band primes, and LWW chose
bands below Z (a_K<1/5<0.24), so W(m)>0 forces m not Z-rough, contrary to
the coefficient hypothesis R_Z(m) in LWW Prop. 4.2.

A possible modification: shift the auxiliary prime bands ABOVE Z:
choose exponents 1/4 < a_1 < ... < a_K < 1/3 (so band primes
exp(L^{a_i}) > Z=exp(L^{0.24})), while still a_K<1.  Then:
- Band-divisor products q satisfy
      q <= exp(4 K R L^{1/3}) = exp(O(L^{1/3} log L)) = N^{o(1)}
  (since L^{1/3} log L = o(L)), so the expansion of W(m) still has
  sub-polynomial q and kq<=N^{theta'+o(1)}.
- R_Z(m)=1 is now compatible with W(m)>0, because band primes are >Z.
- Crucially, for our determinant equation n=km-h=d ell with fixed h:
  if a band prime p>Z (larger than |h| for large x) divides m and also
  divides n, then p | (km-n)=h, impossible.  Since d ell=n, p is
  automatically coprime to d and ell.  More generally band primes >Z
  cannot create common factors with the Z-rough factors d,ell unless
  they divide h (fixed, finite).  This may simplify rather than break
  the local gcd/CRT bookkeeping of LWW.
- What has to be rechecked: LWW's major-arc/character-sum proof used
  bands below Z so that R_Z removed all band primes from the variables
  m,n of their n+2 decomposition; with bands above Z, the local
  divisibility patterns change and Props 2.3/4.2-4.6 must be redone.
  However the elementary gcd property above and q sub-polynomial may
  make the adaptation feasible.
- Roughness split m=m_{<=Z}m_{>Z}: with bands above Z, W(m) involves only
  the Z-rough part m_{>Z}; the Z-smooth part m_{<=Z} is independent and
  small in density (Dickman: number of Z-smooth <=N is
  N*rho(L^{0.76}) = N*exp(-c L^{0.76} log L), which is N/L^A for every A),
  so the smooth part can be bounded absolutely.  This removes the
  earlier concern that W-support has dense small-prime factors.

This suggests a concrete modified auxiliary-weight scheme:
  bands above Z (a_i in (1/4,1/3))
  + split m into Z-smooth/Z-rough (smooth negligible by Dickman)
  + W on the Z-rough part, expand W(m)=sum_{q|m}c_q with q subpoly
  + adapt fixed-shift LWW Type II to this band placement.
No proof yet; this is the cleanest resolution of the R_Z/W incompatibility
found so far.

## 11. Checking LWW's a_i<1/5 cap: sparse lemma extends above Z

In LWW the band exponents are taken 1/10<a_i<1/5 and Z=exp(L^0.24),
so band primes lie below Z.  A first check of the cap:
- The first sparse mean square estimate in LWW Lemma 5.1 uses the
  log bound (from Montgomery-Radziwill):
      log(2+|I|) << log V + (log T/log P)(log V + log log T).
  With T <= 2 X L^B, log T ~ L, and log P ~ L^{a} for a>0, this gives
  log(2+|I|) << L^{1-a} log L = o(L) for every fixed a>0 (in fact it
  improves when P is larger!).
- The row-sum part only needs log(2+|I|)=o(L) and the divisor/Van der
  Corput estimates for S_N(u), independent of P.
  Thus the sparse mean-square lemma works for band exponents up to any
  fixed a<1, not just <1/5.
- The divisor expansion in Prop 2.3 has modulus
      d <= exp(4 K R L^{a_K}) = exp(O(L^a log L)) = x^{o(1)}
  for any fixed a<1 (R~log L), so still fine for a in (1/4,1/3).

Therefore the LWW sparse/major-arc estimates do not inherently require
bands below Z; the 1/5 restriction was convenient to keep band primes
inside Z and control elementary gcd interactions.  For our determinant
problem, placing bands in (1/4,1/3)>Z looks compatible with the sparse
estimate (proof only improves), and the band-prime coprimality with
d,ell follows from p|m and p|n=km-h =>p|h as noted in §10.

What still must be checked in detail before claiming adaptation:
- all places where LWW used R_Z(m),R_Z(n) to ensure band primes not
  divide the rough variables: with bands above Z, band primes can divide
  m,n; our determinant relation gives automatic gcd restrictions for
  h fixed, but the operator/primitive-vector QY estimates must be redone
  with these changed local restrictions;
- Prop 4.2's major-arc parameter range and the constants C_K,rho as
  functions of a_i;
- the fixed-shift h determinant kernel (separate issue).
This removes an apparent obstruction (sparse lemma range) to the
bands-above-Z fix; remaining work is the fixed-shift operator/QY
adaptation.

## 12. Structural obstruction to the W(m) adaptation of LWW QY

Reading LWW Section4.1 ((4.1)-(4.7)) shows why their auxiliary W creates the
Cauchy/QY structure:
- In their T3, the argument is N=mn+2 and W(N) expands as a divisor a|N;
  writing N=a h with a a prime-band product, h is the **cofactor variable**.
- Cauchy-Schwarz over h (with weight μ(h)ρ^{ω(h)}) produces the pair of
  factorizations
      b m n - a r s = 2(a-b),
  equivalently (mn+2)/a = (rs+2)/b = common h.
  Thus the common variable h and the fraction equality are essential to
  form QY and to run the primitive-vector/matrix operator machinery.

In our T3:
- the argument of Λ is N=km-h, and R_Z(d)=R_Z(ll)=1 forces
  R_Z(N)=1, so W(N)=W(d)=W(ll)=0 (bands below or above Z: if bands are
  below Z, N rough forbids them; we cannot attach W to N/d/ell).
- Attaching W to m gives W(m)=Σ_{q|m} c_q, i.e. a divisor q of m, not
  a divisor of the factorization argument N=km-h.  Writing m=q u gives
      k q u - d ll = h,
  but there is no common cofactor variable h' to Cauchy over: h is FIXED,
  and q divides one of the outer variables (m), not the factorization
  argument N.
- If one simply applies Cauchy-Schwarz to the sum over m/d/ell/k, one
  does not obtain LWW's equality-of-fractions QY; one gets a squared
  determinant/diagonal equation with the same fixed h and 8 variables,
  without the common h variable that the LWW operator framework uses.

Therefore the W divisor expansion + LWW QY route faces a structural
mismatch, not just a local roughness/cap issue.  To use the LWW engine one
would need either:
  (i) a different augmentation producing a common variable (e.g. an
      auxiliary divisor of N=km-h, which is blocked by R_Z if bands are
      below Z; with bands ABOVE Z, R_Z(N)=1 does NOT forbid band primes
      >Z! Important: if bands >Z, W(N) can be nonzero because
      R_Z(N)=1 only excludes primes <=Z.  Our §10 bands-above-Z fix,
      if applied to W(N), may allow expanding W(N)=Σ_{a|N}c_a with
      a>Z subpoly, writing N=a h and Cauchy over h as in LWW!), or
  (ii) a new determinant Type II operator/Cauchy argument that does not
      need a variable complement.

Important correction to the §10 choice of variable: with bands ABOVE Z,
R_Z(N)=1 is compatible with W(N)>0, so attaching W to the factorization
argument N=km-h (rather than to m or k) becomes possible!  Then N=a h
with a product of band primes >Z subpoly, and LWW's Cauchy over the
cofactor h could be imitated, except that the equation is
      k m - d ll = a h
(i.e. k m - d ll - a h =0) instead of mn+2=ah; a four-term linear/
bilinear equation with an extra variable h and band product a.  Cauchy
over h may produce a QY-type pair with a common h (two factorizations
of h?) but the first equation no longer has the "+2" form; this needs a
new determinant/linear-form operator analysis.

Status: this clarifies that W on m/k does NOT fit LWW QY; the only way
to recreate LWW's common-h Cauchy is to put W on N=km-h with bands >Z,
turning the equation into km-dell = a h with a subpoly band divisor and
then adapting the QY/primitive-vector argument to this four-term form.

## 13. Finite probe of W on N=km-h with bands above Z

scripts/lww_wn_embed_probe.py tests the corrected placement:
Z=3 (R_Z excludes primes <=3), bands P1={5,7}, P2={11,13,17,19} (all >Z),
rho=0.5, N=10000,K=40,h=2,U=V=6.  Terms require d>U, ell>V and
P^-(d),P^-(ell)>Z, and attach W to N=km-h=d*ell via
W(N)=sum_{a|N} c_a.

Outputs:
  terms=9980, W(N)!=0 terms=2381, expanded_terms=3957, maxa=8645 (finite)
  T3=-1016.612806
  T3*W(N) direct=-308.376600, expanded=-308.376600, mismatch=4.1e-12
  ratio W(N)/T3=0.3033.
Thus:
- exact divisor identity W(N)=sum_{a|N} c_a holds in the presence of
  R_Z restrictions on d,ell (mismatch ~4e-12);
- 2381 of 9980 terms have W(N) nonzero, and the weighted sum is about
  30% of T3, far better behaved than W(m) (~25x T3 in §6);
- max band divisor a=8645 in finite probe; asymptotically band products a
  stay N^{o(1)}, while R_Z(d)=R_Z(ell)=1 does NOT prohibit band primes >Z
  from dividing N=d*ell.
This supports the bands-above-Z + W(N) placement as the compatible choice.
Remaining: the resulting four-term equation km - a r = h_fixed (with
r=N/a) and its Cauchy/operator adaptation; finite identity is verified.

## 14. Matching the fixed-shift QY: Cauchy over the cofactor r

After bands-above-Z and attaching W to N=km-h, expand W(N)=Σ_{a|N}c_a
and write N=a r.  Since N=d*ell with R_Z(d)=R_Z(ell)=1, N is Z-rough;
a is a product of band primes (>Z) and r is also Z-rough (up to the
finitely many band primes shared with a; handle by local gcd splitting).
The Type II term becomes
    T3W = Σ_a c_a Σ_r H(a,r) Σ_{k<=K, m: k m = a r + h} μ(m) log m,
where
    H(a,r) = Σ_{d|ar, d>U, ell=ar/d>V} μ(d)c_V(ell)
             (with R_Z(d)=R_Z(ell)=1 automatically if ar is Z-rough).
Now compare with LWW T3 after W expansion:
    LWW: Σ_a c_a Σ_h μ(h)ρ^{ω(h)}
             Σ_{m,n: mn = a h - 2} α_m β_n.
The structures match:
  LWW cofactor h  <->  our cofactor r;
  LWW linear form a h - 2  <->  our linear form a r + h (fixed shift);
  LWW factor weights α_m β_n  <->  our 1_{k<=K} μ(m) log m.

Thus Cauchy over the common cofactor r is the analogue of LWW's Cauchy
over h: square the sum over r (with weight H(a,r) vs μ(h)ρ^ω(h)); for
two band divisors a,b and factorizations a r+h=k m, b r+h=k'm', the same
r gives
    (k m - h)/a = (k' m' - h)/b
  <=> b k m - a k' m' = h(b - a).
This is EXACTLY LWW's QY determinant equation
    b m n - a r s = 2(a-b)
with the fixed shift 2 replaced by our fixed h!  Hence the LWW
operator/primitive-vector engine structurally applies with h in place of 2.

Remaining issues to adapt:
1. Coefficient/cofactor weight H(a,r) instead of μ(r)ρ^{ω(r)}:
   - H(a,r) is a convolution of μ(d) with c_V(ell) (essentially the
     large-divisor part of Λ(ar) restricted d>U,ell>V), bounded by
     τ(ar)L ~ L^{O(1)};
   - LWW uses μ(h)ρ^{ω(h)} and its second-moment/support estimates;
     one needs L^2/moment bounds for H(a,r) in the Cauchy step and in the
     major-arc operator argument.  Since H is a divisor sum, its mean
     square is standard (τ² average), but the exact weights and truncation
     d>U,ell>V need bookkeeping.
2. Bands above Z: local gcd/CRT conditions with band primes >Z and
   Z-rough d,ell; automatic p|h restrictions as earlier.
3. Cutoff k<=K in the factorization of a r+h: enters α/β coefficient
   support; needs uniform K bounds in LWW QY operators.
4. The fixed h appears in QY RHS h(b-a) instead of 2(a-b); the major-arc
   kernel becomes H_{-h}(t;a,b) and the primitive-vector estimates need
   uniform-in-h adaptation (h fixed for twin).

This is the first exact structural match of our fixed-shift determinant
term with LWW's QY after choosing bands above Z and Cauchy over r.

## 15. Size and second moment of the cofactor weight H(a,r)

From §14,
    H(a,r)=sum_{d|ar, d>U, ell=ar/d>V} μ(d)c_V(ell),
with c_V(ell)=sum_{e|ell, e>V} Λ(e). Equivalently, writing ar=d e f,
    H(a,r)=sum_{d e f=ar,\ d>U,\ e>V} μ(d)Λ(e),
i.e. the large-divisor part of the convolution μ*Λ*1, which unrestricted
equals Λ(ar).

Pointwise size:
    |H(a,r)| <= sum_{def=ar} Λ(e) <= τ(ar) log(ar).
Worst-case τ(ar) can be N^{o(1)}, not a fixed log power, so a pointwise
bound is not enough for the LWW coefficient class L^C.

Mean-square size:
- a is a product of at most O(KR) band primes from W_R with R~log L, so
  τ(a) <= 2^{O(KR)} = L^{O(K)} (a fixed log power depending K).
- Therefore τ(a r) <= τ(a)τ(r) (or O(τ(a)τ(r))) and
    sum_{r<=R} H(a,r)^2
      << log(2N)^2 * τ(a)^2 * sum_{r<=R} τ(r)^2
      << R L^{O(K)}
  by the standard divisor-square average sum_{r<=R} τ(r)^2 << R L^3.
Thus H(a,r) has bounded second moment with only a fixed log-power loss
depending on K, exactly the kind of loss absorbed by LWW's arbitrary
L^{-A} saving.

This suggests the Cauchy step over the common cofactor r can be carried
with H(a,r) as a coefficient even though its pointwise bound is not L^C:
- Cauchy over r uses sum_r |H(a,r)|^2 << R L^{O(K)}, contributing only a
  fixed log power;
- the accompanying factor/linear-form sums over r are then treated by the
  LWW QY operator machinery;
- the band-product weights c_a satisfy sum_a |c_a| << L^{O(K)} and each a
  has τ(a)<<L^{O(K)}, so no N^{o(1)} losses accumulate.

Remaining detailed work: implement in LWW's Section4 Cauchy-to-QY reduction
the weighted Cauchy over r with |H(a,r)|^2 weight (instead of dropping
μ(h) as in LWW), verify that the resulting weighted QY is still bounded by
the same operator/moment estimates (the extra L^{O(K)} is harmless), and
adapt the fixed-h kernel H_{-h}.

## 16. Finite weighted-Cauchy probe for H(a,r)

scripts/lww_qy_weight_probe.py implements the cofactor grouping from §14:
for N=5000,K=30,h=2,U=V=5,Z=3, bands P1={5,7},P2={11,13,17}, rho=0.5:
  H_a(r)=sum_{d|ar,d>U,ell=ar/d>V,rough} mu(d)c_V(ell),
  F_a(r)=sum_{km=ar+h,k<=K} mu(m)log(m).
It verifies the weighted Cauchy inequality
  |sum_r H_a(r)F_a(r)|^2 <= (sum_r H_a(r)^2)(sum_r F_a(r)^2)
for every band divisor a (21 nonempty entries, 423 (a,r) pairs).
Sample norms/ratios:
  a=55:  sumH2=31.1, sumF2=1607.8, ratio=0.119
  a=77:  sumH2=4696.8, sumF2=1171.8, ratio=0.171
  a=1001:sumH2=190.9, sumF2=11.1, ratio=0.850
  a=55... max ratio=0.8505 <=1 (Cauchy holds exactly).
The H norms can be substantial on individual r (e.g. a=77 sumH2~4.7e3), so
the weighted Cauchy L^{O(K)} moment estimate from §15 is necessary; the
finite computation confirms the grouping and Cauchy setup for H/F before
feeding the QY operator bounds.

## 17. Cauchy over cofactor r and the weighted QY

From §14:
    T3W = Σ_r G(r),   G(r)=Σ_a c_a H(a,r) F_a(r),
where
    F_a(r)=Σ_{k m = a r + h, k<=K} μ(m)log m.
Applying ordinary Cauchy over r (with weight 1):
    |T3W|^2 <= R * Σ_r |G(r)|^2
             = R * Σ_{a,b} c_a c_b Σ_r H(a,r)H(b,r) F_a(r)F_b(r),
where R is the number of r (~X).  Expanding F_a(r)F_b(r) in terms of
factorizations gives the QY-type determinant equation
    b k m - a k' m' = h(b-a)
with weights c_a c_b H(a,r)H(b,r) and α_kβ_m α'_{k'}β'_{m'}.

This is LWW's QY equation with fixed shift h, but with an **additional
common-cofactor weight H(a,r)H(b,r)**, whereas LWW QY has no such weight
(their μ(h)ρ^ω(h) weight is dropped/estimated before QY).

Pointwise bounds are insufficient: |H(a,r)| <= τ(ar)log(ar) and τ(r) can
be N^{o(1)}.  However §15 shows the single-variable second moment
    Σ_{r<=R} |H(a,r)|^2 << R L^{O(K)}.
To absorb H(a,r)H(b,r) into the QY operator analysis one can try:
  (i) Cauchy/Hölder over r with weights to reduce to single-variable
      second moments and a QY with coefficient weights having L^{O(K)}
      bounds;
  (ii) expand H(a,r) further using its definition as a divisor convolution
      H(a,r)=Σ_{def=ar,d>U,e>V} μ(d)Λ(e); this introduces extra divisor
      variables d,e,f.  Then the QY equation becomes a higher-variable
      determinant sum with small/large divisor cutoffs; this is closer to
      the original divisor-switching/Type I-II problem and may lose the
      LWW structure;
  (iii) use |H(a,r)| <= τ(a)τ(r)log with τ(a)<=L^{O(K)} and see whether
      the QY operator/moment estimates can tolerate a weight τ(r)^2 on the
      common cofactor r (τ(r)^2 has average log^3, so mean-square/moment
      bounds may still yield only log losses, but the weight depends on
      the cofactor r=(km-h)/a rather than on m or n separately, so it is
      not immediately part of LWW's coefficient class).
The cleanest hope is (iii)/(i): since τ(r)^2 has bounded average and
Σ H^2 is R L^{O(K)}, a weighted version of LWW's QY moment bound with
common-cofactor weight of bounded mean square would close this step.

Status: the fixed-shift QY equation and cofactor grouping are exact; the
remaining analytic adaptation is a weighted QY/moment theorem allowing
the common-cofactor weight H(a,r)H(b,r) with L^{O(K)} second moment.

## 18. Alternative: Cauchy over m avoids the common-cofactor H weight

Instead of summing factorizations into H(a,r) and Cauchy over r, use
    T3W = Σ_m μ(m) log m · G(m),
where
    G(m)=Σ_{k<=K} Σ_{d ell=km-h} μ(d)c_V(ell)R_Z(d)R_Z(ell) W(dell)
with W attached to N=km-h=dell.

Since |μ(m) log m| ≤ L, Cauchy over m gives
    |T3W|^2 ≤ (Σ_m (log m)^2) · Σ_m |G(m)|^2
              << N L^2 · Σ_m |G(m)|^2.
No H(a,r) or other cofactor weight appears on the μ(m) side; the polylog
weight L^2 is harmless for arbitrary L^{-A} saving.

Now expand W(dell)=Σ_{a|dell} c_a (bands above Z) and write dell=a r.
Then
    G(m)=Σ_{k<=K, a, r: k m = a r + h} c_a H(a,r),
with H(a,r)=Σ_{d|ar} μ(d)c_V(ar/d) (cutoffs d>U,ell>V).
Squaring over m:
    Σ_m |G(m)|^2
      = Σ_{k,k'<=K} Σ_{a,b} c_a c_b
          Σ_{r,r'} H(a,r)H(b,r')
            1_{k m = a r + h, k' m = b r' + h for some m}.
Eliminating m from the two equations gives the QY-type equation
    k' a r - k b r' = h(k - k').
Here the H weights are **separate** weights on r and r', not a product on
one common cofactor.  Expanding H(a,r) once more into d,ell (and H(b,r')
into d',ell') turns the equation into
    k' d ell - k d' ell' = h(k-k'),
with weights μ(d)c_V(ell)μ(d')c_V(ell') and band coefficients c_a,c_b
subject to a|dell, b|d'ell'.  The weights μ and c_V are bounded by L
(polylog), and the band divisors a,b can be expanded; this resembles a
two-factor determinant QY with two independent product variables
D=dell and D'=d'ell' rather than a common cofactor weight.

Advantages:
- the only non-polylog weight is H if kept grouped; expanding H removes it
  into bounded divisor weights/factorization variables d,ell,d',ell';
- the μ(m)logm factor is estimated once in Cauchy and contributes only
  L^2*N, harmless;
- the fixed shift h appears in the RHS h(k-k') (or h(b-a) after further
  expansion), structurally suitable for LWW primitive-vector operators.

Remaining adaptation:
- treat the double-product determinant equation
      k' D - k D' = h(k-k'),   D=dell, D'=d'ell'
  with the Möbius/c_V divisor weights and W band expansions;
- incorporate the cutoff k,k'<=K and bands above Z;
- verify that the LWW operator/moment estimates for QY extend to this
  two-product form (where the auxiliary band products are divisors of D,D').
This appears more promising than keeping H(a,r)H(b,r) as a common-cofactor
weight, because all remaining QY weights are divisor sums with bounded
polylog size rather than H's unbounded pointwise values.

## 19. Exact fraction equality: the two-product QY IS LWW's QY form

From §18 the QY equation is
    k' D - k D' = h(k - k'),   D=d ell, D'=d' ell'.
Rearranging:
    k'(D+h) = k(D'+h)
  <=> (D+h)/k = (D'+h)/k' = m,
where m is exactly the original common variable in km = D+h.
Thus the QY is literally a fraction equality, exactly like LWW:
  LWW:  (m n + 2)/a = (r s + 2)/b = h_LWW,
  ours: (d ell + h)/k = (d'ell' + h)/k' = m.
Correspondences:
  LWW product variable mn  <-> our product D=d*ell;
  LWW denominator a (band product) <-> our denominator k (cutoff <=K);
  LWW shift 2 <-> our fixed shift h;
  LWW coefficient weights α_m β_n <-> our μ(d)c_V(ell), 1_{k<=K};
  common cofactor h_LWW <-> common m.
After expanding H there is NO extra common-cofactor weight; the QY matches
LWW's fraction-equality QY structurally, with numerator product d*ell and
denominator k.

Remaining crucial difference: scale of the denominator coefficient.
- In LWW, a,b are products of K band primes with a,b <= X^{o(1)} (in fact
  Y dyadic subpolynomial), and they are treated as auxiliary coefficients
  in the determinant bmn-ars=2(a-b).
- In our QY, k,k' are summed variables up to K=N^{theta'} (polynomial in
  N), not chosen products of small bands; the equation coefficients
  k,k' can be as large as N^{theta'}.  The primitive-vector/matrix
  operator estimates of LWW Props 4.3-4.6 were set up for coefficients
  a,b=Y=x^{o(1)} and may lose polynomial factors N^{theta'} when k,k'
  vary up to N^{theta'}.
- However k,k' are summed with bounded coefficients 1_{k<=K}; one can
  dyadically split k~K and treat them as additional matrix variables
  rather than fixed coefficients.  This is the remaining analytic task:
  extend LWW's QY operator estimate to the fraction-equality form with
  large summed denominator variables k,k'<=N^{theta'} and product
  numerator D=d*ell, fixed shift h.

So the structural matching is now exact:
    (D+h)/k = (D'+h)/k'
is LWW's QY fraction equality with substitution 2->h, mn->D, a->k.
The remaining gap is entirely the growing-coefficient/denominator
uniformity (k,k'<=N^{theta'}) and the associated operator scale analysis,
not a missing common-variable weight.

## 20. What breaks in the large-k QY adaptation: major-arc structure

Reading LWW Section 5.1 (Proposition 5.3/major arcs, source lines
3900-4020) shows the role of the band products a,b and the frequency
denominator:

- The major-arc kernel is
      H_{-2}(t;a,b) = psi(t/Y) \int_{M} e(theta(t+2b-2a)) dtheta
  with Fourier rationals h/k_f of denominator k_f <= L^{A0} = (log x)^{O(1)}.
- For each rational frequency h/k_f, the phase is separated as
      e(h(bmn-ars+2b-2a)/k_f)
        = sum_chi c_chi(h,k_f) chi_3(a) chi_4(b) chi_1(m)...
  using (abmnrs, k_f)=1.  The coprimality holds because LWW bands have
      P^-(ab)>exp(L^{1/10}),  while k_f<exp(L^{1/10})<Z,
  and m,r,n,s are Z-rough>Z by R_Z.
- The resulting major-arc character sums are bounded uniformly for
  k_f<=2L^{A0} and six characters modulo k_f, using Lemmas 5.1-5.2
  (sparse mean square) and Prop2.2.  The sums over a,b have sub-polynomial
  size (they are band products <=Y<=x^{o(1)}); their contribution is
  absorbed in XY L^{-A}.

In our fraction-equality QY
    (D+h)/k = (D'+h)/k'  <=>  k'D - kD' = h(k-k'),
the variables analogous to LWW a,b are our denominators k,k' <= K=N^{theta'}
(polynomial), and the variables analogous to m,n,r,s are factor pairs
d,ell,d',ell' (with weights mu,c_V and roughness).

What transfers:
- Major-arc frequency denominators can still be chosen k_f<=L^{A0}.
- If (k k' d ell d'ell', k_f)=1, the same six-character separation
  applies to the phase e(h_f(k'D-kD'+h(k-k'))/k_f).

What breaks / needs new work:
1. k,k' can share primes with the frequency denominator k_f<=L^{A0}:
   since k,k' are arbitrary integers up to N^{theta'} (not prime-band
   products avoiding small primes), (k k',k_f) may be >1.  One must split
   off/factor the small-prime divisors of k,k' (or sum over gcd patterns
   with k_f), adding local gcd bookkeeping; note k_f is tiny/polylog and
   such gcds are manageable but not automatic.
2. k,k' are genuinely summed variables with ~K^2 ~ N^{2 theta'} pairs,
   polynomial in N—not sub-polynomial band products a,b.  The major-arc
   bound S_chi cannot simply drop them into a constant XY; one must treat
   k,k' as operator/matrix variables (or average over them via large
   sieve/Cauchy).  LWW's Props 4.3-4.6 do not directly supply this;
   their a,b ranges are Y=x^{o(1)}.
3. The coefficients on k,k' are just 1_{k<=K} (smooth/bounded), so dyadic
   splitting k~K0 and operator bounds might absorb K^2, but this requires
   a genuine uniform-in-K operator/moment estimate.

Thus the exact structural match §19 is real, but the large polynomial
scale of the summed denominators k,k' (and their possible small-prime
gcds with the major-arc frequency modulus) is the concrete remaining
obstacle in adapting LWW's QY proof.

## 21. Small-prime gcd with major-arc frequency; and scale treatment of k

Two points on the §20 obstacles:

### (a) gcd(k k', k_f) is harmless
The major-arc rational-frequency modulus satisfies k_f <= 2 L^{A0}
(polylog).  If k or k' shares primes with k_f, the coprimality needed for
character separation fails only through divisors of k_f.  Split
k and k' according to their gcd with the small fixed modulus k_f:
    k = c k_0,  c | k_f^\infty,  (k_0,k_f)=1,
similarly for k'.  Since k_f <= L^{A0}, the number of possible c patterns
or divisors is <= tau(k_f) (and powers v_p(k_f) matter only up to
O(log_k X) exponents) giving at most L^{o(1)} (in fact much smaller than
any fixed log power) cases.  This is absorbable into the arbitrary
L^{-A} saving.  After removing c, the coprimality (k_0 k',k_f)=1 restores
the six-character separation.  Thus the gcd obstacle in §20(1) is
elementary to handle.

### (b) large k,k' scale remains the central issue
After character separation, the major-arc quantity S_chi(λ) contains the
sums over k,k'<=K and factorizations D=d ell, D'=d'ell' with phase
    e(λ(k'D - kD' + h(k-k'))/Y_f)
(where Y_f is the major-arc scale).  LWW's corresponding variables a,b
are products of K band primes of dyadic size Y<=x^{o(1)}; our k,k' range
up to K=N^{theta'} = exp(theta' L), polynomial in x, much larger.

What would be needed to treat them:
- dyadic split k~K0, k'~K0' with K0,K0'<=K;
- check whether the LWW major-arc/operator estimates depend on the
  coefficient size Y only through count/support and bounded characters,
  or through phases like lambda k D /Y_f whose scale changes when
  k~N^{theta'}.  If phases become large, LWW's estimates (which assumed
  a,b <=Y_f? no, a,b<=Y=x^o in kernel ψ_{-2}((bmn-ars)/Y)) are not
  uniform; in particular the smooth kernel ψ_{-2} has derivative
  parameters L^B which may not control phase oscillations of size
  K*D/Y_f ~N^{theta'}*N /Y_f.
- A possible treatment is to include k,k' as genuine matrix/operator
  variables (as in LWW's four variables m,n,r,s) rather than as the
  auxiliary coefficient a,b.  The equation k'D-kD'=h(k-k') then has
  four main variables (D,d',k,k') plus factorization variables
  d,ell,d',ell'; this increases the dimensional/operator structure.

No proof yet; the gcd part is solved by a log-power splitting, while the
polynomial-scale k,k' in the major-arc phase is the remaining core.

## 22. Quantitative scaling of QY with k cutoff; finite probe

In LWW the major-arc bound is Q_Y^maj << X Y L^{-A}, where Y is the
dyadic size of the auxiliary band products a,b.  If one treated our k,k'
(up to K=N^{theta'}) analogously as coefficient variables of scale "Y=K",
this would give a bound proportional to N*K, not N, losing a polynomial
factor K and failing the arbitrary log saving.

A finite probe scripts/qy_k_scaling_probe.py computes
    S2(K)=sum_m |G(m)|^2,
    G(m)=sum_{k<=K} sum_{d*ell=km-h, rough, d>U,ell>V}
             mu(d)c_V(ell) W(dell)
at N=4000, h=2, U=V=5, Z=3, bands P1={5,7},P2={11,13,17}, rho=0.5.
Outputs:
  K=5:  S2/N=130.36
  K=10: S2/N=142.75
  K=20: S2/N=175.45
  K=40: S2/N=215.79
This is a finite diagnostic with large constants/noise; it does not verify
a K growth law, but it illustrates that the k-cutoff materially changes
the QY norm and cannot be dropped as a bounded subpolynomial factor.
Analytically, if the major-arc proof loses a factor K as the naive
Y=K scaling suggests, one needs either:
  - a stronger operator/moment bound cancelling k,k' dependence (or
    divisor-switching/large sieve over k), reducing the K loss to a log
    power; or
  - a different arrangement where k,k' enter as factor variables whose
    average moment is log-sized (as in the average divisor function),
    not as fixed auxiliary coefficients Y.
No asymptotic proof yet; the large-k scale obstruction is quantified.

## 23. k,k' as small divisors: where the K loss must be recovered

In the region N=km-h with k<=K=N^{theta'}<N^{1/2}, k is always a
**small divisor** of N+h=km, and the common fraction denominator variable
k is restricted to k<=K<sqrt(N); the cofactor m=(N+h)/k is large
(>=N/K>sqrt N).

In G(m)=sum_{k<=K} ..., k appears as a positive bounded coefficient;
CAUCHY over m produces two copies with the same m, equation
    k'D - kD' = h(k-k')  <=>  (D+h)/k=(D'+h)/k'=m.
The number of (m,k,k') triples with k,k'<=K and D,D'<=N is ~N K
(not N polylog), so unless the operator/moment estimates exploit the
factorization weights mu(d)c_V(ell) and the difference structure
k'D-kD'=h(k-k'), a naive QY bound has an extra polynomial factor K.

Two possible ways to recover the K loss:
1. **Divisor-switching / hyperbola in k**: since k<=K<sqrt N is the small
   divisor of N+h, shift to the large complementary divisor m and use
   average divisor bounds.  For one occurrence of h, average
   tau(N+h)~L; this handles the single sum, but the squared sum over
   (k,k') gives N K pairs and requires a genuine two-divisor moment
   (average of tau_2 correlation at shift h), which is a classical
   shifted divisor problem; a power saving for such correlations with
   our weights would reduce the K factor to log powers.
2. **Treat k,k' as operator variables in the LWW QY**: write the
   determinant as a bilinear form between vectors indexed by (k',D) and
   (k,D') with a kernel supported on the exact fraction equality.
   Then apply a large-sieve/spectral bound (or the LWW primitive-vector
   operator machinery extended to the extra k-variable).  The coefficients
   on k are 1_{k<=K}, so the required operator norm is of a K x N-type
   matrix; uniform norm bounds would replace the naive K count.

What is known/available:
- Average divisor bounds (sum tau(n)^2 ~ N L^3) handle independent
  factorizations, but the QY ties k,k' through common m and shift h;
  a "shifted divisor correlation" bound with arbitrary bounded weights
  on k is exactly the kind of estimate that is not available in classical
  form (it would be a shifted divisor problem of strength comparable to
  the twin parity barrier).
- LWW's operator proof for QY does not have an extra summed variable of
  size K; extending its dimension/operator setup is the concrete
  remaining analytic problem.

Status: the factor-K QY scale is isolated; closing it requires either a
shifted-divisor correlation estimate for the k,k' average with our
weights (a new classical analytic input), or an extension of LWW's
operator framework to the extra summed variable k<=N^{theta'}.

## 24. Diagonal vs off-diagonal in the k-sum (finite probe)

We modified scripts/qy_k_scaling_probe.py to split
    S2(K)=sum_m |G(m)|^2
into diagonal (k=k') and off-diagonal (k!=k') parts:
    Diag = sum_m sum_k |G_k(m)|^2,
    Off  = sum_m sum_{k!=k'} G_k(m) G_{k'}(m).
At N=4000, h=2, U=V=5, Z=3, bands P1={5,7},P2={11,13,17}, rho=0.5:
  K    S2/N      Diag/N   Off/N    logK
  5    130.36    130.36    ~0.0     1.609
 10    142.75    142.75    ~0.0     2.303
 20    175.45    168.52     6.93    2.996
 40    215.79    195.53    20.26    3.689
Observations (finite diagnostic only):
- The diagonal k=k' term dominates; off-diagonal is much smaller and
  positive in this tiny range.
- Diag/N grows slowly (130 -> 196 as K 5->40), plausibly like a divisor
  moment (log N)^C rather than linearly in K; the number of (k,m) pairs
  grows only ~log K, and each contributes an average divisor-square.
This suggests a possible route to recover the factor K:
  * bound the diagonal k=k' part directly by standard divisor-moment
    estimates (average tau^2 ~ L^3, plus log K ~L -> N L^{O(1)}), which
    is absorbable into the target N/L^A if the analytic estimate can
    achieve exponent > that finite log power;
  * control the off-diagonal k!=k' part by the LWW QY operator/phase
    cancellation (its scale in the naive count is NK but may be much
    smaller due to factorization/phase cancellation).
This decomposition is analogous to our earlier FF S2=D+Off random-sign
diagnostics; finite data cannot prove the asymptotic bounds but indicates
that the diagonal part may be log-sized, not K-sized, and the K-loss
problem reduces to the off-diagonal QY estimate.

## 25. Diagonal k=k' is rigorously harmless; only off-diagonal needs QY

We can make the diagonal part of the QY bound unconditional.

Recall
    G_k(m)= W(km-h) * sum_{d|n, d>U, ell>V, rough} mu(d)c_V(ell),
with n=km-h.  Since |W(n)| is bounded by a constant C_K (depending only on
the number K of band sets, fixed), and
    |sum_{d|n} mu(d)c_V(n/d)| <= sum_{d|n} sum_{e|n/d} Lambda(e)
        <= tau(n) log n
(roughness only decreases the sum), we have
    |G_k(m)| <= C_K * tau(km-h) log(km-h).

Therefore the diagonal part is
    Diag = sum_m sum_{k<=K} |G_k(m)|^2
        <= C_K^2 L^2 * sum_{k<=K,m<=N/k} tau(km-h)^2.
Put n=km-h. For each n<=N, the number of pairs (k,m) with km=n+h and
k<=K is at most tau(n+h) (divisors k of n+h). Hence
    Diag <= C_K^2 L^2 * sum_{n<=N+h} tau(n+h)^3
         << C_K^2 L^2 * N L^7  =  N L^{O(1)}
using the standard average sum_{n<=N} tau(n)^3 << N L^7.
(If a sharper average is desired, tau^3 pole order gives log^7; constants
depend only on fixed K,rho.)

Thus the diagonal k=k' contribution is O(N L^C) = o(N) (indeed
O(N/L^{-C})), completely harmless for positivity (no cancellation needed).
It is bounded by a fixed log power, not by the polynomial factor K.

The only part needing the LWW QY/operator cancellation is therefore the
off-diagonal k!=k':
    Off = sum_m sum_{k!=k'} G_k(m) G_{k'}(m),
whose naive count has ~N K pairs (K=N^{theta'}).  Closing the target now
requires only an o(N) bound (some fixed log saving) for Off via the
fraction-equality QY (D+h)/k=(D'+h)/k' and the LWW operator/phase
machinery, not the full arbitrary L^{-A} if a weaker fixed power suffices.

Status: diagonal solved by average divisor moments; off-diagonal QY is
the single remaining analytic object for the signed twin Type II term.

## 26. Finite off-diagonal probe: Cauchy over m destroys the mu sign

scripts/qy_offdiag_cancel_probe.py computes, for N=2000,4000,8000 and
K=N^{0.4}:
  Diag = sum_{m,k} |G_k(m)|^2,
  OffSigned = sum_m sum_{k!=k'} G_k(m)G_{k'}(m),
  OffAbs = sum_m sum_{k!=k'} |G_k(m)G_{k'}(m)|.
Results:
  N      K    Diag/N   OffSigned/N  OffAbs/N   Signed/Abs  Off/Diag
  2000   20   113.36     5.09         5.09      1.0000     0.0449
  4000   27   184.00     7.94         7.94      1.0000     0.0432
  8000   36   219.65     8.60         8.60      1.0000     0.0391
  16000  48   272.66    15.03        15.03      1.0000     0.0551
In this finite range:
- OffSigned=OffAbs exactly (ratio 1.0000): there is NO sign cancellation
  in the off-diagonal terms; the G_k(m) have the same sign (positive)
  for each m.
- OffAbs/N is roughly K/4 (5.1 vs K20, 7.9 vs K27, 8.6 vs K36), while
  Diag/N stays ~113-220; so the off-diagonal absolute sum grows roughly
  linearly with K, consistent with the naive N*K count.
Reason: Cauchy over m squared mu(m) (|mu(m) log m|^2), destroying the
Mobius sign; the remaining divisor convolution sum_{d ell=km-h}
mu(d)c_V(ell) is essentially the positive Lambda(km-h) large-divisor
part. Thus the m-Cauchy QY lacks the mu-sign oscillation that LWW's QY
uses in its factor variables alpha_m=mu(m)...; the positive off-diagonal
cannot be rescued by phase cancellation and only an absolute divisor
moment (which loses K) is visible.

Consequence: the Cauchy-over-m route (§18) is structurally worse for
cancellation.  One should return to a sign-preserving Cauchy, e.g. the
Cauchy over cofactor r in §14/§17, where mu(m) log m remains inside
F_a(r)F_b(r) and the QY weights retain Mobius signs on the factor
variables, even though H(a,r) cofactor weights then require the weighted
moment theorem of §17.  The finite data confirm that dropping mu(m) by
Cauchy over m is not viable for the LWW cancellation mechanism.

## 27. CRITICAL correction: N L^{O(1)} is NOT o(N)

The claim in §25 that Diag ≪ N L^9 = o(N) is wrong: N L^9 is larger than
N by a positive power of log, not smaller.  For the transfer, the error
must be O(N / (log N)^A) for some fixed A>0 (any fixed negative log
saving), while O(N L^C) grows faster than N and is useless.

What §25 actually proves is only that the diagonal has no polynomial K
factor:
    Diag = Σ_m Σ_k |G_k(m)|² << N L^{O(1)}.
But this positive-log bound does not give any saving below N, and after
Cauchy over m the μ(m) sign is gone (squared).  Thus:
- Cauchy over m is NOT viable: it destroys the μ(m) cancellation, leaving
  a positive diagonal of size ~N L^{O(1)} (or positive off-diagonal
  ~N K) and cannot yield N/log^A.
- The finite offdiagonal probe Signed/Abs=1 and Diag/N~100-200 confirm
  that there is no hidden sign cancellation in the m-Cauchy QY.
- We must use the sign-preserving Cauchy over cofactor r (§14/§17), where
  μ(m) remains inside F_a(r) and mediates cancellation between m/k terms.
  The difficulty there is the common-cofactor weight H(a,r)H(b,r) and
  large k,k'<=N^{theta'}; the weighted QY/operator theorem is genuinely
  required to produce a N/log^A saving, not merely an absolute divisor
  bound.

This also means the previous "diagonal solved" conclusion must be
withdrawn: diagonal is only K-free, not log-saving; the entire signed
Type II term still requires genuine cancellation (from μ(m) and/or QY)
to reach N/L^A.

## 28. Simplification: H(a,r) depends only on N=a r

We observed that the cofactor weight from §14,
    H(a,r)=sum_{d|ar,d>U,ell=ar/d>V} mu(d)c_V(ell),
depends ONLY on the product N=a r = km-h, not separately on a and r:
    H(a,r) = H_0(N),   N=a r.
Thus
    T3W = sum_{k<=K,m} mu(m) log m * W(N) H_0(N),   N=km-h.
So W(N)H_0(N) is a single arithmetic coefficient F(N) of the linear
argument N=km-h.  Compare LWW T3: LWW has F_LWW(N)=mu(N+2)W(N+2)
attached to linear product N=mn; our factor weights are
    alpha_k=1_{k<=K}, beta_m=mu(m)log m,
and an extra coefficient F(N)=W(N)H_0(N) on N=km-h.
Equivalently, after expanding W(N)=sum_{a|N}c_a, write N=a r; then
    T3W=sum_a c_a sum_r H_0(a r) F_a(r),
    F_a(r)=sum_{km=ar+h,k<=K} mu(m)logm.
Here H_0(ar) is a function of the product ar, not independent a/r weights.
When Cauchy-squaring over r, the QY common-cofactor weight is
H_0(a r)H_0(b r); equivalently it is a coefficient on the product
variables D=ar, D'=br, i.e. on the factorization values km-h and k'm'-h.

This simplifies the weighted QY: the weights are values of a fixed
arithmetic function H_0 on the arguments (km-h) and (k'm'-h), rather than
arbitrary two-variable cofactor weights.  H_0 is a divisor convolution,
bounded on average by L^{O(K)}:
    H_0(N)=sum_{d ell=N,d>U,ell>V} mu(d)c_V(ell).
Could it be represented as a divisor sum over d of N and absorbed into
the LWW coefficient setup by expanding N=km-h?  Expanding H_0(N)=
sum_{d|N}... introduces divisors of the linear form km-h, analogous to
LWW's expansion of W(N) into divisors a|N; both are divisor sums on the
same argument N.  Thus F(N)=W(N)H_0(N) is itself a (product of two)
divisor-sum coefficient on N=km-h.  The LWW Type II framework attaches
coefficient F to the linear product N (here km-h) and squares over the
common quotient/factor; the remaining task is to include the extra divisor
expansion of H_0(N) together with W(N) and bound the resulting doubled
divisor sums by the same major-arc/operator estimates.

In particular, the earlier H(a,r)H(b,r) common-cofactor weight is just
H_0(D)H_0(D') with D=a r=km-h, D'=b r=k'm'-h, and is a function on the
two product arguments, not a mysterious independent weight.

## 29. Unrestricted k recovers LWW's T3 shift correlation; cutoff is the extra

Write N=km-h.  The factor
    U_K(N+h)=sum_{k|N+h, k<=K} mu((N+h)/k) log((N+h)/k)
is the K-truncated version of the full divisor convolution over k:
    U_infty(N+h)=sum_{k|N+h} mu((N+h)/k) log((N+h)/k).
Renaming m=(N+h)/k, this full sum is
    sum_{m|N+h} mu(m) log m = Lambda(N+h)
(up to sign convention in the von Mangoldt identity; the full convolution
1 * (mu log) = Lambda).

Therefore the unrestricted (k up to N+h) version of T3W is
    sum_N [mu*c_V](N) W(N) Lambda(N+h),
which is exactly LWW's Type II shifted convolution T3 with shift h
(LWW has sum_N [mu*c_V](N) mu(N+2)W(N+2), shift 2 and W on the shifted
argument), except W is on N instead of N+h.  LWW's machinery handles
fixed shifts; the twin has h=2 fixed, so the **shift itself is not the
obstruction**—the only difference is the cutoff k<=K=N^{theta'} in
U_K(N+h).

This gives an alternative decomposition:
    T3W(K) = T3W(all k) - T3W(k>K).
- The full-k term is a fixed-shift type correlation of the form LWW
  treats (aside from placing W on N vs N+h, which could be handled by
  W(N+h) vs W(N) symmetry/coprimality; both are bounded auxiliary weights
  on a linear argument).
- The k>K term has m=(N+h)/k < (N+h)/K ~ N^{1-theta'} (large, not
  obviously small); switching to m small requires a complementary
  hyperbola split, which is essentially the original large-modulus
  truncation problem.

This identifies the k<=K cutoff (i.e. the modulus level theta' in the
twisted EH_mu hypothesis) as the sole extra feature beyond LWW's
fixed-shift Type II correlation for twin primes.  It suggests trying a
symmetric hyperbola divisor switch on k,m to handle k>K, or applying
LWW's fixed-shift T3 estimate directly to the full convolution and
bounding the complementary k>K part by a dual small-m argument.

## 30. CRITICAL correction to §29: full k-sum is Lambda x Lambda, not LWW's Lambda x mu

§29 incorrectly claimed that the unrestricted k-sum recovers LWW's
fixed-shift Type II T3.  Rechecking the factors:
- LWW T3 is
      sum_N [mu*c_V](N) * mu(N+2) W(N+2),
  i.e. a Lambda x mu correlation (one von Mangoldt factor expanded via
  mu*c_V, the other factor is Mobius mu(N+2)).
- Our T3W with unrestricted k is
      sum_N [mu*c_V](N) * Lambda(N+h) W(N),
  because the full k-convolution
      sum_{m|N+h} mu(m) log m = -Lambda(N+h).
  This contains Lambda(N+h), not mu(N+h)!

Equivalently, summing S2 over ALL k (no cutoff k<=K) returns the full
twin correlation
      sum_f Lambda(f) Lambda(f+h),
the very Lambda x Lambda parity-barrier object; not LWW's Lambda x mu.
Indeed the k-cutoff was what converted Lambda(f+h) via divisor split into
a partial mu-weight expression; dropping it undoes that and returns twin
prime correlation.

Consequences:
- The decomposition T3W(K)=T3W(all k)-T3W(k>K) is NOT useful via LWW:
  the "all k" term is the twin-prime Lambda x Lambda sum, at least as
  hard as twin primes (parity barrier), and cannot be handled by LWW's
  fixed-shift Lambda x mu theorem.
- The LWW fixed-shift analogy applies to the **truncated** expression
  with mu(m) weight (complement divisor), not to the full convolution.
- The cutoff k<=K is essential; there is no shortcut by taking full k
  and applying existing LWW results.
- The earlier §29 suggestion to apply LWW directly to the full convolution
  is withdrawn.

This restores the picture before §29: the twin Type II gap is genuinely
the truncated Lambda x mu correlation with growing cutoff k<=N^{theta'},
and cannot be reduced to the known fixed-shift Lambda x mu theorem by
dropping the cutoff.

## 31. Direct finite probe of signed T3W(N,K)

scripts/t3w_signed_truncation_probe.py computes the ACTUAL signed truncated
Type II sum for N=4000,h=2,U=V=5,Z=3, bands P1={5,7},P2={11,13,17},
rho=0.5:
    T3W(N,K)=sum_{k<=K,m} mu(m)log m * A(km-h) W(km-h),
where A(n)=sum_{d ell=n,d>U,ell>V,rough} mu(d)c_V(ell).
Results:
  K      T3W_signed    T3W_abs     Signed/Abs   /N     terms
  5        -47.78       30432.95     -0.0016  -0.012    56
  10      1302.96       32271.21      0.0404   0.326    62
  20      1801.82       35806.65      0.0503   0.450    71
  40      2201.50       38350.90      0.0574   0.550    79
  80      2882.52       41449.83      0.0695   0.721    93
  160     2415.88       43523.09      0.0555   0.604   104
  400     3762.70       45446.44      0.0828   0.941   118
  4002    6041.73       47725.47      0.1266   1.510   178 (full k)
Key observation: the absolute sum is huge (~3-4.7e4) while the signed sum
is 47-6042, giving Signed/Abs only 0.0016-0.13.  Thus the mu(m) sign does
produce substantial cancellation in the actual truncated T3W (unlike the
squared m-Cauchy G_k products of §26!).  At full k the signed sum still
grows (6042~1.5N) in this finite range and has not yet shown asymptotic
saving; but this supports pursuing the signed Λ×μ / LWW QY route rather
than absolute divisor bounds, and shows the μ sign must be preserved as in
the r-Cauchy formulations.
Finite diagnostic only; no asymptotic proof.

## 32. Scaling probe of signed T3W with K=N^theta

scripts/t3w_scaling_probe.py extends the direct signed T3W computation to
multiple N and K=N^theta, same finite setup (h=2,U=V=5,Z=3,
bands P1={5,7},P2={11,13,17},rho=0.5):
theta=0.4:
  N      K    signed/N    abs/N     Signed/Abs
  1000   15     0.5649     4.8072     0.1175
  2000   20     0.1760     7.0763     0.0249
  4000   27     0.3372     9.3307     0.0361
  6000   32    -0.0438    10.9361    -0.0040
  8000   36    -0.3531    12.2070    -0.0289
theta=0.48:
  N      K    signed/N    abs/N     Signed/Abs
  1000   27     0.5649     4.8072     0.1175
  2000   38    -0.0195     7.3356    -0.0027
  4000   53     0.6053     9.8803     0.0613
  6000   65     0.4112    11.5788     0.0355
  8000   74     0.0006    13.1341     0.0000
Finite observations:
- absolute/N grows steadily ~5->12 with N/logN, while signed/N is
  O(1) and oscillates in sign/magnitude (even negative at N=2000/6000),
  showing strong μ-sign cancellation that appears to strengthen with N
  (Signed/Abs drops to 0.003-0.06 at larger N).
- This is consistent with a decaying signed T3W and supports the
  sign-preserving r-Cauchy / weighted QY / spectral methods; it is a
  finite diagnostic only, not proof (small N, fixed bands, constants).

## 33. Finite sign-preserving r-Cauchy QY probe

scripts/qy_r_cauchy_probe.py computes at N=10000, h=2, U=V=5, Z=3,
bands P1={5,7},P2={11,13,17}, rho=0.5:
    G(r)=sum_a c_a A(a r) U_K(a r+h)   (1<=r<=N/min a),
where A is the rough divisor convolution and
    U_K(n)=sum_{k|n,k<=K} mu(n/k) log(n/k).
It compares Qr_signed=sum_r|G(r)|^2 with the absolute-version Qr_abs
(replacing U_K by sum |mu(n/k)log|), and T3W=sum_r G(r).

Outputs:
  K    T3W/N    Qr_signed/N  Qr_abs/N   QrSigned/Abs  T3W^2/(R Qr)
  10    1.585     2271.3      51934.2     0.0437        0.061
  20   -2.975     6403.6     105314.8     0.0608        0.076
  40   -3.723     8158.5     113392.3     0.0720        0.094
  80   -4.552     9533.2     159784.7     0.0597        0.120
  160  -3.805     5492.4     210726.5     0.0261        0.146
Finite observations:
- Qr_signed is 4-7% of Qr_abs, showing strong μ-sign cancellation
  inside the sign-preserving r-Cauchy grouping (unlike the m-Cauchy
  probe where Signed/Abs=1).
- T3W/N stays O(1) (even changes sign) while Qr_signed/N is 2e3-1e4;
  the trivial Cauchy upper bound sqrt(R Qr) is still much larger than
  |T3W| (ratio T3W^2/(R Qr) ~0.06-0.15), so further operator/moment
  cancellation is needed beyond just retaining signs.
- This supports the r-Cauchy/QY route as sign-preserving, while
  quantifying that the QY norm itself must be bounded by the LWW
  operator estimates to obtain a useful saving.
Finite diagnostic only; no asymptotic theorem.

## 34. Within-k vs across-k cancellation finite probe

scripts/t3w_perk_cancellation_probe.py decomposes T3W by k at N=6000,
h=2, U=V=5, Z=3, bands P1={5,7},P2={11,13,17}, rho=0.5:
  t_k = signed contribution for fixed k,
  a_k = absolute sum within k,
  sum_t = sum_{k<=K} t_k,  sum|t_k|,  sum_a = sum_{k<=K} a_k.
Results:
  K     sum_t     sum|t_k|   sum_a    sum_t/sum|t|  sum_t/sum_a
  10   -3350.5    10666.9    56285.0     -0.314       -0.060
  20    -874.4    13548.6    63036.0     -0.065       -0.014
  40     626.7    17018.8    66681.7      0.037        0.009
  80    2346.7    20061.1    70819.5      0.117        0.033
  120   1757.1    20826.1    71701.9      0.084        0.025
  160   2683.3    22289.7    73696.1      0.120        0.036
Observations (finite):
- Within each k there is substantial cancellation already:
  sum|t_k|/sum_a ~0.3 (signs inside fixed-k m sum).
- There is additionally across-k cancellation: sum_t/sum|t_k| is small
  (~0.04-0.12 for K>=40, with changes of sign), showing contributions
  from different k interfere.
This supports needing an operator/QY bound that handles the summed k,k'
structure, not just a termwise per-k bound; it also confirms signs survive
both inside and across k in the actual truncated sum.
Finite diagnostic only; no asymptotic proof.

## 35. Finite QY matrix operator probe

scripts/qy_matrix_operator_probe.py builds the sign-preserving QY matrix
    M_{a,b}=c_a c_b sum_r A(ar)A(br) U_K(ar+h)U_K(br+h)
over the 21 band divisors a at N=5000, h=2, U=V=5, Z=3.
Since M=G G^T with G_{a,r}=c_a A(ar)U_K(ar+h), M is positive semidefinite.
Eigen/norm values:
  K    ||M||_F     spectral radius  trace(M)
  10   1.586e6      1.568e6          2.103e6
  20   7.920e6      7.792e6          1.004e7
  40   1.426e7      1.419e7          1.628e7
  80   1.368e7      1.357e7          1.640e7
Minimum eigenvalues are ~0 (within roundoff -1e-9); all nontrivial modes
are positive.  The matrix is huge compared with N=5000 and does not show
eigenvalue suppression; sign cancellation inside G's entries reduces
Qr_signed/Qr_abs (§33) but M remains PSD with large norm.  Thus a direct
operator norm/Cauchy bound over band divisors is very loose; extracting a
useful N/L^A estimate requires the deeper LWW QY operator/moment
cancellation or spectral method, not just the finite matrix norm.
Finite diagnostic only.

## 36. Finite DFT/spectral representation of T3W

scripts/t3w_dft_spectrum_probe.py computes the exact FFT/DFT correlation
representation of T3W at N=4000,K=40,h=2,U=V=5,Z=3, bands P1={5,7},
P2={11,13,17}, rho=0.5:
  F(n)=sum_{km=n,k<=K} mu(m)logm,
  G(n)=A(n)W(n) (rough large-divisor convolution times band weight),
  T3W=sum_n G(n)F(n+h).
Results:
- direct correlation T3W = 2201.504005
- FFT correlation corr[+h] = 2201.504005 (exact match)
- absolute spectral sum (1/M)sum |Fhat(r)Ghat*(r)| = 47430.118
- |T3W| / spectral_abs = 0.0464 (large spectral cancellation)
- fraction of absolute spectral sum at frequencies:
    |r|<=1: 0.0026; <=5:0.0035; <=10:0.0052; <=50:0.0136.
So the cancellation in T3W is distributed across many Fourier frequencies,
not concentrated in the very low-frequency/major-arc part in this finite
window.  This is consistent with the need for global spectral/Kloosterman
cancellation rather than a simple major-arc main term; finite diagnostic
only.
