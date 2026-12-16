# Imitating the function-field proof over Z: step-by-step template

We lay out the FF proof ingredients and attempt their Z imitation using our
built machinery (GRH + Alpoge D/theta + Alpoge-Furman compression +
OpenAI two-point + integer incidence/exterior homology + Mellin crosscut).

## Step 1. Stickelberger/Pellet: mu(f)=chi(Disc f)

FF: for squarefree f in F_q[T],
    mu(f) = (-1)^{deg f} chi(Disc f),
a rank-one quadratic character sheaf; trace of Frobenius gives mu.

Z imitation:
- Exact combinatorial analogue: chi~(Delta(P_n))=mu(n); exterior algebra
  H_{r-2}(Delta(P_n))=Q[e_{p1} wedge ... wedge e_{pr}], mu=(-1)^r.
- Multiplicative crosscut: rho_s([m])=m^{-s}; V=prod(1-e_p) -> 1/zeta(s);
  L(e_p)=log p e_p maps L -> -d/ds; prime suspension T_p maps to p^{-s}.
- Zeros of zeta/Dirichlet L are poles of rho_s(V) on Re=1/2 (GRH).
Status: multiplicative parity encoded; no finite-order discriminant character
for integer mu; additive convolution not encoded.

## Step 2. Translation line g = r + s^p, derivative collapses

FF: (s^p)'=0, so discriminant/Derivative depends on r; mu(a+(r+s^p)M)
becomes a Dirichlet character in s (SS Lemma 3.2).

Z imitation:
- Alpoge D = q d/dq on q-expansions (or CM theta differential):
  D(q^m)=m q^m; mod p kernel D_p contains q^{pm}, with Cartier C(q^{pm})=q^m.
- On exterior homology D acts on [m]q^m with eigenvalue m and
  D T_p = p T_p D.
- However the parameter is the additive index m in q^m, not an interval
  variable; there is no p-th-power substitution n=r+s^p with derivative
  independent of s on integers. No character identity for mu(n) results.
Status: mod-p Frobenius/Cartier kernel exists formally in the q-series DGA,
but the "translation line -> character" step has no Z analogue.

## Step 3. Derivative fibres g -> g'

FF: ker(g->g')=F_q[T^p]; fibres size q^{-min(m,floor((d-1)/p))}
(SS Prop. 4.1). Many polynomials share derivative.

Z imitation:
- Prime suspension T_p is injective wedge; derivative D on q-series has
  eigen m; kernel mod p selects p|m.
- No large-fibre map on an interval variable; incidence order complex has
  one sphere class per squarefree m. The fiber size over additively varying
  m is trivial.
Status: no analogue of the derivative fibre bound; this is one reason
SS Prop. 4.1/Thm 4.5 cannot be transcribed.

## Step 4. Short character sums over affine boxes

FF: Deligne/Weil purity for rank-one sheaves gives
  |sum_{deg h<t} chi(f+h)| << q^{t(1-beta')}  (SS Cor. 2.7),
provided q is large relative to conductor.

Z imitation:
- GRH (Alpoge 2026/OpenAI ERH 2026) gives individual character prime-sum
  bounds |psi(x;q,a)-x/phi(q)| << sqrt(x) log^2 x.
- Alpoge-Furman finite compression/Gabor/rank-trace and Weil form give
  zero-side trace/HS relations and simple/on-line zero proportions.
- Missing: averaged-over-moduli pair correlation (AC2), uniform max_a and
  sharp height cutoff; the tensor/motivic purity is single-L only.
Status: only individual square-root bounds; no averaged short-sum analogue.

## Step 5. Linear forms in mu / Lambda x mu

FF: SS Thm 4.5 gives
  sum_{g in M_d} prod_i mu(a_i+gM_i) << q^{d(1-beta/p)},
using character orthogonality, gcd counting, CRT, short character sums.
Cor. 6.1 gives Lambda x mu for fixed forms.

Z imitation:
- Fixed-form/fixed-shift results (2026): OpenAI ordinary two-point Chowla
  for fixed affine forms; LWW/Hughes Lambda*mu and mu*mu fixed shifts;
  Lichtman fixed-shift X/(log X)^{1-eps}.
- These cap coefficients/shifts at fixed or sub-polynomial size:
  A>=1000 (optimistic >22), log h<3(log X)^{1/A}, log modulus
  <=O((log X)^{15/A}). No uniformity in growing modulus k<=N^{theta'} or
  growing shift h=N.
- Our incidence/exterior homology gives exact algebraic model, but no
  small-model/cohomological trace with uniform Betti or prime-side HS bound.
Status: fixed-form step imitated; growing-modulus/shift step missing.

## Step 6. Bagshaw averaged EH / bilinear Kloosterman energy

FF: Bagshaw Thm 2.6 extends EH to all composite moduli via bilinear
Kloosterman sums and averaged inversion energy
  sum_F E_{F,k}^{inv}(m) << q^{r+m(k+eps)}+q^{m(2k+eps)};
derivative/Sawin trace machinery supplies the inputs.

Z imitation:
- Alpoge-Furman finite compression + Gabor + rank-trace + Montgomery-Vaughan
  HS second moment;
- Remark 7.2 weighted Farey large sieve over primitive characters mod q<=Q
  with weight (1-q/Q)^2, valid X<=Q^2, gives a low-modulus character-average
  second moment;
- Ordinary large sieve for AP/characters loses N^{theta'/2} under max_a;
- character averaging loses off-diagonal chi1!=chi2 (max_a).
Status: only averaged/diagonal/smooth versions; no AC2 with max_a/sharp T.

## Step 7. Assembly

FF assembly:
  EH_Lambda(theta) + dEH_mu(theta') [theta+theta'>1] => Goldbach;
  EH_Lambda(theta) + EH_mu^h(theta') => twin primes.

Z imitation reaches the same conditional theorem:
  GRH + EH_Lambda(theta>1/2) [AC2] + twisted EH_mu growing modulus/shift
  => Goldbach/twin over Z.
The two missing steps are exactly Steps 4/6 (AC2 averaged pair correlation)
and Step 5 (twisted EH_mu uniform in growing modulus/shift).

## Summary of what is imitated and what is missing

| FF step | Z imitation built | missing |
|---|---|---|
| mu=quadratic discriminant char | incidence/exterior homology + Mellin crosscut | finite pure trace sheaf/character |
| g=r+s^p derivative collapse | Alpoge D mod p / Cartier on q-series | interval parameter substitution |
| derivative fibres | prime suspension wedge/injective | large-fibre bound |
| short character sums | GRH + AF finite compression | averaged AC2/max_a/sharp T |
| linear forms Lambda x mu | 2026 fixed-form Chowla/Lambda*mu | growing modulus/shift uniformity |
| Bagshaw averaged energy | AF HS second moment/Farey large sieve | max_a/off-diagonal/low-modulus full |
| assembly | conditional Goldbach/twin chain | two open estimates |

Thus we have imitated every algebraic/combinatorial step that current Z
tools allow; the obstruction is now purely the two analytic cancellation
estimates.
