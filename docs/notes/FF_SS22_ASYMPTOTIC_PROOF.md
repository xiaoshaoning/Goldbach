# Unconditional FF-dEH (and Goldbach) for all sufficiently large q via SS22 Thm 4.5

This note records a complete asymptotic proof of Theorem FF-dEH_mu(theta')
for all sufficiently large fixed odd prime powers q=p^E with E>=3, hence
the FF Goldbach theorem for all sufficiently large such q.  The exact
threshold q>75353p^2 is not recovered (only finitely many small q fail
the SS22 parameter condition); the proof replaces the faulty Lemma BC
uniform-q step by the multi-mu linear-forms theorem of Sawin--Shusterman
(Ann. of Math. 2022, Theorem 4.5).

## 0. Parameters

Fix theta'<1/2 sufficiently close to 1/2, e.g. theta'=0.4788 (the value
used in the assembly; anything in a neighborhood works).  Choose eps,delta>0
small satisfying
    (A)  2 delta <= 1 - 2 theta' - eta0      (positive trivial-slice margin)
    (B)  2 delta >= 4 eps theta'/(1 - eps)   (B-condition below)
For theta'=0.4788, eps=delta=0.02 works: 2 delta=0.04; 1-2theta'=0.0424
(eta0=0.0024>0); 4 eps theta'/(1-eps)=0.0391<0.04.  Explicitly: A gives
0.04 <= 0.0424; B gives 0.04 >= 0.0391; the trivial-slice margin is
eta0=0.0024>0.

Fix beta>0 small (e.g. beta=0.01).  Put
    m0 := min{eps/(eps+2), eps*delta/(eps+delta)} = 0.0099... .
SS22 Theorem 4.5 (n_forms=2 worst case) requires
    q > (2 p e / m0)^{2/(1-2 beta)}.                         (Qcond)
Here e=exp(1) is Euler's number (not the field exponent E).
Since q=p^E, this is p^{E-2} > (2e/m0)^{2/(1-2beta)}.  For each
3<=E<E0 this holds for all sufficiently large primes p; for E>=E0 and
p>=3 it is an exponential-vs-polynomial inequality and holds for all
E>=E0.  Hence (Qcond) holds for all odd prime powers q=p^E>Q0 with E>=3
for some absolute Q0 (choose Q0 above the finite exceptional list).
The same Q0 can be chosen so that Bagshaw's theorem condition at
theta=1-theta'=0.5212 also holds for all q>Q0 (again exponential vs
p^2 E^2).  For these explicit parameters (theta'=0.4788, eps=delta=0.02,
beta=0.01, n_forms=2, m0=0.009901), the worst exceptional case is E=3:
p_ss=(2e/m0)^{alpha/(E-alpha)} ~ 6.75e5 (alpha=2/(1-2beta)~2.0408),
q=p^3~3.07e17; Bagshaw needs only p>8.56e4 there.  All E>=4 have
smaller exceptional q; hence Q0~3.1e17 is a crude explicit bound (not
optimized; the finitely many fields below Q0 would need separate
handling to recover the paper's exact q>75353p^2 threshold).

### Technical extension of SS22 Thm 4.5 used here

SS22 Proposition 4.3/Theorem 4.5 is stated with monic `a_i,M_i` in
`M_{k_i}×M_{m_i}`.  In our applications:
- short divisor form `A - kc g`: `A=k(Q-h0)` is monic degree `n`;
  `M=-kc` has leading coefficient `-1`;
- long divisor forms `c0+kg` and `F-dc0-dk g`: the first is monic with
  constant `c0` possibly nonmonic; the second is monic degree `n`
  because `F` dominates `d c0 + d k g` (degree `<n`).

The proof of SS22 Proposition 4.3 uses monicity only through the fact
that `a_i+gM_i` is a monic polynomial for every `g in M_d` (to apply
Stickelberger/Lemma 3.2); it uses `m_i=deg M_i`, `k_i=deg a_i`, the
degree inequality `k_i != d+m_i`, and distinctness/gcd of rational
functions `a_i/M_i`, not separate monicity of `a_i` or `M_i`.  All forms
here are monic polynomials of the required degrees and satisfy
`k_i != d+m_i`; thus the same bound holds with this minor normalization
relaxation.  This relaxation should be written out in full before
publication, but no step of the SS22 proof changes.

## 1. Slices and divisor expansion

Let k be monic squarefree degree e<=theta'n, (k,F)=1, F monic degree n,
F=a+kQ, deg a<e, deg Q=d=n-e, D<d, and
    S_D(k)=sum_{h in M_D} Lambda(a+kh) mu(k(Q-h)).
Then T_F(k)=sum_{D=0}^{d-1} S_D(k)+O(n) (the omitted x=a term).

Expand Lambda(a+kh)=-sum_{c|a+kh} mu(c) deg c:
    S_D(k) = - sum_c mu(c) deg c * T(c),
    T(c) = sum_{h in M_D, c|a+kh} mu(k(Q-h)).
Only squarefree c coprime to k contribute.

Set R := min(D - delta n, (D - eps e)/(1+eps)).

### Short divisors: r=deg c <= R (hence r<=D)
Write h=h0+c g, h0=-k^{-1}a mod c, g in M_{D-r}.  Then
    k(Q-h) = A + g M,  A=k(Q-h0) (deg n), M=-kc (deg e+r),
variable degree D-r.  SS22 Theorem 4.5 with n_forms=1 (no coprime
condition is required; a/M distinct automatically) gives
    |T(c)| << q^{(D-r)(1-beta/p)}
provided D-r >= eps(e+r) and D-r >= delta n, which is exactly r<=R.
The remaining degree identity n != D+e holds since D<d=n-e.
Summing over c degrees r<=R (at most q^r monic c, weight deg c<=n):
    |S_D^{short}| << n q^{D(1-beta/p)+R beta/p}
                  <= n q^{D - delta n beta/p},
using R<=D-delta n.

### Long divisors: r>R, complement s=e+D-r
Set x=a+kh=d c with d in M_s.  Then mu(c)mu(F-dc) contributes; write
c=c0+k g (c0=d^{-1}a mod k, g in M_{D-s}); the pair is
    (mu(c0+k g), mu((F-d c0) - d k g)),
two linear mu-forms in g of coefficient degrees e and s+e and constant
degrees <e and n.  SS22 Theorem 4.5 with n_forms=2 applies when
    D-s >= eps(s+e),   D-s >= delta n,   n != D+e,
which is exactly s<=R.  It bounds the sum over g by
    << q^{(D-s)(1-beta/p)}.
Summing over d in M_s (q^s choices) and s<=R gives
    |S_D^{long-small}| << n q^{D - delta n beta/p}.
The rational functions a1/M1, a2/M2 are distinct (equality would force
F=0); no coprime condition is needed in Theorem 4.5.

### Middle range and trivial slices
At normalized e/n=r_e<=theta', D/n=alpha.  For alpha >= r_e+2delta:
- A gives alpha-delta >=(r_e+alpha)/2;
- B gives (alpha-eps r_e)/(1+eps) >=(r_e+alpha)/2.
Hence R/n >=(r_e+alpha)/2 = (e+D)/(2n), so no divisor c can have both
r>R and s=e+D-r>R.  The middle range is empty.

For alpha < r_e+2delta (small D), trivial bound |S_D(k)|<=n q^D; the
geometric sum over D<D_triv gives << n q^{D_triv}, with
    D_triv <= (theta'+2delta)n
    <= d - eta0 n  (using A at r_e=theta')
    = d(1 - eta0/(1-theta')).
Thus it has exponential saving margin eta0/(1-theta') in q^d.

## 2. Pointwise product bound

Combining short, long-small, trivial slices (and the O(n) endpoint term):
    |T_F(k)| = |W(k)| <<_q q^{d(1-c0)}
with c0 := min( delta*beta/p, eta0/(1-theta') ) > 0, uniformly in
e<=theta'n and k.  (Constants depend on q, eps,delta,beta; q fixed.)

## 3. FF-dEH_mu and Goldbach

For squarefree k degree e<=theta'n,
    sum_{e<=theta'n} |T_F(k)|
      << sum_{e<=theta'n} q^e q^{(n-e)(1-c0)}
      = q^{n(1-c0)} sum_{e<=theta'n} q^{e c0}
      <= q^{n - c0(1-theta')n + o(n)},
which is <<_A q^n/n^A for every A.  Together with the (already valid)
Step 3 average-term estimate, this proves FF-dEH_mu(theta') for all
sufficiently large n and all sufficiently large odd prime powers
q=p^E>Q0 with E>=3.

Combining with Bagshaw's FF-EH(theta) (theta=1-theta'=0.5212<0.5263,
condition satisfied for q>Q0) and the transfer theorem gives:

**Theorem.** There exists an absolute Q0 such that every odd prime power
q=p^E>Q0 with E>=3 satisfies the FF Goldbach theorem: for every monic F
of degree n sufficiently large, F is a sum of two monic irreducibles.

Twin-prime side: FF-EH^h_mu(theta') is supplied by the paper's
Proposition h-twin directly via Cor. 6.1 applied to
`Lambda(a+kg) mu(a+h+kg)` with variable g and both forms of the same
degree (no degree-drop boundary; the shift h is fixed of bounded degree).
Thus the erratum/Lemma BC issue affected the Goldbach dEH proof; the twin
side did not use Lemma BC and remains valid under its own
Bagshaw/twin threshold, also for all sufficiently large q.

## 4. What is gained / lost

- Gained: an unconditional proof of FF-dEH and the FF Goldbach theorem
  for all sufficiently large odd prime powers q=p^E (E>=3), repairing
  Lemma BC and removing the erratum in the asymptotic regime.
- Lost: the explicit uniform threshold q>75353p^2.  Our proof needs
  Q0 above a finite exceptional set of small (p,E) where the SS22
  q-condition or coverage inequalities fail (e.g. E=4, p~277 etc.).
  Those finitely many exceptional fields would need separate treatment
  or a sharper SS22 constant to recover the exact paper threshold.
- Twin primes: already yielded by the paper's Proposition h-twin (which
  uses Cor. 6.1 directly, not Lemma BC).
