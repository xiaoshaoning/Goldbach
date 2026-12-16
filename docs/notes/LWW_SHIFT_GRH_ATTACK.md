# LWW Remark 3: growing shift h<=x under Quasi-RH/GRH

LWW (arXiv:2610.20242v2) prove sum_{p<=x} mu(p+2)=o(pi(x)) and remark
(Remark 3) that the restriction h1=2 should generalize to all h1<=x under
the Quasi-RH for Dirichlet L-functions, leaving details open.  In our
programme GRH for all Dirichlet L is a theorem (Alpoge 2026, OpenAI ERH
Dec 2026), hence Quasi-RH holds.  We inspect what is needed to carry out
Remark 3 and whether it yields twisted EH_mu at h=N.

## 1. What is shift-independent

- Weighted Vaughan decomposition Prop. 2.1 is independent of h; apply to
  F(n)=mu(n+h)R_Z(n+h) times auxiliary weight W(n+h).
- Type I estimates use the Bombieri-Vinogradov theorem for mu in AP
  (3.1), which is a max over all residues a mod q uniformly in q<=sqrt x;
  the congruence n==-h (mod q) is one residue, so the basic BV bound is
  shift-independent.

## 2. Where growing h enters

(i) Coprimality with divisors.
    R_Z(n+h) and auxiliary W(n+h) impose roughness/squarefree conditions
    on n+h; when a divisor d is constructed from R_Z(n+h), primes dividing
    h can create non-coprime degeneracies.  LWW Prop. 6.1 handles fixed h
    with constants depending on prime divisors of h.  For h=h(x)<=x this
    cannot be treated as a constant: one must control divisor sums over
    primes dividing h.  Since tau(h)<=h^{o(1)}, this is sub-polynomial;
    it is not absorbable by a fixed power of log N and must be averaged
    or bounded more carefully.  For h=N, tau(N) can be as large as
    exp(O(log N/log log N)), much larger than any (log N)^A.

(ii) Major arcs / Type II determinant equation.
    LWW reduce T3 to a sum over prime-band products a,b and variables
    m,n,r,s satisfying
        b m n - a r s = 2(a-b)   (h=2).
    The major-arc kernel is H_{-2}(t;a,b) with parameter +2b-2a.
    For general shift h, the corresponding equation becomes
        b m n - a r s = h(a-b)   (or h times similar),
    and the major-arc kernel H_{-h}.  The scale of the RHS grows from
    O(a) to O(h a).  When h<=x, RHS can be as large as X=x (or larger
    compared with dyadic product scales M N ~x); the primitive-vector /
    SL_2 moment estimates in LWW Props 4.3-4.6 were set up with the fixed
    small shift 2, and their congruence/determinant counting estimates
    would have to be redone uniformly in h<=x.  LWW explicitly leave this
    to the reader; no uniform-in-h version is proved.

(iii) Character sums.
    Dirichlet characters modulo q entering Prop. 2.2 originally only for
    q<=(log x)^B (small conductor), using zero-free regions.  Under GRH
    one can bound individual characters at high conductor uniformly, but
    the major-arc / Type I small-denominator sums still need uniformity
    in h through sums over q|h; this is where Quasi-RH is invoked in the
    remark.

## 3. Quantitative saving issue even for h=2

Even for fixed h=2, LWW only prove o(pi(x)) (and Remark 2 expects at best
O(pi(x)/(log log x)^A), not pi(x)/(log x)^A).  Hughes (arXiv:2612.15815)
and OpenAI (2026) later give for fixed h:
    sum_{n<=x} Lambda(n) mu(n+h) << x L^{-1/2+eta} (Hughes),
with a fixed exponent <1/2, not arbitrary A.  For twisted EH_mu required
by Goldbach/Cantarini we need O(N/L^A) for every A>0.  Thus even a
successful generalization of LWW Remark 3 under GRH to h<=x would at
present only give qualitative/saved-fixed-exponent bounds, not the full
arbitrary-log-power target.

## 4. What this does and does not give for Goldbach

- For k=1 Goldbach average term C(N)=sum_{n<N} Lambda(n) mu(N-n), a
  growing-shift GRH/Quasi-RH generalization of LWW/LWW-type estimates
  would give a qualitative bound (and possibly fixed log saving), but not
  the N/L^A saving needed for arbitrary A.
- For general k<=N^{theta'}, the diagonal substitution n=N-km also changes
  the coefficient k and the congruence/roughness degeneracies; it needs
  uniformity in both growing shift N and growing coefficient k, which the
  fixed-form methods do not supply.

Status: LWW Remark 3 under GRH is a plausible route for qualitative
growing-shift cancellation (and hence maybe for the k=1 average term in a
qualitative Goldbach argument), but the quantitative all-A saving and the
uniformity in growing modulus k remain open.  Details of Remark 3 are not
carried out; no proof obtained.
