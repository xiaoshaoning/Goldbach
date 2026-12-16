# Z-side programme: current conditional architecture (recorded 2026-12-15)

Goal: binary Goldbach over Z for all sufficiently large even N.

## What is proved / available

1. **GRH** for all Dirichlet L-functions (Alpöge 2026, Lean-checked; ERH for
   Dedekind zeta by OpenAI Dec 2026).  Consequence: for every (a,q)=1,
   psi(x;q,a) - x/phi(q) = O(sqrt(x) log^2 x) uniformly in q (standard).
2. **Huang--Li / Cantarini reduction over Z**: GRH together with
     EH_Lambda(theta):  sum_{q<=x^theta} max_y max_{(a,q)=1} |psi(y;q,a)-y/phi(q)|
                        << x / (log x)^A  for every A
   for some theta > 1/2, plus the twisted diagonal hypothesis (on
     Lambda(x) mu(N-x) in the class x == N mod k, sum over k<=x^{theta'} with
   theta+theta'>1), implies Goldbach for all sufficiently large even N
   (Huang--Li arXiv:2005.03811; diagonal form Cantarini arXiv:2607.09110;
   see Z_ATTACK.md and ff_goldbach_note.tex for the FF analogue in full).
3. **Li--Liu reduction**: c S(N) - G(N) = <T_N v_N, v_N>, ||v_N||<=1; needs a
   bound on ||T_N|| (hypotheses S/R).  Status:
   - R (||T_N|| <= Lambda_N) is claimed false at arbitrarily large even moduli
     (Yilin Liu, Hexagon 2611.00788v1; Lean not_R by Fu; our N=6006 ratio 1.017,
     39270 ratio 0.953).  Dead.
   - S for some h is claimed equivalent to ||T_N||/S(N) -> 0 (Fu's Lean), and
     S implies the Hardy--Littlewood asymptotic for prime pairs (p,p+N)
     (Meng, Hexagon 2611.00966v1) -- a sieve-parity-barrier problem.  Not easier
     than Goldbach.  h(N)=log N form remains open.
4. **Arithmetic tensor geometry (ERH proof) attempt**: closed for our targets;
   the ERH tensor machine needs an excess >= X^{-1/2+eps} with multiplicity cap
   m <= X^{1/2-eps}; EH failure gives excess X^{-theta} < X^{-1/2}
   (BIG_THEOREM_TENSOR.md, TENSOR_IMITATION.md, scripts/big_steps.py).

## The surviving route to the first input EH_Lambda

Kandhil--Languasco--Moree (Math. Ann. 394 (2026) 43, arXiv:2411.19762):
under GRH, Conjecture 2 (uniform pair-correlation bound for zeros of
Dirichlet L-functions: F_q(x,T), F_q^+(x,T) <= phi(q) T x^eps for ALL
1<=q<=x^{1-eps}, x^eps<=T<x) implies

   Theorem 4:  psi(x;q,a)-x/phi(q) << sqrt(x/q) x^eps uniformly q<=x^{1-eps};
   Corollary 5: sum_{q<=x^{1-4eps}} max_a |psi(x;q,a)-x/phi(q)| << x^{1-eps}.

So GRH + Conjecture 2 => EH_Lambda(theta) for every theta<1 (all moduli,
including non-squarefree/composite).

Weakened form (Remark 2): if the error is phi(q) g(q) T x^eps with
g(q)=phi(q)^alpha, 0<=alpha<=1, then Corollary 5 gives the all-moduli EH sum
up to Q <= x^{1/(1+alpha)-4eps}.  Thus for our purpose (any theta>1/2)
alpha < 1 suffices; theta=0.5214 needs alpha < 0.918.  alpha=1 is the
Bombieri--Vinogradov end.

Status of Conjecture 2: open.  Known unconditionally only averaged/Fourier
pair correlation (Yildirim 1991; Chandee--Lee--Liu--Radziwill |alpha|<2;
Baluyot et al.-type results for Dirichlet L), not the pointwise hypothesis.
Weakening (docs/notes/KLM_AVERAGED.md): for the EH consequence the
pointwise-in-q uniformity is not needed; the averaged form AC2
(sum_{q<=Q} max_a sup_{T'<=T} F_q^{(+)}(x,T';a) << Q^2 T x^eps uniformly
for 1<=Q<=x^{1-eps}, x^eps<=T<x) is sufficient by summing the proof of
Theorem 4 over q (no loss in the main exponent).  AC2 remains open.  Current
GRH bounds give AC2 only in the corner T >= x^{1-eps}, Q <= x^{1/2+eps/4}
(KLM_AVERAGED.md sec. 6.1); low moduli Q <= x^{1/2}/log^B are covered by
Bombieri-Vinogradov in the EH sum, so AC2 can be restricted to high moduli;
the remaining gaps are T < x/phi(Q), max_a/off-diagonal character pairs and
the dyadic-scale requirement (KLM_AVERAGED.md secs. 6.1-6.8).

## The still-missing second input

Linear forms in mu / twisted EH_mu over Z:
   sum_{deg?} ... over integers: sum_{k<=x^{theta'}} max_a |
      sum_{x<=N, x==N mod k} Lambda(x) mu(N-x)
      - (1/phi(k)) sum_{x<=N} Lambda(x) mu(N-x) | << N/log^A N.
Over Z this is a two-point correlation of mu (type Chowla/Lambda*mu).
Status update (LITERATURE_2026.md section 5): the ordinary two-point Chowla
conjecture for fixed affine forms with fixed coefficients is now resolved
(OpenAI 2026-09-24, log saving with absolute exponent; Lichtman
arXiv:2611.28392 improves fixed shifts to X/(log X)^{1-eps} and gives shifted
primes pi(X)/(log X)^{1/2-eps}).
NEW (LITERATURE_2026.md section 6): Lu--Wang--Wu, arXiv:2610.20242v2, prove
unconditionally the Hardy--Littlewood--Chowla case sum_{p<=x} mu(p+2) = o(pi(x)),
equivalently sum_{n<=x} Lambda(n) mu(n+2) = o(x).  So fixed-shift Lambda x mu
qualitative cancellation is now available; their remarks suggest the method
applies to general bounded multiplicative functions with BV type, that a
refined O(pi(x)/(log log x)^A) should be possible (now superseded for fixed
forms by Hughes below, which gets x L^{-1/2+eta}), and that the shift may
generalize to all h1<=x under Quasi-RH for Dirichlet L-functions (not carried
out; only h=2 proved).
NEW (LITERATURE_2026.md sec. 6): Hughes, arXiv:2612.15815v1 (Dec 2026),
quantifies fixed-shift correlations: sum_{n<=x} g(a1n+b1) f(a2n+b2)
<< x L^{-1/2+eta} (both Mobius-type << x L^{-1+eta}) for fixed affine forms,
and sum_{p<=x} mu(p+nu) << pi(x) L^{-1/2+eta} (fixed nu != 0), by an
amplifier/tensor method that bypasses LWW's auxiliary weight W.  Fixed
weights/Dirichlet characters of fixed modulus and twists n^{iv} are allowed;
constants depend on the fixed forms/shift (no uniformity in growing shift or
modulus).
What is still missing for our input:
(i) fixed-shift Lambda x mu is now quantitatively available (x L^{-1/2+eta});
(ii) saving x/log^A x for every A (Hughes has one fixed exponent 1/2-eta or
     1-eta);
(iii) arithmetic progressions with growing modulus k <= N^{theta'} and uniform
     max_a, plus the sum over k and the average term for shift h=N.
The concrete new target is to extend Hughes/LWW to growing shift/modulus and
arbitrary log power.
NOTE (unvetted, LITERATURE_2026.md sec. 7.1): Aoki (Zenodo 24093999) gives a
conditional reduction where Goldbach positivity only needs a fixed-endpoint,
fixed-residue, squarefree-modulus absolute sum with saving L^{-3} at level
sqrt(N)(log N)^{12} (no max_a/y, no arbitrary log powers); his signed aggregate is
claimed unconditional via Lee's Sept 2026 manuscript.  Not verified/used yet,
but a potentially much weaker sufficient target for the second input.
Even weaker alternatives in Aoki Sec. 6: one-sided signed moment
`Z(N;K) <= (1-eps)G(N)` (Cor. 6.1), signed modulus partial sums
`sup_{t<=K}|sum_{k<t} mu(k)C_0(N;k)| <= c N/L^2` (Cor. 6.2), or dyadic
second moment `sum_{Q<k<=2Q}|C_0(N;k)|^2 << N^2/(Q L^8)` (eq. (36));
all unproved.
Characteristic-p tools of Sawin--Shusterman have no Z analogue
(Z_ATTACK.md).  The pair-correlation route gives EH_Lambda but not this
second input.

## Summary chain

   GRH (theorem)
   + pair-correlation Conjecture 2 (with loss phi(q)^alpha, alpha<0.918)
        => EH_Lambda(theta>1/2) (all moduli)              [KLM 2026]
   + linear forms in mu / twisted EH_mu (open)            [Huang--Li/Cantarini]
        => Goldbach over Z.

Not viable shortcuts: R (claimed false); S (implies prime pairs, parity barrier);
tensor geometry ERH machinery (square-root barrier); Li--Liu operator models
(numerics in S_HYPOTHESIS_NUMERICS.md).
