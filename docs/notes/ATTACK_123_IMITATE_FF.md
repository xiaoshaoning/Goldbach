# Attacking items 1,2,3 by imitating the function-field proof

## Item 1: Twin twisted EH_mu (imitate FF Cor. 6.1 over k)

FF template:
- Fix squarefree k of degree e<=theta'n and residue a.
- Substitute x=a+k y; get two linear forms Lambda(a+k y) and mu(a+h+k y)
  in y of degree d'=n-e.
- SS Cor. 6.1 gives, uniformly in k (with q fixed and alpha condition),
      |sum_{deg y=d'} Lambda(a+k y) mu(a+h+k y)| << q^{d'(1-c)}
  with c>0 independent of k,a,h and degree; summing over all k of degree e
  (q^e choices) gives
      sum_{e<=theta'n} q^e q^{(n-e)(1-c)} = q^{n(1-c(1-theta'))},
  exponential saving (beats every n^A).

Z imitation attempt:
- Write n=a+k m (twin shift), forms a1=a2=k, b1=a,b2=a+h in m;
  determinant -kh; reduced cofactor problem fa=1,nu=h fixed.
- Fixed-form Hughes/LWW gives, for FIXED k,a,h,
      sum_{m<=N/k} Lambda(km+a) mu(km+a+h) << (N/k)(log N)^{-c}
  with a fixed log exponent c (<1/2) and implied constant depending on k,a.
- The exact FF-style summation over k would be:
      sum_{k<=N^{theta'}} (N/k)(log N)^{-c} << N(log N)^{1-c},
  losing only a log power IF constants/saving are uniform in k and c can be
  made >A+1 for every A.
- Obstructions quantified:
  * constant dependence: Hughes proof multiplies by a1*a2-type factors
    (interval rescale a1=k; character/congruence mass <=3^{omega(k)} after
    gcd splitting, average log^O); Type I large sieve requires
    k<=exp(c L^kappa)=N^{o(1)}, far below N^{theta'}.
  * arbitrary log power: final theorem exponent capped at 1/2-eta
    (Lambda*mu) or 1-eta (mu*mu), not all A.
  * signed twin version reduces to Type II determinant equation
      k m - d ell = h.
    LWW Prop 4.2 primitive-vector engine is structurally suitable but must
    be adapted to fixed shift h, four-variable mu/roughness weights, and
    cutoff k<=K.
- This is the closest direct imitation of Cor. 6.1; missing theorem is a
  uniform-in-growing-k fixed-shift Lambda x mu estimate with arbitrary log
  saving (or the adapted fixed-h LWW determinant theorem plus Type I and
  small-k split).

## Item 2: Goldbach diagonal (imitate FF diagonal slice)

FF template:
- F=a+k Q, x=F-k z; for fixed k degree e<=theta'n, sum over z of
  Lambda(F-kz) mu(kz). On coprime part mu(kz)=mu(k)mu(z); forms in z have
  coefficient k degree e and variable degree d=n-e; condition deg k <=
  alpha deg z with alpha=theta'/(1-theta').
- SS Cor. 6.1 / Thm 4.5 gives q^{d(1-c)} with c uniform in k; multiply
  q^e choices of k and sum -> exponential saving q^{n-...}.

Z imitation attempt:
- n=N-k m, forms m and N-km; mu(N-n)=mu(km). For k=1:
      C(N)=sum_{m<N} Lambda(N-m) mu(m),
  a fixed-shift correlation with shift h=N (growing) and coefficient -1.
- For general k<=N^{theta'}, coefficient k grows and constant N grows;
  number of terms N/k.
- Needed uniform theorem:
      sum_{m<=N/k} Lambda(N-k m) mu(m) << (N/k)(log N)^{-A}
  uniformly in k<=N^{theta'} (and for k=1) or a signed/divisor-switched
  variant.
- The FF proof used uniformity in k from fixed q and degree inequality; Z
  has no such parameter.  Two possible imitation routes:
  (a) LWW/Hughes Remark 3: they expect the fixed-shift h=2 proof to extend
      to general shift h_1<=x under Quasi-RH for Dirichlet L-functions.
      In our programme GRH for all Dirichlet L is a theorem, hence Quasi-RH
      holds.  If LWW's proof can be made uniform in shift h up to x (and
      coefficient k up to x^{theta'}), this would cover k=1 growing shift
      and perhaps the coefficient k in Λ(N-km).
  (b) Decompose N-km by divisors/complement using the same weighted
      Vaughan as item 1; the determinant equation becomes k m + n = N,
      linear in n but with variable coefficient k and growing constant.
      No current Type II engine handles growing shift N/coefficient k.
- This route is strictly harder than item 1 and remains open; LWW
  Remark 3 under GRH is the most concrete lead.

## Item 3: AC2 / EH_Lambda (imitate FF EH via Bagshaw/Sawin)

FF template:
- Trace-function/sheaf machinery converts mu to quadratic discriminant
  characters on p-th-power lines; short character sums (Deligne) give
  square-root cancellation uniformly in boxes; bilinear Kloosterman and
  averaged inversion energy give averaged EH beyond 1/2 for all moduli.

Z imitation attempt:
- Replace Stickelberger discriminant character by Weil explicit formula /
  finite compression of Weil's Hermitian form (Alpoge-Furman):
  * Gabor/Poisson identity is the exact finite-compression analogue of
    character orthogonality/box decomposition;
  * rank-trace inequality + trace/HS second moment is the analogue of the
    Betti/trace bound;
  * Remark 7.2 weighted Farey large sieve over primitive characters is the
    analogue of Bagshaw's averaged bilinear energy.
- What fails:
  * FF character sums give uniform bounds for EVERY fiber/character, then
    sum; AF rank-trace gives a LOWER bound on rank of the positive part
    from HS upper bound, not an UPPER bound on the pair-correlation form F_q;
  * AF Remark 7.2 gives diagonal character averages with smooth modulus
    weights (1-q/Q)^2 and X<=Q^2, not max_a and sharp height cutoff T;
  * AC2 needs
      sum_{q<=Q} max_a sup_{T'<=T} F_q(x,T';a) << Q^2 T x^eps,
    and even replacing max_a by average over a loses phi(q) or sqrt(phi(q))
    in recovering EH via Cauchy.
- Imitation would require a **uniform finite-compression theorem** for the
  AP Weil form giving an upper HS bound with max_a and sharp T; no such
  theorem exists.  This is the Z counterpart of the FF short character sum
  for every fiber, which is genuinely missing.

## Summary

- Item 1: direct FF-style summation over k works formally and yields
      N(log N)^{1-c} L^{O(1)},
  but needs uniform constants in growing k and arbitrary log exponent A;
  determinant-engine adaptation is the sharp target.
- Item 2: Goldbach diagonal needs growing shift N and coefficient k; possible
  lead is LWW Remark 3 under Quasi-RH (available via GRH theorem), otherwise
  open.
- Item 3: AC2 needs Z analogue of uniform per-fiber character sums; AF/Farey
  provide diagonal/smooth/lower-rank analogues only; no upper max_a sharp-T
  theorem yet.
