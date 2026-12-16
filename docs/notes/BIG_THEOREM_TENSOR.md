# Attempt: prove the big theorem (Goldbach over Z) using arithmetic tensor geometry

Date 2026-12-15. Status: attempted, not proved; the exact obstruction is isolated below.
References: ERH paper (`extended-Riemann-hypothesis-for-Dedekind-zeta-functions.txt`),
ATG (`Arithmetic-tensor-geometry.txt`), Li--Liu (`refs/liu.txt`),
`z_progress.tex`, `TENSOR_IMITATION.md`, `Z_ATTACK2.md`.

## 0. What is to be proved

Big theorem (Z): every sufficiently large even N is a sum of two primes (Goldbach).
What is currently available:
- GRH for all Dirichlet L-functions (Alpoge, Nov 2026): zeros on Re s = 1/2.
- Li--Liu reduction: c S(N) - G(N) = <T_N v_N, v_N>, ||v_N|| <= 1, so Goldbach
  follows from ||T_N|| <= Lam_N / h(N) with h -> infinity, Lam_N = sqrt(S(N) log^3 N/N).
- Anything of the strength GRH gives only ||T_N|| <= C (log N)^2 (their Thm 6.2),
  a factor sqrt(N)/log^{1/2} N too large.
So the big theorem needs a new estimate beyond GRH.  We attempt to obtain it from
the arithmetic tensor geometry that proved ERH (Dec 2026).

## 1. The tensor-geometry machine that gave ERH

The ERH proof has two halves (Theorem 5.5 and Theorem 5.6 of the ERH paper),
both purely about "regular data" (Def. 3.2): a Galois K/Q of degree d, h in G,
a prime q splitting completely in K, a scale X, a multiplicity parameter
m = q^u <= X^{1/2 - eps}, bands L (fundamental domain for x q^Z, |L|_log = log q)
and H (~ log m components).

  Arithmetic bound (Thm 5.5).  If the prime excess
  (3.4)  sum_{p unram, sp/X in L, Frob_v = h^{-1}} (1/d) [K_v:Q_p]/d log p
         >  log q + m^{-1+eps}
  holds, then every admissible tensor family has e(T) = (J(T+) - H(T) - B_low)/n <= o(1).

  Geometric construction (Thm 5.6).  From the band geometry alone (no prime
  estimate), there is an admissible family with e(T) >= (log q /100) A - o(A),
  A = log m.

  Contradiction as A -> infinity.  (1.10) is the model inequality:
  m (log q + delta) <= log H = m log q + A log q  =>  m delta <= A log q.

Quantitative relation actually used: the surplus m*delta must dominate the
allowance o(log m); with delta = m^{-1+eps} one has m*delta = m^{eps} >> log m.
The construction's cost is m^2 (frequency budget (5.3): sum <= n m^{2+50}), and
the scale is limited by m^{2+50} = o(X), i.e. m <= X^{1/2 - eps} (Def. 3.2).
So the machine can only see an excess delta >= m^{-1+eps} >= X^{-1/2+O(eps)}.

## 2. What the target inputs would give

If EH_Lambda(theta) with theta > 1/2 failed at scale N, then some q <= N^theta
and class a has |psi(y;q,a) - y/phi(q)| >= N^{1-theta} log^{-A} N (after
pigeonhole over the moduli).  In log p/p - weighted form this is an excess

   delta_EH  ~  N^{-theta} / log^A N                            (*)

over the expected weighted count (main term ~ N^{-theta} log N of the class).
For theta = 0.5214 (the FF threshold) delta_EH ~ N^{-0.5214}/log^A N.

## 3. Attempt A: run Theorems 5.5/5.6 with the EH excess

Match (*) to the ERH requirement m*delta >> log m with m <= X^{1/2-eps}:
needs delta >= X^{-1/2+O(eps)} log X.  But (*) has delta_EH = X^{-theta} / log^A X
with theta > 1/2.  Then

   m * delta_EH  <=  X^{1/2-eps-theta} / log^A X  ->  0,

and cannot dominate log m.  Equivalently: the EH discrepancy N^{1-theta} is
*smaller than sqrt(N)*; the tensor machine's resolution is exactly the critical
scale X^{1/2}.  Replacing m by a larger value is excluded by m^2 <= X (the
frequency budget (5.3) of Part IV/V; "a frequency of order 1/m already
contributes a factor m").  No manipulation of the auxiliary prime q helps:
delta_EH is absolute, while log q is the main term of the band.

## 4. Attempt B: combine all moduli first, then apply the machine once

The EH-failure statement is about the sum over q <= N^theta of the maximal
discrepancies, which is >= N / log^A N.  If this total could be realized as one
band excess (absolute size >= 1/log^A N after weighting by 1/p), we would have
m*delta >> log m easily (m = N^{1/2-eps} gives m delta >> 1), beating the
square-root barrier.  This is the only conceivable loophole.  It fails
structurally:

(i) The excess inequality (3.4) of the ERH paper is for a single Galois
    extension K/Q, one conjugacy class C of h^{-1} (one Frobenius condition),
    and one multiplicative band E = union_{s in H} (s/X)L.  A congruence
    p = a_q (mod q) is a Frobenius condition in Q(zeta_q); to combine all
    q <= N^theta one must take K = Q(zeta_M), M = lcm_{q<=N^theta} q, of
    degree d >= phi(M) >= exp(c N^theta).  All quantities in Thm 5.5 are
    normalised by 1/d and by the class weight 1/|C|; the "arbitrarily large
    fixed q" and the threshold for X are allowed to depend on the regularity
    constants (d included), so the required threshold X_0(d) is no longer below
    X = N for d = exp(c N^theta).
(ii) A union of classes C_i cannot be fed to the tag test: the Frobenius class
    controls the local fact "h(z)^p = z mod v" (Section 3.2/9); its weight
    F_C is 0/1 on a single class, and there is no single local datum whose
    Frobenius indicator is "exists q <= N^theta: p = a_q mod q".
(iii) The band E is a union of <= m^B intervals in log scale (Def. 3.2); the
    discrepancy *locations* y_q of the max over y are arbitrary integers, and
    their count is ~ N^theta, far exceeding m^B unless m^{2B} >= N^{theta}
    (possible only with a different cost budget; the same budget is used in
    the tensor construction).

So the multi-modulus excess cannot be packed into the single-structure theorem.

## 5. Attempt C: tensor geometry directly on T_N

T_N = P_N - D_N - K_N is an operator on a Hardy strip built from L'/L of odd
characters mod N (P_N), a diagonal sum over primes (D_N), and a beta kernel
(K_N).  Arithmetic tensor geometry acts on finite tensors by geometric
functionals H, J, P with an adelic product formula (Theorem 4.2: the total
saving from divisibility at finite places is bounded by the archimedean size).
T_N's kernel has no such finite tensor description: its entries are sums over
all primes n = m mod N, n != m (the off-diagonal piece) and analytic
continuation terms.  Truncating the sums at some height H gives a finite
matrix but:
- the archimedean functional H is additive/convex on tensor factors; it
  cannot average over the phi(N)/2 odd characters (a direct sum of phi(N)/2
  tensors costs the sum of their sizes -- this is the triangle inequality that
  only reproduces the GRH bound O((log N)^2));
- the p-adic saving in Thm 4.2 needs divisibility of every entry by p with
  multiplicities; T_N's entries are rational combinations of L-values with no
  such divisibility structure (the only divisibility is the trivial one from
  the definition of the characters, which does not beat the diagonal term).
So no faithful tensor model of T_N and no new bound.

## 6. Where the big theorem stands

The tensor-geometry ERH proof is sharp at the sqrt(X) barrier: it needs an
excess delta >= X^{-1/2+eps} and has multiplicity budget m^2 <= X.  The Z-side
inputs needed for Goldbach are:
  - EH_Lambda(theta), theta > 1/2: excess X^{-theta} < X^{-1/2} (Attempt A);
  - linear forms in mu: a signed two-point correlation; tensor functionals are
    one-sided (Attempt C/direct, TENSOR_IMITATION.md);
  - twisted EH_mu: reduces to the above.
The only way the big theorem follows from the tensor machinery as it stands is
to strengthen its multiplicity budget from m^2 <= X to m^{1+o(1)} <= X (so that
m ~ X^theta, theta up to nearly 1, becomes admissible), or to average the
functional over families of moduli.  Neither is available in the Dec 2026
papers.  Hence the attempt stops here: no proof of the big theorem from tensor
geometry.
