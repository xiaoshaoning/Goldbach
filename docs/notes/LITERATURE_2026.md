# 2026 literature notes relevant to the Z-side (recorded 2026-12-15)

Web check.  Status labels are what the sources claim; nothing here was independently
verified except where noted.

## 1. Li--Liu spectral hypotheses R and S: 2026 claims and consequences

- **R fails (claimed).** Yilin Liu, "Failure of the Li--Liu spectral hypothesis R
  under Dirichlet GRH" (Hexagon 2611.00788v1, 2026-11-21, 4 pages, AI-generated
  note partly re-checked): under Dirichlet GRH, for every fixed D>0 and
  0<eps<1, each sufficiently large interval [X,2X] contains at least
  X exp(-(log X)^eps) even N with sqrt(N) ||T_N|| > (log N)^D; each such N has
  at least (log N)^D representations as a sum of two distinct primes.  The proof
  isolates a matrix entry where the continuous model cancels and the two
  arithmetic terms have different Buchstab densities.
- **Finite Arb witnesses.** Wentao Meng, "On the Li--Liu Spectral Hypotheses for
  the Binary Goldbach Problem" (Hexagon 2611.00966v1, 2026-11-29):
  - (1) interval-ball evaluation of Rayleigh quotients certifies ||T_N|| > delta_N
    at N=2^15, 2^16, 2^17, 2^18 (these are finite violations; our N=6006 ratio
    1.017 and N=39270 ratio 0.953 are the same phenomenon).  A finite violation
    does not refute R (an eventual statement), but Yilin Liu's note does.
  - (2) Polarizing the Hardy quadratic-form identity at shifted smooth weights
    shows Hypothesis S implies the Hardy--Littlewood asymptotic for prime pairs
    (p, p+N) of even difference N (and m∓n=jN), a problem subject to the classical
    sieve parity barrier.  So S is at least as hard as prime-pair asymptotics;
    it is not a "cheap" substitute for R.
  - (3) Along N=2^k, S requires a specific two-term asymptotic for the odd-character
    second moment of (L'/L)(1/2+c/logN,chi)(L'/L)(...), agreeing with the
    unitary ratios recipe of Conrey--Farmer--Zirnbauer; numerical normalized
    residual |E_N|/logN falls from ~1e-3 (N<=2^18) to below 3e-5 at N=2^28.
  - (4) T_N is unitarily equivalent to a weighted cumulative prime-pair discrepancy
    operator on L^2((0,inf),dX/X); Selberg's upper-bound sieve and Schur's test
    control the window XY <= bN^2, leaving signed cancellations across
    bN^2 < XY < N^{6 log log N} as the remaining difficulty (absolute-value
    kernel bounds diverge).  34 core finite identities/inequalities are Lean 4
    verified; code at github.com/whenpoem/li-liu-spectral-hypotheses.
- **Lean claims (Fu, commit 56090686, github.com/RaymondVoldemortFu/li-liu-spectral-hypotheses-lean).**
  Machine-checked-only claims: local GRH at every modulus and not_R; "some
  admissible h fail S, h(N)=log N remains open"; S for some h is equivalent to
  ||T_N||/S(N) -> 0 along eligible even moduli (`some_actual_S_iff`); existence
  criteria `some_S_iff`, `some_S_iff_single_scale`; under GRH, Li--Liu Thm 6.2
  gives ||T_N|| << (log N)^2.
- **Shoal tracking page** (shoal.club/shoal/goldbach-spectral-bridge, 2026-12):
  R is refuted in Lean by Fu (not independently reviewed); the implication
  GRH + S => Goldbach is Lean/Comparator checked; h=log N form of S is
  equivalent to ||T_N|| <= S(N)/(2 log N sqrt(1-eta_N)); cofinal norm excess
  negates it; "S remains open".  It also notes Huang--Li (2020) already derived
  binary Goldbach from an Elliott--Halberstam-type hypothesis.
- **Relation to our computations:** `scripts/settle6006.py` gave
  ||T_6006||/Lambda_6006 = 1.017 +/- 0.003 and our new runs give 0.953 at 39270,
  0.757 at 43890, 0.792 at 46410 (docs/notes/S_HYPOTHESIS_NUMERICS.md).  This is
  consistent with both the finite witnesses and the claim of infinitely many
  R-violations.  The surviving spectral target is S, but by Meng (2) it implies
  prime-pair asymptotics, so it is not an easier route than Goldbach/twin
  primes themselves.

## 2. Pair correlation of zeros of Dirichlet L-functions => Elliott--Halberstam

- N. Kandhil, A. Languasco, P. Moree, "Pair correlation of zeros of Dirichlet
  L-functions: a possible path towards the conjectures of Chowla,
  Elliott--Halberstam and Montgomery", Math. Ann. 394 (2026), Paper No. 43.
- Statement: assuming GRH and a pair correlation conjecture for the zeros of
  Dirichlet L-functions, they prove Montgomery's conjecture on the error term in
  the prime number theorem in arithmetic progressions; as a consequence the
  Elliott--Halberstam conjecture holds (and they discuss a Chowla path).
- Exact hypothesis: Conjecture 2 is the upper bound (enough for the derivation)
  F_q(x,T) <= phi(q) T x^eps and F_q^+(x,T) <= phi(q) T x^eps, uniformly for
  every a coprime to q, for ALL q with 1 <= q <= x^{1-eps} and x^eps <= T < x
  (no prime restriction; `F_q` sums over pairs of characters mod q, symmetrised
  over positive and negative zero ordinates, so zeros at 1/2 cause no extra
  hypothesis).  Under GRH + Conjecture 2:
    Theorem 4: psi(x;q,a) - x/phi(q) << sqrt(x/q) x^eps uniformly for
    1 <= q <= x^{1-eps} (Montgomery's corrected conjecture);
    Corollary 5: sum_{q<=x^{1-4eps}} max_a |psi(x;q,a)-x/phi(q)| << x^{1-eps}
    (this is the all-moduli EH statement, including non-squarefree/composite
    moduli such as the [b^2,d] appearing in the Huang--Li transfer).
- Weaker form with a loss `g(q)`, `1 <= g(q) <= phi(q)`: replacing
  `phi(q) T x^eps` by `phi(q) g(q) T x^eps` in Conjecture 2 gives (Remark 2):
    (a)  psi(x;q,a) - x/phi(q) << sqrt(x g(q)/q) x^eps;
    (b)  #{chi mod q : L(1/2,chi)=0} << (q g(q))^{1/2+eps};
    (c)  if g(q) = phi(q)^alpha, 0 <= alpha <= 1, then
         sum_{q<=Q} max_a |psi(x;q,a) - x/phi(q)| << x^{1-eps}
         for Q <= x^{1/(1+alpha) - 4 eps}.
- With GRH now a theorem (Alpoge 2026; OpenAI ERH, Dec 2026), the remaining
  hypothesis is the pair-correlation conjecture (with loss g(q)=phi(q)^alpha)
  for zeros of Dirichlet L-functions.  For our target `EH_Lambda(theta)` with
  theta = 0.5214, part (c) only needs alpha < 1/theta - 1 = 0.918 (any alpha<1
  suffices for some theta>1/2); alpha=1 is the trivial/Bombieri-Vinogradov end.
- It still does not supply linear forms in mu / twisted `EH_mu`; those remain
  open (Z_ATTACK2.md).

### 2.1 Known unconditional pair correlation for Dirichlet L-function zeros

- There is an unconditional analogue of Montgomery's theorem for Dirichlet
  L-functions (Baluyot-Goldston-Suriajaya-Turnage-Butterbaugh style; see the
  Glasnik Matematicki preprint pGM7479), and averaged-over-characters pair
  correlation results (Yildirim 1991; Chandee-Lee-Liu-Radziwill for averages
  over q and chi in |alpha|<2), but these establish only the averaged/Fourier
  side and do not prove the pointwise pair-correlation hypothesis needed above.
- So the route reduces EH to a still-open pair-correlation statement.

### 2.2 Weakening: averaged over moduli suffices for the EH consequence

Read the full paper (`refs/klm/klm_2411_19762.pdf`); see
`docs/notes/KLM_AVERAGED.md`.  The pointwise-in-q form of Conjecture 2 can be
replaced by an averaged form: for fixed eps>0, uniformly 1<=Q<=x^{1-eps},
x^eps<=T<x,
    sum_{q<=Q} max_{(a,q)=1} sup_{T'<=T} F_q^{(+)}(x,T';a) << Q^2 T x^eps  (AC2).
Summing the proof of Theorem 4 over q (Cauchy-Schwarz against 1/phi(q)) gives
Corollary 5 at the same strength, hence EH_Lambda(theta) for every theta<1.
AC2 is still open (existing averaged results are for fixed test functions /
restricted ranges, not the full short range x^eps<=T<x).  It is the exact
weakened target for the first Z input.

## 3. Other spectral reformulations

- Chunping Zeng, "Conditional Approaches to the Binary Goldbach Conjecture:
  Spectral Hypotheses and a Directional Spectral Non-Concentration Assumption"
  (Zenodo 24413658, 2026-11-20): defines a directional non-concentration
  hypothesis D constraining the maximal spectral weight of the Riesz vector;
  claims D is strictly weaker than S/R.  Conditional, no proof of Goldbach.
- Zenodo 25154463 (2026-12-13) on fourth character moments and spectral
  delocalization in the Li--Liu framework; conditional.

## 4. Unvetted claims (not counted as results)

- Zenodo records claiming unconditional Chowla or Elliott--Halberstam
  (e.g. 2025-06 Zenodo 15665198 with an "Organized Complexity" axiom system;
  a 2026-05 ResearchGate "unconditional proof of Chowla" via 2-adic profiles)
  were not verified; no referee status; not used in the project.
- arXiv:2610.06471 "Chowla conjecture for the truncated Mobius function over
  F_q[t]" (Chatterjee) — function-field truncated version; not directly our Z
  target.



## 5. Ordinary two-point Chowla conjecture resolved (2026)

- **OpenAI**, "Ordinary two-point correlations of multiplicative functions"
  (2026-09-24, github.com/openai/math; 70+ pp.):
  - Theorem thm:q-affine: there is an absolute c>0 such that for every fixed
    integers a1,a2 >= 1, b1,b2 >= 0 with a1 b2 - a2 b1 != 0, there is
    C = C_{a1,a2,b1,b2} with
       | sum_{1<=n<=X} lambda(a1 n + b1) lambda(a2 n + b2) | <= C X/(log X)^c
    for all real X>=3.  No coprimality condition on coefficients.  The proof
    first obtains the same saving for lambda(n) lambda(n+h) in each fixed
    residue class modulo each fixed positive integer (including nonunit and
    zero classes); complete multiplicativity gives the affine conclusion.
    Taking a1=a2=1, b1=0, b2=h resolves the ordinary two-point Chowla
    conjecture with logarithmic saving.
  - Theorem thm:elliott: binary corrected Elliott conjecture for ordinary
    averages of bounded multiplicative functions f1,f2 under uniform
    nonpretentiousness of one factor; fixed shifts and fixed residue classes.
  - Part III verifies the Liouville and Mobius specializations.
  - Caveats stated by the paper: implied constant need not be effective, c is
    absolute, and there is NO uniformity for coefficients growing with X.
  - Lean 4 formalization exists (openai/math, lean/OAI/NumberTheory/TwoPoint/,
    Lean v4.34.1): `Main.lean` proves `liouvilleLogSaving`,
    `binaryCorrectedElliott`, `affineCorrectedElliott`; the quantifier order
    `∃c ∀a₁a₂b₁b₂ ∃C ∀X` confirms the constant depends on the coefficients
    (see LEAN_FORMALIZATION.md).
- **Lichtman**, "Improved bounds for the binary Chowla conjecture"
  (arXiv:2611.28392, 2026-11-20): for Mobius and every 0<eps<1,
       sum_{n<=X} mu(n) mu(n+1) <<_eps X/(log X)^{1-eps},
    with the remark that the proof techniques apply equally with the Liouville
    function and with any fixed shift h != 0.  Companion result:
       sum_{p<=X} mu(p+2) <<_eps pi(X)/(log X)^{1/2-eps}.
    Improves OpenAI's fixed absolute exponent c to 1-eps for fixed shifts
    (Lichtman notes that optimising OpenAI's method suggests c ~ 10^-5).
- **Status for our Z-side target (twisted EH_mu / linear forms in mu):**
  fixed affine forms with fixed coefficients and fixed residue classes are now
  covered (qualitatively, log saving with absolute exponent).  What the
  Huang--Li/Cantarini Z-transfer needs is stronger/different:
  (i) correlation of Lambda with mu (Lambda*mu type), not only mu*mu;
  (ii) uniformity in moduli k up to N^{theta'} and in the target F, i.e.
       coefficients N,k that grow with X (the OpenAI paper explicitly asserts
       no uniformity for growing coefficients);
  (iii) arbitrary log-power savings N/log^A N (Huang--Li/Cantarini ask for all
       A), not a single absolute power of log.
  Uniformity details checked in the OpenAI manuscript (quantitative/08-affine.tex,
  07-spectral.tex):
  - affine forms reduce exactly to a PROGRESSION bound for lambda(m)lambda(m+h)
    in the class m == c0 mod l with l=a1 a2, h=|a1 b2 - a2 b1|;
  - the logarithmic exponent c = delta/(6WA) is absolute (A,W are absolute
    constants; delta=1/200), independent of the coefficients; but the implied
    constant and the threshold X0 depend on h and l, with no explicit
    uniformity asserted;
  - the paper mentions Tao--Teravainen quantitative progression estimates
    allowing slowly growing coefficients OUTSIDE an exceptional set of scales;
    not all cutoffs, not polynomial growth, and not the uniform-in-h,l bound
    our transfer needs.
  - QUANTITATIVE THRESHOLD IN h (from quantitative/07-spectral.tex):
    L=(log X)^{1/A} with A >= 1000 absolute, M=ceil(e^{103L}),
    R_L = h e^{100L+1}; the block averaging requires N >> M > R_L, i.e.
       h < e^{3L-1}  <=>  log X >> (log h + 1)^A  (up to constants).
    Thus for growing shift h = N^{theta'} and X = N the requirement
    log N >> (theta' log N)^A is impossible for A>=1000.  This is a
    precise form of the failure of uniformity in the growing shift; it is
    not just an unspecified constant.
    Follow-up (docs/notes/OPENAI_THRESHOLD.md), checked against the full
    text (refs/openai_two_point/final.pdf): the cap is structural.
    Lemma 3.1 (bounded independence, Braverman) forces A > 2(C_1+1) >> 1,
    and A > 22 even with t bounded (from the e^{-L^{11}} error target);
    A = 1 would need an interval longer than X.  Prop. 8.4 needs
    log h < 3(log X)^{1/A}; moduli are capped at log k <= O((log X)^{15/A}).
    Both the growing shift h = N and the growing modulus k <= N^{theta'}
    of the twisted EH_mu input are structurally out of range.
  Further gap detail: already the k=1 average term of the diagonal transfer is
       T_F = sum_{x<N} Lambda(x) mu(N-x) ~ sum_{p<N} (log p) mu(N-p),
  a shifted-prime correlation with shift N GROWING with the cutoff.  OpenAI's
  theorem and Lichtman's Theorem 1.2 are for fixed coefficients/shifts (the
  implied constant depends on them); they give no uniformity in the shift.
  Likewise the k-sum needs modulus k up to N^{theta'} growing, and the
  Lambda x mu correlation rather than mu x mu.  So the new theorems break the
  finite-coefficient two-point parity barrier and give a new tool; they do not
  yet prove the twisted EH_mu input.

## 6. Web check (2026-12-15): Hardy--Littlewood--Chowla for shifted primes

Search via OpenAlex / arXiv API surfaced one major new result directly relevant
to the second Z-side input:

- **G. Lu, Z. Wang, J. Wu, "On the Hardy--Littlewood--Chowla conjecture"**,
  arXiv:2610.20242v2 (Oct 2026; copy in `refs/hlc/`).  Unconditionally proves
  the Hardy--Littlewood--Chowla conjecture for shift 2:
      sum_{p<=x} mu(p+2) = o(pi(x)),
  equivalently (their (1.3)) sum_{n<=x} Lambda(n) mu(n+2) = o(x).  This is the
  parity-barrier model case; the proof combines a Vaughan decomposition with
  auxiliary weights, a Mobius Bombieri--Vinogradov theorem, character--Mellin
  estimates, and a large Type II / major-arc analysis.
  Remarks in the paper:
  (1) the method is "very likely applicable to general bounded multiplicative
      f ... satisfying the Bombieri--Vinogradov type, such as the Liouville
      function";
  (2) removing the auxiliary weight should give a refined
      O(pi(x)/(log log x)^A) for any A>0 (log-log saving, not pi(x)/log^A x);
  (3) the shift may generalize to all h1 <= x under Quasi-RH for Dirichlet
      L-functions (details left to the reader; only h1=2 is proved).
  Impact on our twisted EH_mu input: fixed-shift Lambda x mu qualitative
  cancellation is now available (a major new tool); Hughes below supplies a
  quantitative fixed-form log saving `x L^{-1/2+eta}` (and `x L^{-1+eta}` for
  two Mobius-type factors), superseding the expected log-log refinement of
  Remark 2.  Still missing for our input: (i) saving `x/log^A x` for every A,
  (ii) arithmetic progressions with growing modulus `k <= N^{theta'}` and
  uniform `max_a`, (iii) uniformity in growing shift `h=N` and the outer
  `k`-sum.

- **S. D. Hughes, "Two-point Chowla and multiplicative functions at shifted
  primes"**, arXiv:2612.15815v1 (9 Dec 2026; copy in `refs/hughes/`):
  quantifies the LWW method for fixed affine forms.  For `0<eta<1/2`,
  `sum_{n<=x} g(a1 n+b1) f(a2 n+b2) << x L^{-1/2+eta}` uniformly in
  multiplicative `f` with `|f|<=1` when `g` is of Mobius type on large primes;
  `<< x L^{-1+eta}` when both factors are Mobius/Liouville type (Theorems 1-2).
  Also compares `sum_{p<=x}(log p) f(p+nu)` with the sifted Cramer model to
  error `O(x L^{-1/2+eta})` (Theorem 3; fixed `nu != 0`), giving
  `sum_{p<=x} mu(p+nu) << pi(x) L^{-1/2+eta}` (Corollary 10).  Uses an
  amplifier + tensor moment bound, bypassing LWW's auxiliary weight `W`.
  Allows bounded weights/Dirichlet characters of fixed period and twists
  `n^{iv}`, `|v|<=xL^{-2}` (Remark 45); constants depend on the fixed
  forms/shift (Remark 44), so no uniformity in growing shift/modulus.  Lean
  4.35 formalization exists.

Other 2026 items found in the same search:
- J. Li, J. Liu, arXiv:2606.05224v2: unconditionally Proposition (1+1.9)
  (N = p + r q with r=1 or prime) and (1-1.75); under EH the exponents improve
  to 1.4; a new pathway between (1+2) and (1+1) (not Goldbach itself).
- S. Menon, arXiv:2607.15574: improved bounds for multiplicative functions in
  almost all short intervals; improved averaged Chowla bound (M-R-T method).
- T. Wright, arXiv:2609.35950: conditional on a Siegel zero, EH-type average
  over q~Q to Q < x^{16/31 - nu} (under GRH no Siegel zero, so not used here).
- T. Anderson et al., arXiv:2608.22297: twisted function-field Chowla and the
  strong Van der Waerden conjecture (n>=40).
- M. Cantarini, arXiv:2607.09110v2 (Dec 2026 update): weighted averages of the
  Mobius-twisted EH discrepancy with Sobolev/Hoelder--Zygmund weights.

## 7. Second web refresh (2026-12-15, after Hughes)

OpenAlex search restricted to post-2026-11 results for
(i) averaged pair correlation over moduli / `max_a`,
(ii) Montgomery pair correlation for `|alpha|>2`,
(iii) shifted-prime `Lambda x mu` with growing shift or AP:

- No new vetted arXiv theorem was found closing the AC2 `max_a` or
  `T < x/phi(q)` gaps, or the growing-shift/modulus twisted `EH_mu` input.
  The relevant new vetted item remains Hughes arXiv:2612.15815v1 (already
  recorded above; fixed affine forms, fixed period characters, `xL^{-1/2+eta}`
  and `xL^{-1+eta}`).
- Other arXiv hits in the window are peripheral to these gaps: e.g.
  B. Liu, "On a complete written proof of the Generalized Riemann Hypothesis
  for Dirichlet L-Functions" (arXiv, 2026 -- GRH is already assumed in our
  bookkeeping), and Achenjang--Woo on prime values of linear forms (unrelated).
- Several unvetted Zenodo/Hexagon preprints appeared with titles close to our
  missing inputs, e.g.:
  * M. Aoki, "A single fixed-endpoint Mobius input for the Goldbach reduction"
    (Zenodo 2026);
  * B. M. Arneth, "Signed Prime Mobius Correlations and a Conditional Route to
    Binary Goldbach" (Zenodo 2026);
  * K. Lin, "Subexponential Prime-Modulus Bombieri--Vinogradov Bounds for
    Two-Point Chowla Correlations..." (Zenodo 2026);
  * A. Droll, "Goldbach's conjecture holds for all but `O(X^{0.129})` even
    numbers up to X" (Hexagon 2026).
  These are unvetted/not peer-reviewed (same category as the earlier unvetted
  Zenodo items in sec. 4); not used in the project.  They are noted only as
  watch items in case independent verification appears.

### 7.1 Aoki's fixed-endpoint note (unvetted Zenodo, 5 Nov 2026)

M. Aoki, "A single fixed-endpoint Mobius input for the Goldbach reduction",
Zenodo 24093999 (DOI 10.5281/zenodo.24093999; copy in
`refs/unvetted/aoki_24093999.pdf`).  Read in full; **unvetted preprint**, not
used as a theorem in the project, but it isolates a potentially weaker
sufficient input for Goldbach.

- **Conditional Theorem A:** let `L=log N`,
  `C_0(N;k) = sum_{n<N, n==N (k)} Lambda(n) mu(N-n) (log(N-n))^0 - C(N)/phi(k)`
  (`C(N)=C_0(N)`).  Assume uniformly for all sufficiently large even `N`:
      sum_{k<K, (k,N)=1, k squarefree} mu^2(k) |C_0(N;k)| << N / L^3,
  with `K = sqrt(N) (log N)^{12}` (or `K=N^{1-eps}` for any fixed `0<eps<1/2`).
  Then `R(N) >= N/L` and `PP(N) >= N/L^3` (Goldbach prime pairs).  No estimate
  for `C_1(N;k)` (the log-weighted discrepancy) is required; no cancellation
  assumption on `C(N)` is needed.  The hypothesis concerns a **single
  endpoint** `n<N`, a **single residue class** `N mod k`, **squarefree**
  moduli coprime to `N`, and only a fixed saving `L^{-3}` (no `max_a`, no
  `max_y`, no arbitrary log powers).
- **What is claimed unconditionally in the note:** via divisor switching, the
  signed aggregate `sum_{k<K,(k,N)=1} mu(k) C_j(N;k)` (`j=0,1`) has arbitrary
  logarithmic saving for `K=N^{1-delta}`, `0<delta<1/2` (Section 4), and this
  bypasses the separate `mu log` input in Cantarini's fixed-endpoint
  formulation.  The remaining absolute-value sum (5) is still assumed; the
  note does not prove Goldbach.
- **Dependencies/caveats:** the cancellation, residual relation, and
  fixed-endpoint absolute-value sufficient condition are stated to appear in
  Y. Lee's online manuscript `github.com/soke91/arithmetic-convolution-fields`
  (commit 791369e, Sept 2026; also unvetted).  The note reports computer checks
  of finite partition/exponent routines (Revision 11), not of the analytic
  hypothesis (5).  The author thanks H. Li and Y. Lee for comments.
- **Relevance:** if the note's reduction is correct, the second Z-side input
  for Goldbach positivity is substantially weaker than the twisted
  `EH_mu` in Huang--Li/Cantarini: only a fixed-endpoint, fixed-residue,
  squarefree-modulus absolute sum with fixed saving `L^{-3}` at level
  `sqrt(N)(log N)^{12}` would be needed.  It is still an absolute-value sum over
  growing moduli of `Lambda(N-ky)mu(y)`-type correlations, and our
  Hughes/LWW fixed-form results do not supply it (growing coefficient `k`,
  backward orientation), but it is a more concrete target than the full
  arbitrary-log-power `max_a` hypothesis.  Requires independent specialist
  verification before use.

### 7.2 Cross-check of the Lee manuscripts cited by Aoki (GitHub commit 791369e)

Fetched from `github.com/soke91/arithmetic-convolution-fields` at commit
`791369e23ffe` (saved as `refs/unvetted/lee_P1_mobius_fixed_class.pdf` and
`refs/unvetted/lee_P2_no_go_divisor_switch.pdf`); both are **unsubmitted**
working papers (README: "not submitted"):

- **P1**, *A fixed-class Mobius-weighted estimate and a residual relation in
  the Huang--Li Goldbach reduction*: proves using divisor switching +
  Bombieri--Vinogradov that the fixed-class sum underlying Huang--Li's `E4`
  (a **signed** `mu(k)`-weighted aggregate) is `O_A(N (log N)^{-A})`
  uniformly in the truncation point, and derives the residual relation
  `E3(alpha) = r(N) - S(N)N - sum_{n<N} Lambda(n)mu(N-n) + O_A(...)`, i.e.
  equivalence to Huang--Li's equation (22) at that error scale.  The abstract
  explicitly says: "this mechanism concerns the signed fixed-class combination
  only and does not establish the full EH_mu hypothesis"; "No unconditional
  progress toward Goldbach is claimed."  This is the precise content Aoki
  cites; it does **not** prove Aoki's absolute-value hypothesis (5).
- **P2**, *A support-based obstruction to termwise Bombieri--Vinogradov
  extraction in a Mobius--prime convolution*: for weights `w` whose
  `b = mu * w` is supported below `N^{-1/2-epsilon}`, termwise BV controls the
  residual only with coefficient loss `|b_1|/|B_w| >= exp(c sqrt(log N))`,
  exceeding every fixed log power; under `EH(N^E)` a similar exponential loss
  remains.  The paper explicitly restricts scope (not an impossibility for all
  weights; no bound for `C(N)` or Goldbach).  This is consistent with our
  conclusion that divisor switching does not give an absolute-value twisted
  estimate.

Thus the Aoki note is a conditional reduction whose sole remaining absolute
hypothesis (5) is not proved by Lee's manuscripts; it is a potentially weaker
target, not new progress on Goldbach.

### 7.3 Audit of Aoki's conditional Theorem A proof

Read Sections 3-5 and the proof of Theorem A:

- Lemma 3.1 (`weighted-interval calculation`) applies ordinary Bombieri--Vinogradov
  with maximal endpoint (13) to the square-divisor expansion of `mu^2(N-n)`
  after truncating `b <= B = L^{M+9}`; the cubefree modulus multiplicity is
  `c(z)=2^{omega(v)}`, bounded on average; Cauchy--Schwarz against
  `sum e_N(z)/z` gives the stated error when `N/K ~ sqrt(N) L^{-12}` (K = sqrt(N)L^{12}).
- Lemma 3.3 (modulus truncation, credited to Y. Lee) handles the discarded
  tail via a direct multiplicity bound `sum_{[b^2,d]>B_0^2} 1/phi([b^2,d]) << B_0^{-1}`;
  Lemma 3.4 chooses `T=L^5, B_0=L^{9/4}` and gets error `E(N)=N L^{-5/4}=o(N/L)`
  from ordinary BV.  For `D=12`, `N/K = sqrt(N)/L^{12}`; the
  condition `N/K ~ N L^{-12}` is met.
- Proposition 5.1 gives the exact identity
  `R(N) = S(N)(N - C(N)) + W(N;K) + O(E(N))`,
  `W(N;K)=sum_{k<K,(k,N)=1} mu(k)(log k)^0 C_0(N;k)`, via the divisor identity
  `sum_{k|m} mu(k) log k = -Lambda(m)` and the complementary-divisor switch.
- Under hypothesis (5), `|W(N;K)| <= L sum_{k<K} mu^2(k)|C_0(N;k)| <= N L^{-2}`;
  with `G(N) >= c_G N/L` (Proposition 5.2), `R(N) >= G(N) - O(E(N)+N L^{-2}) >= N/L`.
- Internal arithmetic is consistent, assuming the standard scalar lemmas
  (8)-(11) and BV.  No gap was found in the conditional implication; the
  absolute-value hypothesis (5) is used only where displayed, and is not
  proved in the note or in Lee's manuscripts (Lee P1 proves the signed
  aggregate; P2 gives a no-go for low-support termwise extraction).  So
  Theorem A is a credible conditional reduction pending independent
  specialist review, with (5) as the (weakened) open input.

### 7.4 Aoki's Section 6 weaker sufficient conditions

Aoki also records weaker alternative inputs (still unproved; Section 6):

- **Corollary 6.1 (one-sided logarithmic moment):** if for some fixed
  `0<eps<1`, `Z(N;K) <= (1-eps) G(N)` for all sufficiently large even `N`
  (with the `K=sqrt(N)(log N)^{12}` cutoff), where
  `Z(N;K)=sum_{k<K,(k,N)=1} mu(k) log(K/k) C_0(N;k)`, then Goldbach follows
  (`R(N)>>N/L`, `PP(N)>>N/L^3`).  This is a **one-sided bound on a signed
  aggregate**, not an absolute-value sum.
- **Corollary 6.2 (modulus partial sums):** it suffices that
  `sup_{1<=t<=K} |A_N(t)| <= c N/L^2` with `c <= c_G/4`, where
  `A_N(t)=sum_{k<t,(k,N)=1} mu(k) C_0(N;k)` (signed cumulative sum over
  moduli).  Condition (5) implies this eventually.  Note `A_N(K)=D_0(N;K)`
  is already unconditionally small (Theorem 4.1), but the values at smaller
  modulus cutoffs `t` are not controlled by that; Aoki's exact identity
  `Z(N;K) = int_1^K A_N(t) dt/t` shows why the partial-sum condition is the
  remaining point.  A localized signed difference `A_N(K_2)-A_N(K_1)` is
  unconditional above `K_1 >= sqrt(N)(log N)^{12}`; the square-root scale
  below remains open.
- **Dyadic second-moment sufficient condition (eq. (36)):** for
  `B_0(N,Q) = sum_{Q<k<=2Q, k<K, (k,N)=1} mu^2(k)|C_0(N;k)|^2`, it suffices
  that `B_0(N,Q) << N^2/(Q L^8)` uniformly in dyadic `Q<K` and even `N`;
  Cauchy--Schwarz gives `N/L^4` per block, and `O(L)` blocks give (5).
  Aoki notes the elementary bound `|C_0(N;k)| << N L/Q` only gives
  `B_0(N,Q) << N^2 L^2/Q`; the extra cancellation is not supplied by
  ordinary BV (sequence `Lambda(n)` rather than `Lambda(n)mu(N-n)`).

Thus the sharpest reduced targets for the second input are now:
one-sided signed moment (32), signed modulus partial sums (34), or the
dyadic second moment (36); all are unproved and wait for a new cancellation
mechanism (Hughes/LWW fixed-form results still do not supply growing `k` or
the backward orientation).

### 7.5 Attempt at Aoki's dyadic second moment (36)

Recall `T_N(k)=μ(k)Σ_{m<N/k}Λ(N−km)μ(m)` and
`C₀(N;k)=T_N(k)−C(N)/φ(k)` for squarefree `k` coprime to `N`.  Expanding the
square in
    B₀(N,Q) = Σ_{Q<k≤2Q, (k,N)=1} μ²(k)|C₀(N;k)|²
gives three pieces:

1. **Centering piece** `C(N)² Σ_{Q<k≤2Q} 1/φ(k)²`.
   Since `Σ_{Q<k≤2Q} 1/φ(k)² ~ 1/Q`, this is `≍ C(N)²/Q`.  With only the
   trivial `|C(N)|≤N` it is `~ N²/Q`, which misses the target
   `N²/(Q L^8)` by **eight log powers**.  The quantitative saving for
   `C(N)=Σ_{n<N}Λ(n)μ(N−n)` is not available: this is the backward-shift
   `Λ×μ` correlation; LWW/Hughes cover only positive fixed shifts, and LWW
   Remark 3 for `h≤x` is qualitative/unwritten.  Already this piece blocks
   (36) with current tools.
2. **Uncentered piece** `Σ_k |T_N(k)|²`.
   Swapping the `m`-sums gives a double sum over `m1,m2` with `μ(m1)μ(m2)`
   and inner weight `Σ_{k~Q} Λ(N−km1)Λ(N−km2)` over squarefree `k`; this is
   a prime-pair correlation in a growing modulus, not a classical BDHT sum
   (BDHT applies to `Σ_a |Σ_{n≡a(q)}Λ(n)|²` and does not contain the extra
   `μ(N−n)` weight).  Expanding `Λ` via `Λ=μ*deg` introduces `d`-moduli and
   products `kd`; the absolute square and sum over `k` cancel the signed
   divisor gains (the same mechanism as our AC2 and Lee P2 no-go).
3. **Cross piece** `-2 Re (C(N)/φ(k)) conj(T_N(k))`: requires an average of
   `T_N(k)` against `C(N)`, again unavailable.

The elementary pointwise bound `|C₀(N;k)| ≤ N L/Q` gives
`B₀(N,Q) ≤ Q*(N L/Q)² = N² L²/Q`, exactly Aoki's elementary bound; the
extra `L^{-10}` needed is not supplied by ordinary BV/large sieve.

A second obstruction appears in the modulus-uniform condition (34): the
signed bound at a single cutoff `t` comes from Lemma 3.1 only when
`α:=N/t ≤ sqrt(N) L^{-D_M}`, i.e. `t ≥ sqrt(N) L^{D_M}`.  For the fixed
positivity cutoff `K = sqrt(N) L^{12}`, this covers only `t ≥ K` (the
endpoint itself); cutoffs below `sqrt(N)` have `α > sqrt(N)` and leave the
range of ordinary BV (the small-divisor scale `N/t` is beyond the square-root
barrier).  So proving the uniform partial-sum bound (34) needs the missing
cancellation precisely below the square-root scale, not a rearrangement of
Theorem 4.1.

Conclusion: (36) contains as a subproblem the quantitative backward-shift
`Λ×μ` bound (via `C(N)`) and the growing-modulus prime-pair second moment;
both are open.  The dyadic second-moment target is weaker than (5) but still
beyond current methods.

## 8. Third web refresh (gaps-focused, 2026-12-16)

Searched OpenAlex and arXiv for the remaining gaps:
(a) averaged pair correlation / `max_a` / `alpha>2` for Dirichlet L-zeros;
(b) `T < x/phi(q)` / off-diagonal `Lambda x Lambda` in AP;
(c) fixed-endpoint Mobius-Goldbach reductions, twisted `EH_mu`, growing shifts
    or moduli, and uniform Chowla.

- **No new vetted arXiv theorem** closes any of these gaps.  arXiv queries for
  Goldbach+Mobius and Bombieri-Vinogradov+Mobius returned no post-Sep-2026
  vetted items; pair-correlation/Chowla searches returned only already-recorded
  items (LWW, Hughes, Lichtman, KLM) or unrelated papers (e.g. simple zeros of
  zeta: arXiv:2610.08965, 2609.02882).
- Peripheral/possibly relevant vetted items:
  * H. Ebadi, "Hooley's hypothesis R* Beyond the Polya-Vinogradov barrier:
    uniform square-root cancellation via dipole energy, SL4-monodromy, and
    direct moment estimates" (arXiv 2026) -- concerns squarefree numbers in
    AP (Hooley R*), not our `Lambda x Lambda`/`mu x Lambda` diagonal input.
  * B. Wang, "Some asymptotic formulas related to the Mobius function of
    higher order", Canad. Math. Bull. (2026) -- higher-order Mobius
    asymptotics, not fixed-endpoint twisted discrepancy.
  * I. F. Anderson, "An Almost-All Theorem for a Restricted Goldbach Sum
    over Arithmetic Progressions with Explicit Unconditional Constants"
    (2026) -- almost-all, not every even N.
- New **unvetted** items (Zenodo/Hexagon; not used, watch list only):
  * B. M. Arneth, further PIHR-Goldbach notes (XVIII, XIV, XV, XXV, XXVII,
    XIX, etc.) on signed Mobius-prime correlations/endpoint dispersion;
  * K. Lin, "Elementary 6/13 and spectral 5/11 bounds for trilinear
    Mobius-Kloosterman sums and unconditional sharp-cutoff Goldbach
    correlations" (Zenodo 2026);
  * G. C. Stamp, "On Signed Mobius Correlations in a Binary Goldbach
    Research Framework" (Zenodo 2026; explicitly leaves a signed
    large-divisor correlation open);
  * L. Arzeno, twin-prime Lean 4 note assuming Lichtman's bilinear estimate
    and BV for mu (Zenodo 2026).
  None supplies the `max_a`/`T<x/phi(q)` AC2 input or the growing-shift/modulus
  absolute twisted estimate; no independent verification found.

## 9. Targeted web refresh: second-moment / coprime-restricted FF boundary

Searched OpenAlex and arXiv (2026-12) for estimates on
`S2(F,e)=sum_{deg k=e}|W(k)|^2`, `W(k)=mu(k) sum_{z:x=F-kz monic,(k,z)=1}
Lambda(F-kz)mu(z)`, and for averaged pairs `(Lambda,mu)` in arithmetic
progressions over function fields.

- **Closest vetted results (not a direct closure):**
  * W. Sawin, "Square-root cancellation for sums of factorization functions
    over squarefree progressions in F_q[t]", Acta Math. 233 (2024), no. 2
    (arXiv:2102.09730) — proves level-of-distribution estimates for `mu`,
    `Lambda` and divisor functions over squarefree progressions; level -> 1
    and saving -> square-root as `q -> infinity`.  This is the strongest
    averaged factorization-function technology available, but it is a
    large-`q` averaged estimate for linear progressions and does not give the
    fixed-`q`, `k`-averaged coprime-restricted second moment needed here.
  * J. P. Keating and Z. Rudnick, "Squarefree polynomials and Mobius values
    in short intervals and arithmetic progressions", Algebra Number Theory 10
    (2016) — variance/second-moment formulae for Mobius/squarefree values;
    main terms/variance in short intervals/AP, not a coprime-restricted
    `Lambda x mu` boundary bound.
  * S. Baier and A. Bhandari, "Variance of primes in short residue classes for
    function fields" (arXiv:2208.07173; Int. J. Number Theory 2024) —
    variance of primes (`Lambda`) in hybrid AP/short intervals; no `mu`
    twist on the second factor and no coprime restriction.
  * P.-Y. Bienvenu and T. H. Le, "Linear and quadratic uniformity of the
    Mobius function over F_q[t]" (Mathematika 2019; arXiv:1711.05358) —
    Mobius orthogonality to linear/quadratic phases; not a modulus-averaged
    `Lambda x mu` second moment.
  * C. Bagshaw, "Bilinear Kloosterman sums in function fields and the
    distribution of irreducible polynomials" (Canad. Math. Bull. 2024) and
    Bagshaw-Shparlinski, "Energy bounds, bilinear forms and their
    applications in function fields" (FFA 2022) — bilinear/energy technology
    for primes/irreducibles, but no coprime-restricted `W(k)` second moment.
  * W. Sawin and M. Shusterman, "Mobius cancellation on polynomial sequences
    and the quadratic Bateman-Horn conjecture over function fields" (Invent.
    Math. 2022) — short-sum/polynomial-sequence cancellation; does not supply
    the growing-modulus `k`-average at fixed `q`.

- **New 2026 arXiv preprints (unvetted, watch only):**
  * E. Fouvry, I. E. Shparlinski, P. Xi, "Short sums of the Mobius function
    over function fields" (arXiv:2610.28822) — power saving for Mobius sums
    over short coefficient boxes below the Polya-Vinogradov threshold via
    Burgess/stratification; not an averaged `k` second moment.
  * A. Chatterjee, "Chowla Conjecture for the truncated Mobius function over
    F_q[t]" (arXiv:2610.06471) — two-point Chowla for truncated Mobius,
    fixed `q`, via Kubilius/Brun sieve; not a coprime-restricted `Lambda x mu`
    estimate.
  * H. Gou, V. Y. Wang, M. W. Xu, "Landau's problems through ratios of
    L-functions" (arXiv:2611.18825) — claims unconditional function-field
    Goldbach and prime-pair asymptotics over sufficiently large fixed odd
    fields using Sawin's squarefree-progression estimates and discriminant
    cohomology.  If vetted this is highly relevant to the FF Goldbach theorem
    (overlaps/supersedes `q>75353 p^2`), but it is unvetted and does not
    directly address the fixed-q coprime-restricted second moment.
  * L. Milicevic and Z. Randelovic, "Mobius function is strongly orthogonal to
    polynomial phases over F_p[t]" (arXiv:2512.17633; GAFA 2026) — additive
    phase orthogonality, not AP/modulus second moments.

See also `COHOMOLOGY_TAIL_ATTEMPT.md` for the detailed mapping attempt from
Gou--Wang--Xu's discriminant-cohomology tail to Lemma BC/S2.

### Exact theorem statements audited (2026-12-15)

**Sawin, Acta Math. 233 (2024), arXiv:2102.09730:**
- Theorem 1.1 (Prop. 8.3): for `0<theta<1`, prime power
  `q>e^2(1+theta)^2/(1-theta)^2`, `m<=theta n`, squarefree `g in M_m`,
  `a in (F_q[t]/g)^x`,
  `|sum_{f in M_n, f=a mod g} mu(f)| = O((q^{n-m})^{1-delta})`,
  with `delta = 1/2 - log_q(e(1+theta)/(1-theta))` (positive for large q).
- Theorem 1.2 (Prop. 8.16): for `q>4^{1/(1-theta)}(1/(1-theta)-1/2)^2 e^2`
  and the same `g,a`,
  `|sum_{f=a mod g} Lambda(f) - q^n/phi(g)| = O((q^{n-m})^{1-delta})`,
  `delta = 1/2 - log_q(2^{theta/(1-theta)} e(1+theta)/(1-theta))`.
- These are **single-function levels of distribution in squarefree
  progressions**, with `q` large relative to `theta` and `delta -> 1/2` as
  `q -> infinity`.  They do not directly bound the `Lambda x mu` product
  `W(k)`, and at `q=3,5` (our probes) the stated thresholds fail (`q` must be
  much larger; for theta near 1/2, roughly `q>e^2*4~29` for `mu` and
  `q>16 e^2~118` for `Lambda`).  Hence they do not supply the fixed small-`q`
  bound needed for the Lemma BC step at `q>75353p^2` in the form stated.

**Gou-Wang-Xu, arXiv:2611.18825 (unvetted, 2026-11-13):**
- Theorem 1.5 (Polynomial Goldbach): for every fixed odd prime power
  `q>10^{200}` and every monic `N` of degree `d>=3`,
  `sum_{F in M_{d-1}} Lambda(F)Lambda(N-F) = q^{d-1} S_q(N)
   + O_q(q^{23d/24})`.
- Theorem 1.6 (Polynomial prime pairs): for fixed odd prime power
  `q>10^{200}`, every nonzero `h in F_q[T]` of degree `<n`,
  `sum_{F in M_n} Lambda(F)Lambda(F+h) = q^n S_q(h) + O_q(q^{23n/24})`.
- Proof (Section 7) uses Sawin [Prop. 8.16 at level `theta=5/6`] for short
  divisors `deg C<=5n/6`, and a discriminant-cohomology / Das-Howe
  inclusion-exclusion argument for the long-divisor tail `deg C>5n/6`.
  It does not use or prove the `T_F(k)`/Lemma BC bound; it gives an independent
  route to FF Goldbach/prime pairs in the huge-field range `q>10^{200}`
  (weaker threshold than our `q>75353p^2` claim), and is unvetted.
- It does not address the coprime-restricted second moment `S2` or the
  fixed-`q` Lemma BC gap.

- **Conclusion of search:** no found theorem directly proves the
  coprime-restricted `k`-averaged second moment `S2 << q^{n+o(n)}` or removes
  the Lemma BC coprimality obstruction at fixed `q`.  Sawin (2024) is the
  closest tool; applying it would need a fixed-small-`q`/squarefree-progression
  product version with the `mu(kz)` coprimality and variable-degree
  `k ~ n/2` boundary built in.  Gou-Wang-Xu (unvetted) independently proves
  FF Goldbach in the `q>10^{200}` range but does not close our gap.

## 10. Web refresh: Betti bounds / cohomological constants (2026-12)

Targeted search on effective Betti bounds, discriminant complements,
Newton polytopes, and short trace-function sums.

- **X. Pan, D. Zhang, X. Zhang, "Asymptotic Betti bounds for hypersurfaces
  in a singular variety" (arXiv:2601.20179, 2026, unvetted):** proves for a
  degree-`d` hypersurface `Y subset X subset P^N` (possibly singular `X`)
  `b(Y) <= 3 deg(X) d^n + C d^{n-1}` (`n` ambient dimension; improvement
  to `deg(X) d^n + C d^{n-1}` for lci `X`), asymptotically sharp, and
  analogous bounds for constructible sheaves.  Implication: there is no
  generic cohomological improvement over `d^n` Betti growth; for a
  degree-`~2d` discriminant hypersurface in `D` coefficient variables the
  generic Betti bound is `Theta((2d)^D)`, matching the Deligne obstruction
  found in `COHOMOLOGY_BETTI_ATTEMPTS.md` sec. 3.  A better bound would
  require special structure of this particular discriminant slice.
- **H. Hu, J.-B. Teyssier, "Estimates for Betti numbers and relative
  Hermite-Minkowski theorem for perverse sheaves" (arXiv:2502.11060,
  2025, unvetted):** Betti numbers of constructible/perverse sheaves in
  char `p` bounded in terms of rank, stratification, and highest
  logarithmic conductor `lc_D(L)` by a polynomial of degree
  `max{i,2n-i}` in `lc_D(L)`.  For our rank-one tame quadratic-discriminant
  local system on a `D`-dimensional family, `lc_D(L)` is controlled by the
  discriminant degree `~2d`, giving at best `O(d^D)` Betti bounds (degree
  `D` in middle cohomology).  Uniform in families and independent of
  `ell`, but no fixed base `<sqrt(q)` as `d -> infinity`; constants still
  cannot meet `q>75353 p^2` uniformly in `n`.
- **D. Wan, D. Zhang, "Betti number bounds for varieties and exponential
  sums", Adv. Math. (2026), doi:10.1016/j.aim.2026.110852:** published
  version of Betti/point-count bounds for varieties and exponential sums;
  relevant to effective Weil bounds but same degree^dimension scale.
- **W. Sawin, M. Shusterman, "Short sums of trace functions over function
  fields and their applications" (arXiv:2512.24080, 2025, unvetted):**
  near-square-root cancellation for short sums of trace functions over
  `F_q[u]` for large enough fixed `q`, squarefree moduli, slopes<=1 at
  infinity, no Artin--Schreier geometric monodromy factors.  Special case:
  function-field Hooley `R^*` for short Kloosterman sums.  It does not
  cover products with `mu`/`Lambda`, our varying modulus/coprime affine
  box, or the fixed-class incidence second moment.
- **J. S. Ellenberg, M. Shusterman, "Averages of arithmetic functions over
  conductors of function fields", Forum Math. Sigma (2026):** Galois
  extension/conductor averages for fixed sufficiently large `q`; not a
  pointwise `Lambda x mu` affine-box or incidence second-moment estimate.
- **W. Sawin, "Square-root cancellation for sums of factorization functions
  over short intervals in function fields" (Duke 2021):** short-interval
  cancellation via geometric/cohomological methods; not our coefficient
  slice with congruence/coprimality or the `S2` pair kernel.

**Conclusion of refresh:** recent effective Betti bounds confirm the
`d^D` obstruction is close to sharp for generic hypersurfaces/sheaves;
none gives a uniform base `<sqrt(q)` as `d -> infinity` at fixed
`q~75353p^2`, none exploits the specific discriminant slice, and the
trace-function short-sum tools do not represent `mu`/`Lambda` products or
our incidence second moment.


## 11. Web refresh: uniform trace/monodromy cancellation and two-point Chowla

Searched OpenAlex/arXiv for (a) uniform trace/monodromy cancellation theorems
in families over finite fields and (b) fixed-q/two-point Chowla estimates for
function fields/affine boxes.

- **Closest trace/monodromy results (no direct fit):**
  * W. Sawin, M. Shusterman, "Short sums of trace functions over function
    fields and their applications" (arXiv:2512.24080, 2025, unvetted):
    near-square-root cancellation for short sums of trace functions over
    `F_q[u]` for large enough fixed `q`, squarefree moduli, slopes<=1 at
    infinity, no Artin--Schreier factors; includes Hooley `R*` for short
    Kloosterman sums.  Does not cover `mu`/`Lambda` products, congruence
    affine boxes, or fixed-class incidence second moments.
  * A. Entin, "Monodromy of Hyperplane Sections of Curves and Decomposition
    Statistics over Finite Fields" (IMRN 2019): monodromy of transversal
    hyperplane sections; equidistribution in the `q -> infinity` limit, not
    a uniform fixed-`q` deterministic trace bound.
  * C. Perret-Gentil, "Gaussian distribution of short sums of trace
    functions over finite fields" (Math. Proc. Camb. Phil. Soc. 2017) and
    "Exponential Sums Over Finite Fields and the Large Sieve" (IMRN 2018):
    distribution/large-sieve bounds for trace-function sums, not a uniform
    cancellation for our fixed discriminant slice.
  * E. Kowalski, "The large sieve, monodromy and zeta functions of curves"
    (Crelle 2006): monodromy/large-sieve methods for families of curves;
    averaged/equidistribution framework, no fixed-`q` singleton bound.
  * D. Wan, "Nonvanishing of Polynomial Exponential Sums over Finite Fields"
    (arXiv:2612.14141, 2026, unvetted) and Wan--Zhang (Adv. Math. 2026):
    exponential-sum/Betti bounds, same general degree/dimension scale.
- **New unvetted monodromy item (watch only):**
  * H. Ebadi, "The Geometric Monodromy Group and Short-Sum Estimates for
    Linearly Constrained Families of Exponential Sums" (Zenodo 21988883,
    2026, unvetted): computes geometric monodromy for linearly constrained
    Kloosterman-type sums; top-piece rank `r(n)=2^n - binom(n, floor n/2)`
    (already exponential in n), no direct application to our problem.
- **Two-point/Chowla function-field items:**
  * No new vetted fixed-`q` two-point Chowla theorem for linear forms or
    affine boxes.  Sawin--Shusterman (Ann. of Math. 2022) remains the main
    Chowla/twin-prime result (large-`q`/geometric range).
  * A. Chatterjee, "Chowla Conjecture for the truncated Mobius function over
    F_q[t]" (arXiv:2610.06471, 2026, unvetted): truncated `mu` two-point
    Chowla via Kubilius/Brun, fixed-q setting; not untruncated `Lambda x mu`
    affine-box.
  * B. Wang, D. Yang, "Dynamical Chowla conjecture for polynomials of
    several variables" (arXiv:2610.34912, 2026, unvetted): multivariate
    dynamical/Poisson limit for Liouville over integer polytopes; not our
    finite-field affine-box fixed endpoint.
  * T. Browning, E. Sofos, J. Teräväinen, "Bateman--Horn, polynomial Chowla
    and the Hasse principle with probability 1" (Crelle 2026): average over
    integer polynomials ordered by height; not fixed function-field `F`.
  * I. Pylaiev, "Random Chowla and Goldbach Conjectures"
    (arXiv:2611.14579, 2026, unvetted): Gaussian limit for Rademacher random
    multiplicative functions; random model, not deterministic `mu`.
  * P. Kurlberg, L. Rosenzweig, "Prime and Mobius correlations for very short
    intervals in F_q[x]" (Amer. J. Math. 2024): very short intervals and
    exact cancellation/counterexamples; not our coefficient-slice/incidence
    second moment.

**Conclusion:** no found uniform fixed-`q` trace/monodromy cancellation
theorem or new two-point Chowla estimate covers the discriminant-slice
`S(Q)=sum_{h in M_D}mu(Q-h)` at `D~n/2` or the incidence second moment
`S2`.  Monodromy/equidistribution results are either large-`q` limits or
averaged/distributional, and do not supply the deterministic uniform bound.

## 12. Full-text audit: Fouvry--Shparlinski--Xi short Mobius sums (arXiv:2610.28822)

Inspected the actual theorem statements of Fouvry--Shparlinski--Xi
("Short sums of the Mobius function over function fields", arXiv:2610.28822,
unvetted) and their discussion of the `F_0` family.

- Their setup is `F_p(X)` with `p -> infinity`, polynomial degree `d>=2`
  fixed, and coefficients `a_j` varying in intervals of length `p^gamma`
  with `1/2 - 1/(2(d^2+1)) < gamma < 1`:
  `sum_f mu_p(f) <<_{d,gamma} p^{d gamma - delta}`.
- They explicitly note the family
  `F_0 = {f monic deg n : deg(f-F) <= d}` is estimated nontrivially by
  Sawin [Duke 2021] for all `1<=d<n` **as p -> infinity** (large field
  size), not uniformly in `n` at fixed `p`.
- Their own method is a Stickelberger quadratic-character sum of
  `Disc(f)` plus Burgess-type shifts "a la carte" and stratifications of
  complete character sums.  Constants/saving `delta` depend on `d` and
  `gamma`.
- Why this does not close our fixed-`q`, `n -> infinity` problem:
  1. Limit reversed: we need `q` (field size) fixed and `d ~ n/2 -> infinity`;
     `delta(d,gamma)` and constants blow up with `d`.
  2. Our box for `mu(Q-h)` is the `F_0` family (full `D` lower coefficients,
     high coefficients fixed), not their short boxes of side `p^{gamma<1}`.
  3. They work over prime fields `F_p` with coefficients ordered in intervals;
     our `F_q`, `q=p^e` and coefficient space has no ordering/interval
     structure.
  4. Even for `mu(Q-h)`, the target S2 needs the `Lambda(x)mu(F-x)` product
     and the divisor-incidence second moment, not a single Mobius affine box.
- The imitable ingredient is the Stickelberger/discriminant character-sum
  route (same as our discriminant probe), but the amplification/stratification
  constants are degree-dependent and cannot be uniform at fixed q.

## 13. Web refresh: t-adic character L-functions and uniform slice cohomology

Search for tools relevant to the reciprocal t-adic/homothetic UABS slice
(congruence mod `t^L` on a line, `L~d/2` growing, fixed `q`).

- **Closest t-adic character L-function reference:**
  * W. Sawin, "The equidistribution of L-functions of twists by Witt vector
    Dirichlet characters over function fields" (arXiv:1805.04330, 2018):
    proves equidistribution of L-functions of Dirichlet characters of
    `F_q(t)` with conductor a fixed power of a degree-one prime (and
    twists of arbitrary Galois representations) **as q -> infinity**,
    generalizing Katz; extends Hall--Keating--Roditty-Gershon squarefree
    conductor case.  This is the right family of wildly ramified
    t-adic/Witt-vector characters, but the limit is `q -> infinity` with
    fixed conductor exponent; we need fixed `q` and conductor `L~d/2 ->
    infinity`, plus a product `Lambda x mu` rather than a Galois/
    automorphic L-function coefficient.  No uniform fixed-q theorem.
  * J. Lee, Y. Lee, "Non-vanishing of L-functions for cyclotomic characters
    in function fields" (Proc. AMS 2020): nonvanishing for cyclotomic
    characters; not uniform Mobius/affine-box sums.
- **Uniform slice cohomology:**
  * Effective Betti bounds (Pan--Zhang--Zhang arXiv:2601.20179;
    Hu--Teyssier arXiv:2502.11060; Wan--Zhang Adv. Math. 2026) give
    `O(d^D)` for a degree-`d` discriminant hypersurface in `D` variables;
    no fixed base `<sqrt(q)` as `d->infty`.
  * Hyperplane/subspace arrangement cohomology (Bjorner--Ekedahl, Adv. Math.
    1997) computes Betti numbers for **linear subspace arrangements**;
    the discriminant complement is not a hyperplane/subspace arrangement
    (and fixing high coefficients is a nonlinear slice of the braid
    arrangement), so its formulas do not apply uniformly.
  * Xia--Xu, "Geometric monodromy of double covers of P^n branched along
    hyperplane arrangements" (arXiv:2512.07488, 2025, unvetted): double
    covers of hyperplane arrangements; not the discriminant double cover
    of our coefficient slice.
- **Other potential tools checked:**
  * Igusa local zeta functions/monodromy (Veys, Segers, Cowan--Katz):
    control local p-adic integrals/singularities of discriminants, not
    global Mobius sums over coefficient boxes or Frobenius trace
    cancellation.
  * Uniform local constancy of étale cohomology (Ito 2023): rigid-analytic
    family constancy, no degree-uniform fixed-q bound for this slice.

**Conclusion:** the only close template for t-adic characters is Sawin
2018/Katz (q->infty, fixed prime-power conductor), and the only close
templates for slice Betti are generic degree^dimension bounds; neither
yields the fixed-q, growing-conductor/uniform-slice bound UABS needs.


## 14. Targeted literature check: sharper averaged inversion-energy / bilinear-Kloosterman bounds (2026-12)

Searched arXiv (API keyword queries), Crossref metadata, and Semantic Scholar
citation graphs for improvements to:
- Bagshaw, arXiv:2401.10399 (Canad. Math. Bull. 2024), Theorem 2.4
  (the `q^{9n/10}` averaged exponential-sum bound used in Theorem 2.6);
- Bagshaw-Shparlinski, arXiv:2112.02257 (FFA 2022), averaged/additive
  inversion-energy bounds;
- the `Σ_{deg F=r} E_{F,k}^{inv}(n)` estimate used in Bagshaw's Theorem 2.6.

Findings:
- **No improvement found** to Bagshaw Theorem 2.4's `9/10` exponent or to
  the averaged inversion-energy bound `q^{r+m(k+ε)}+q^{m(2k+ε)}`.
- Semantic Scholar lists only one citing paper for arXiv:2401.10399:
  * E. Fouvry, I. E. Shparlinski, P. Xi, "Short sums of the Möbius function
    over function fields" (arXiv:2610.28822, 2026; unvetted) — short
    coefficient-box sums below Polya-Vinogradov; does **not** give an
    averaged inversion-energy or `max_a` AP exponential-sum improvement.
- Citations of Bagshaw arXiv:2304.05014: only Bagshaw's own 2024 paper and
  * Florea-Lalin-Malik-Sahay, "The shifted convolution problem in function
  fields" (Math. Ann. 2026, DOI 10.1007/s00208-026-03340-9) — divisor
  correlations via Voronoi summation, unrelated to inversion energy.
- Additional 2025–2026 arXiv items checked and found not applicable:
  * arXiv:2608.01203, "Bilinear Kloosterman sums over small boxes and
    uniformity of a random walk" (unvetted, 2026) — bilinear Kloosterman
    sums in finite fields `F_{p^n}` with coefficient boxes; no polynomial
    ring `F_q[T]` modulus average, does not improve Bagshaw.
  * arXiv:2605.01635, "Partial progress towards the large sieve for square
    moduli" (unvetted, 2026) — notes additive energies of modular square
    roots are conditional/hard; not polynomial modular inversions.
  * arXiv:2512.24080, "Short sums of trace functions over function fields
    and their applications" (unvetted, 2025) — large fixed-q squarefree
    trace-function short sums; not averaged inversion energy.
  * arXiv:2602.05788, "Mertens products in arithmetic progressions over
    function fields" (unvetted, 2026) — Euler products over primes;
    irrelevant.
- Bagshaw-Shparlinski arXiv:2112.02257 has no citing works in Semantic
  Scholar.

Conclusion: no published or preprint improvement to the `9/10` /
averaged inversion-energy bound was located. The bottleneck recorded in
SHARPER_ENERGY_ATTEMPT.md remains open; Route 4 or a new proof of the
`k=2` averaged energy sum (beating the random count `q^{4m}` for `r>m`)
remains necessary.

## 15. Alpoge--Furman finite compression/rank-trace (2026)

Found and read: L. Alpoge, R. Furman, "More than two thirds of the zeta zeros
are simple and on the critical line", arXiv:2608.13637v2 (Aug 2026; Lean
formalized).  Unconditional >2/3 simple zeros on critical line; extends to
primitive Dirichlet L-functions (Theorem B).  Method: finite compression G
of Weil's Hermitian form to modulated test windows; zero-side block
decomposition G=P+Q (P>=0 on-line, Q off-line pairs with positive index
<= #off-line pairs by inertia); trace G from Riemann-von Mangoldt;
Hilbert-Schmidt norm G from unconditional prime-side second moment
(Montgomery/Aryan/BGSTB); rank-trace inequality (lower bound on rank P):
rank P >= 2 tr P + 4 tr Q - 4b - ||P+Q||_HS^2.
Identified in RANK_TRACE_MIMIC.md as the closest mechanism to our missing
small-model/compression theorem; application to AC2/incidence complex open.

- Follow-up from Alpoge--Furman Remark 7.2 (recorded in FAREY_LARGESIEVE_AC2.md):
  weighted large-sieve for Farey points with modulus weight (1-q/Q)^2,
  constant ~1.263, valid X<=Q^2; family-average over primitive Dirichlet
  characters gives ~0.811 simple/on-line and ~0.905 distinct.  This is a
  low-modulus (q<=sqrt X) second-moment tool potentially relevant to AC2's
  open q<=x^{1/2} range; max_a/off-diagonal characters and sharp T remain.

## 16. OpenAI two-point re-reading against Z obstacles

Re-read `refs/openai_two_point/final.txt`; corresponding note
OPENAI_READING_OBSTACLES.md. Key structural parallels: independent residue
space ~ exterior prime-symbol model; prohibited words/positive paths ~
divisor incidence chains; spectral transfer Lemma 8.1 and singular-value
moment (17.1) ~ our S2/HS second moment.  Confirms cap on growing
coefficients/shifts (Theorem1.1 explicitly no uniformity for growing
coefficients; A>=1000 / optimistic A>22) and fixed modulus in Part III.
No new route to pure trace sheaf or growing-modulus uniformity found.

- Tensor-geometry re-reading against the two Z inputs recorded in
  TENSOR_GEOMETRY_TWO_TARGETS.md.  Main quantitative barriers: excess threshold
  X^{-1/2+eps} with multiplicity budget m^2<=X; EH excess N^{-theta} is smaller;
  multi-modulus lcm cyclotomic degree exp(cN^theta); no bilinear/two-point or
  parity functional; growing shift/modulus outside fixed regular data.
