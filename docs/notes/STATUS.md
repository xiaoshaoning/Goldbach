# Status ledger (updated 2026-12-15, final)

## CURRENT STATUS (2026-12-16; historical log below)

**Function field (current):** unconditional asymptotic Goldbach over F_q[t]
for all sufficiently large odd prime powers `q=p^E`, `E>=3` (explicit crude
`Q0~3e17`) via SS22 Thm 4.5 + Bagshaw; unconditional twin primes for
`q > 212000 p^2` (Prop. h-twin uses Cor. 6.1 directly, not Lemma BC). The exact
Goldbach threshold `q > 75353 p^2` remains conditional on the recorded
Lemma BC boundary estimate; the joint exact-degree + Bagshaw route leaves a
finite residual set of 4515 fields. See `docs/paper/ff_goldbach_note.tex/pdf`
and `goldbach_full.tex/pdf`.

**Z side, first input EH_Lambda (open):**
- KLM (Math. Ann. 2026) reduce it to pair-correlation Conjecture 2;
  weakening to the averaged-over-moduli AC2 (`KLM_AVERAGED.md`) suffices
  (pointwise-in-q not needed; summing Theorem 4 over q).
- GRH currently gives AC2 only in the corner `T >= x^{1-eps}`,
  `Q <= x^{1/2+eps/4}` (extended q-cap via Lemma 5 + upper bound S(x)).
- Low moduli `q <= x^{1/2}/log^B` are handled by Bombieri--Vinogradov for the
  EH sum, so only high moduli need AC2 (CLR averaged large sieve covers
  `|alpha|<2`, i.e. `q > x^{1/2}`, but only averaged over `a` and smooth).
- Remaining gaps: `T < x/phi(q)` (off-diagonal `Lambda x Lambda` in AP with
  window x/(2T)); `max_a`/off-diagonal character pairs (second-moment CS loses
  `x^{theta/2}`; deterministic max<=sum loses `phi`; fourth-moment CS also
  loses a power and no fourth-moment theorem exists, KLM_AVERAGED sec. 6.9);
  KLM Theorem 4 dyadic-scale requirement `q <= y^{1-eps}` (terminal GRH term
  kills truncated sums); low-modulus `alpha>=2` not needed for EH once BV
  split is used.

**Z side, second input twisted EH_mu (open):**
- Fixed-shift `Lambda x mu`: Lu--Wang--Wu (arXiv:2610.20242v2) prove
  `sum_{p<=x} mu(p+2)=o(pi(x))` unconditionally; Hughes (arXiv:2612.15815v1)
  gives fixed-affine-form quantitative bounds `x L^{-1/2+eta}` (one Mobius-type
  factor) and `x L^{-1+eta}` (both), and `pi(x)L^{-1/2+eta}` for `mu(p+nu)`
  (fixed nu), via an amplifier/tensor method bypassing LWW's weight W.
- Hughes's Lean 4.35 repo audited: 0 errata, statement quantifiers confirm
  fixed-form constants (`exists C x0` after forms), `atInt=0` at nonpositive
  arguments confirms backward-shift obstruction.
- Still missing: saving `x/log^A x` for every A; growing shift `h=N`; growing
  modulus `k<=N^{theta'}` with `max_a`/k-sum; backward orientation `mu(N-p)`
  (outside positive-shift forms); Hughes fixed-form normalisation
  (`x1=a1x+b1`, character mass `a2`, fixed period Q cost) blocks growing forms.
- Unvetted watch items (Zenodo/GitHub, not used): Aoki (Zenodo 24093999)
  reduces Goldbach positivity to a fixed-endpoint, fixed-residue,
  squarefree-modulus absolute sum with saving `L^{-3}` at level
  `sqrt(N)(log N)^{12}` (no max_a/y, no arbitrary log powers); Lee P1 proves
  only the signed aggregate `E4` unconditionally, P2 gives a no-go for
  low-support termwise BV extraction.  Aoki Sec. 6 gives weaker variants
  (one-sided signed moment, signed modulus partial sums, dyadic second moment);
  all remain open; (36) is blocked by its centering term needing
  `|C(N)| << N/L^4` (quantitative backward-shift Lambda x mu), (34) below
  sqrt(N) by the BV small-divisor scale (LITERATURE_2026.md secs. 7.4-7.5).

**Numerics:** all enforcers PASS; `N=510510` added and dt-converged at T=20:
`||T||/Lambda_N = 0.785` at dt=1/16 (0.786 at dt=1/8, coarse dt=1/2 gives
1.037); T=40 not run.
**FF-Aoki check:** Aoki's fixed-endpoint reduction formulated over F_q[t]
(`AOKI_FF.md`, `scripts/ff_aoki_check.py`): C_1 = n C_0 identically (no
mu*log input); FF analogue of (5) is exactly FF-dEH_mu(theta') proved for
theta'<1/2 (so already true in that range); only the log enlargement
deg k <= n/2 + O(log n) is not covered by the boundary lemma (for e=deg k
>= d=n-e, Cor.6.1 condition e<=alpha D fails; Cauchy-Schwarz over k reduces
to a polynomial-saving second moment B_e<=q^{2n-e}/n^8, unproved because
the inner k-sum is a prime-pair correlation with growing modulus).
Numerical boundary table (`ff_aoki_check.py`, F_3[t], F=t^n, e=floor(n/2),
n=2..10): B_e/q^{2n-e} = 3.7e-2,3.5e-2,2.2e-2,1.3e-2,1.5e-2,8.7e-3,1.2e-2,
5.7e-3,5.3e-3 (~order-one q^{-n/2} at n>=8, target n^{-8} from trivial n^-10
saving); still far above target at small n but consistent with eventual
exponential decay (evidence only).  Universality check `ff_universality.py`
(p=3 n<=8, p=5 n<=7, t^n/t^n+1/random F): B_e/q^n and U_e/q^n stay O(1)
(roughly 0.04-1.8 across samples), so B_e~c q^n with c order one is not an
artifact of F=t^n or q=3 (evidence only).  Route-3 divisor expansion attempted
(`ROUTE3_ATTEMPT.md`): no factorisation; leaves growing-modulus divisor count;
also records a monic-x/coprimality caveat in Lemma BC proof (mu(kz) vs mu(z)).
Repair attempt: inclusion-exclusion over P|k does not close cleanly (mu(aw)
weight and trivial-tail loss beyond theta'n; direct Cor6.1 on k(Q-g) requires
tilde delta~1 threshold).  ff_goldbach_note.tex now has an erratum remark
(rem:bc-gap) and rebuilt PDF, but the proof is not repaired; thm:dEH/Step2
still has this proof gap.  Coding probe `lemma_bc_probe.py` verifies the
exact multi-prime recursion W(k)=sum A(k prod P^r) but its high-degree tail
is nonzero (no termwise bound).  Direct linear-form slices S_D (using full
mu(k(Q-h))) show cancellation numerically but requiring delta'<1-theta'
raises the dEH threshold constant by x2.439 (old branch <69500 -> ~169000,
breaking 75353p^2); route closed for current parameters.  Scaling probe
`lemma_bc_scaling.py` (p=3,5 multiple F): restricted W(k) has c_eff ~0.43-0.51
and rms(W)/q^d matches unrestricted A(k), suggesting square-root cancellation
rms(W)~q^{d/2}; if second moment sum_{deg k=e}|W|^2<<q^{n+o(n)} were proved,
Cauchy over ~q^e moduli gives sum_k|W|<<q^{(n+e)/2}, enough for Step2 without
pointwise Lemma BC; still an open growing-modulus second-moment target.  Diagonal/off-diagonal
probe `lemma_bc_second_moment.py`: S2/q^n stays O(1) (0.01-0.82) for p=3,5,
but off/diag is usually negative and comparable (-0.3 to -0.86), so the
off-diagonal pair cancellation is essential and cannot be dropped.  Audited
Sawin 2024/single-function thresholds and Gou-Wang-Xu arXiv:2611.18825
(q>10^200, error q^{23d/24}, unvetted): its discriminant-cohomology long-divisor
tail is for a two-Mobius determinant family, not our Lambda x mu boundary;
adaptation attempt recorded in COHOMOLOGY_TAIL_ATTEMPT.md, no repair.
Off-diagonal grouping probe `lemma_bc_offdiag_probe.py`: per-modulus off_k
has no fixed mu(k) sign; pair contributions cancel across gcd-degree strata
(e.g. F_3 n=6 r=2:+224, r=3:-176; F_5 n=4 r=1:-346, r=2:+96, r=3:+24).
Analytic cancellation attempt (`ANALYTIC_CANCELLATION_ATTEMPT.md`): gcd-kernel
reformulation S2=D+Off; diagonal D<<q^{n+o(n)} proved unconditionally, so the
entire target is Off<<q^{n+o(n)}; equivalent constrained affine-box Mobius
target (AB) stated; no known theorem closes it (Sawin single-function AP,
SS Cor6.1, Gou-Wang-Xu determinant cohomology all stop).  Spectral/random-sign
probe `lemma_bc_offdiag_spectral.py`: D is exactly E_random[S2]; observed
S2/D=0.13-1.44, S2/null=0.12-1.48, z -2.5..1.4; participation ratio grows
1-2 to 5-8, top mode share drops to 0.19-0.30: cancellation behaves like
pseudorandom second-moment cancellation on a high-rank incidence matrix, not
a low-rank identity.  Target reduces to S2<=n^C D (open two-point
Chowla-type estimate).  Verification/counterexample scan
`lemma_bc_verify.py`: exhaustive all F for F_3 n<=5, F_5 n<=4, F_7 n<=3:
no counterexample, max S2/D=1.0,1.8,4.83,3.87 (F_3), 2.78,6.86 (F_5),
2.0 (F_7); sampled larger cases p=3 n<=9, p=5 n<=7, p=7 n<=5: S2/null
0.30-2.02, z -2.53..2.39; exponent scan consistent with C~1-2.  Item 4
formalization blocked until proof; plan in FORMALIZATION_PLAN.md.
Exact conditional package added: (AB-star)(C) pointwise affine-box
square-root hypothesis `N_e(F)*W_F(k)^2 <= n^C D(F,e)` unconditionally
implies `S2(F,e)<=n^C D(F,e)` by summing over k (ANALYTIC_CANCELLATION_ATTEMPT.md
sec. 8; Lean skeleton in FORMALIZATION_PLAN.md).

**Docs/paper:** `z_progress.tex/pdf` updated (8 pages); `LITERATURE_2026.md`,
`Z_PROGRAMME.md`, `NEXT.md`, `HANDOVER.md`, `OPENAI_THRESHOLD.md`,
`KLM_AVERAGED.md`, `LWW_ASSESSMENT.md` synced; refs include
`refs/openai_two_point/`, `refs/klm/` (KLM+CLR), `refs/hlc/`, `refs/hughes/`,
`refs/unvetted/` (Aoki, Lee P1/P2).
Review passes clean (`pyflakes` clean).

---

UPDATE (after reorganization):
- FF Goldbach: boundary case (BC) of Cor. 6.1 proved by degree slices;
  transfer theorem proved in the note; FF-Lemmas 1-3 proved in the note; Theorem 1.1
  conditional only on the cited Bagshaw and Sawin-Shusterman theorems;
  threshold q > 75353 p^2. See docs/paper/ff_goldbach_note.pdf.
- FF twin primes: Prop. 7.1 rewritten with the same slicing argument; threshold
  q > 212000 p^2 (twin transfer proved in the note).
- Z-side tensor-geometry attempt: documented in BIG_THEOREM_TENSOR.md; the
  obstruction (m <= X^{1/2-eps}) is verified in scripts/big_steps.py.
- Z-side inputs EH_Lambda(theta>1/2) and linear forms in mu remain open.
  (2026 update: ordinary two-point Chowla for fixed affine lambda forms is
  resolved by OpenAI 2026-09-24 with absolute log saving; Lichtman improves
  fixed-shift mu correlation to X/(log X)^{1-eps}; Lu--Wang--Wu arXiv:2610.20242v2
  prove unconditionally sum_{p<=x} mu(p+2)=o(pi(x)) (fixed-shift Lambda x mu,
  qualitative, refs/hlc/); Hughes arXiv:2612.15815v1 gives quantitative fixed-form
  bounds x L^{-1/2+eta} (prime-Mobius) and x L^{-1+eta} (two Mobius-type),
  refs/hughes/; still missing for twisted EH_mu: arbitrary log powers,
  growing shift/modulus, AP, max_a and k-sum, plus the backward-shift
  orientation mu(N-p) / fixed-form normalisation.  See LITERATURE_2026.md
  secs. 5-6 and LWW_ASSESSMENT.md.)
- Code and notes reorganized: scripts/ data/ docs/notes/ docs/paper/.
- S-side numerics (docs/notes/S_HYPOTHESIS_NUMERICS.md): ||T_N||/Lambda_N stays
  in 0.76-1.02 for N=210..46410 (R fails/tight); ||T_N||/S(N) falls from 0.34 to
  0.06, tracking Lambda_N/S(N). New finite-model runs: 39270 (ratio to Lambda
  0.953), 43890 (0.757), 46410 (0.792), 510510 (0.785-0.89 on refined grids;
  dt=1/16 settled 0.785 (||T||/Lambda), coarse dt=1/2 overestimates at 1.04).
- 2026 literature (docs/notes/LITERATURE_2026.md): Yilin Liu claims R fails at
  arbitrarily large even moduli (sqrt(N)||T_N||>(log N)^D on a dense set; each
  such N has many Goldbach representations); Meng certifies ||T_N||>delta_N at
  N=2^15..2^18 and proves Hypothesis S implies prime-pair asymptotics (p,p+N),
  so S is at least as hard as the sieve parity barrier; Fu's Lean claims give
  S for some h <=> ||T_N||/S(N)->0; h=log N form is equivalent to a norm bound.
  Kandhil-Languasco-Moree (Math. Ann. 2026): GRH + pair correlation of Dirichlet
  L zeros (with loss g(q)=phi(q)^alpha) => Elliott-Halberstam to level
  1/(1+alpha); α<0.918 suffices for our θ=0.5214.  Pointwise-in-q can be
  weakened to the averaged form AC2 (KLM_AVERAGED.md); GRH gives AC2 only in
  the corner T>=x^{1-eps}, Q<=x^{1/2+eps/4}, low moduli handled by BV for the
  EH sum; remaining gaps T<x/phi(Q), max_a/off-diagonal, dyadic scale.
  OpenAI two-point method: the A>=1000 growing-shift/modulus cap is structural
  (docs/notes/OPENAI_THRESHOLD.md; source in refs/openai_two_point/), so it does
  not give the twisted EH_mu input either.

Goldbach via Li-Liu (2026): GRH + spectral norm bound.  Everything below is recorded in
detail in NOTES.md (Z-side ledger) and ATTACK_EH.md (function-field attack).

## 0. Li-Liu reduction (Z)

- Exact identity: `c S(N) - G(N) = <T_N v_N, v_N>`, `||v_N||<=1`, so error <= ||T_N||.
- `T_N = P_N - D_N - K_N` compact selfadjoint Hilbert-Schmidt on Hardy space of strip
  `1/log N < Re s < 1/8`; kernel `E_N(s,zbar)/((1+s)(1+zbar))`.
- Hypotheses S/R are norm bounds: R <=> `||T_N|| <= Lambda_N := sqrt(S(N) (log N)^3/N)`.
  GRH alone: `||T_N|| <= C(log N)^2` (triangle inequality over three pieces).
- Target: cancellation between P_N, D_N, K_N; baseline pieces each O((log N)^2).

## 1. Z-side computed results

### 1.1 Arithmetic probe (probe.py, a2_probe.py)
- `N=30030` has 905 unordered Goldbach pairs (276 in [N/3,2N/3]).
- `Lambda_30030 = 0.432310239587548` (matches paper to 15 digits).
- all even N <= 60000: max |G-cS|/Lambda_N = 0.2848 (N=3742), mean 0.057.
- 86 samples up to N <= 1e7 (incl. primorial-heavy): max ratio 0.187 (N=821146).
  No drift toward 1; nothing falsifies Hypothesis R up to 1e7.

### 1.2 Diagonal split (split_check.py)
- (2.1) exact; for even N>=4 no unit is self-negative mod N.
- `P_N = D_N + P_N^off` exactly, hence `T_N = P_N^off - K_N`.
- Numerical check N=30: D_N=0.3773, offdiag=-0.3473, sum=0.03004 = (2/phi)sum|g|^2.

### 1.3 The real Z-side Gram matrix (gram_z.py)
`G_{chi,psi} = sum_{sigma in {sigma_N, 1/8}} int u_chi conj(u_psi) dt`, Hurwitz-zeta
evaluation of L'/L, dt=0.125 converged.
- Effective rank = 3.0, 4.2, 4.8, 5.3 for N=210,2310,6006,30030 (~0.53 log N);
  NOT flat.  Eigenvalues decay harmonically: lambda_k ~ C/k (k*lambda_k flat within 5%
  for k=2..10); C ~ (0.78-0.98)*phi*log N.
- `||P_N|| = (2/phi)lambda_max ~ 1.35-2 log N` (NOT (log N)^2); ratio to Lambda_N grows:
  3.8, 10.8, 18.3, 31.9 (N=210,2310,6006,30030).
- Two boundary lines give nearly equal top eigenvalue (1233 vs 1290 at N=2310).
- Square/Plancherel Gram: top eigenvalue = |E| * max +-class mass (exact identity,
  verified); class masses 0.28-0.37, BELOW Lambda_N; archimedean weight is decisive.

### 1.4 Finite-model operator norms (a1_ops.py)
Nystrom on the two lines; kernel `K_N(s,zbar) = S(N)(pi/N)^{s+zbar} P_N^Euler(s+zbar)
zeta(1-s-zbar) X1(s)X1(zbar)` (formula verified; (pi/N)^. factor was lost by pdftotext).
D_N via zeta-derivative formula (validated vs direct Lambda^2 sums; a bug about G over
all primes was found and fixed).

| N | grid | ||P|| | ||D|| | ||K|| | ||T|| | Lambda_N | ||T||/Lambda |
|---|---|---|---|---|---|---|---|
| 210 | 10,.5 | 6.66 | 9.73 | 7.86 | 1.43 | 1.754 | 0.81 |
| 2310 | 10,.25 | 10.44 | 11.30 | 5.54 | 0.742 | 0.972 | 0.76 |
| 6006 | 10,.25 | 11.88 | 12.42 | 4.67 | 0.644 | 0.649 | 0.992 |
| 6006 | 10,.125 | 11.85 | 12.23 | 4.59 | 0.651 | 0.649 | 1.003 |
| 30030 | 10,.25 | 13.85 | 14.35 | 4.78 | 0.335 | 0.432 | 0.775 (paper fine grid: 0.827) |

- ||P||,||D|| comparable (~1.4-1.7 log N); ||K|| ~0.3-0.6 log N; ||T|| 30-50x smaller:
  massive cancellation (traces cancel too).
- **The finite model sits AT the threshold** (0.75-1.00 coarse; N=6006 settled
  at 1.017, see S_HYPOTHESIS_NUMERICS.md).  Hypothesis R is tight; any proof
  must be sharp.

## 2. Function field side

### 2.1 Statement and exceptions
- FF Goldbach (Bender Conj 1.2 / Effinger 1.20): F monic deg n, q odd -> F = f+g monic
  irreducible, deg g = n, deg f < n (char 2: even condition).
- **Exceptions exist at small q**: brute force (FF_GOLDBACH_CHECK.md): over F_3
  deg 3: 2 exceptions (t^3+2t+1, t^3+2t+2), deg 4: 3, deg 5: 3, deg 6: 1; deg 7,8: 0;
  F_5 deg <=5: 0.  Matches Zenodo 24619942 (Nov 2026).  Any theorem needs the exception
  list.
- Known: Bender 2014 (q >> n); Sawin-Shusterman 2022 (q > 685090 p^2); Effinger-Hayes
  ternary (all q).

### 2.2 FF dictionary and the delta conjecture (FF_GRAM.md, NOTES sect. 8)
- Weil = FF-GRH (theorem): L(u,chi) roots on |u| = q^{-1/2}.
- delta_n := h(n)^2 (n log q)^3/(q^n S_F(F)) = h^2 Lambda_F^2/S_F^2;
  FF-S: X_F(q) = det(1 - (4/Lambda_F^2) q(1-q) T_F^2) has no zero in Re q > 1 - delta_n
  <=> ||T_F|| <= S_F(F)/(2h sqrt(1-delta_n));  FF-R <=> ||T_F|| <= Lambda_F.
- Square Gram (Plancherel) over any finite abelian group: spectrum = |E| (a(g)+a(-g));
  verified numerically (Z and FF).  Actual Li-Liu Gram is low rank (FF analogue: annulus
  gram, eff rank 2.4-7.3, ratio to threshold 2.4-6.6 > 1).
- FF Goldbach exceptions verified; six-method attack sweep done (NOTES/ATTACK_EH).

### 2.3 The Huang-Li route (historical attack log; see FINAL STATUS above and ATTACK_EH.md)
- HL (arXiv:2005.03811): EH(theta) + EH_mu(1-theta) with theta+(1-theta)=1 -> Goldbach.
- EH_mu corrected: twisted AP correlation of Lambda(x)mu(F-x) (NOT mu in AP!).
- FF has: FF-BV level 1/2 (Dey-Savalia 2023, Bagshaw 2024), Sawin 2024 level <1 for
  squarefree moduli, SS Thm 1.7 (mu in AP, level 1-eta, q > p^2 e^2 (2/eta-1)^2),
  SS Thm 4.5 (linear forms in mu, saving beta/p), SS Cor 6.1 (Lambda x mu^n linear
  forms bound), SS Thm 1.9 (Lambda level 1/2+1/126).
- Attempts and dead ends:
  * naive Mobius inversion for FF-EH_mu: modulus becomes d*k -> deg up to (1+theta')n > (1-eta)n.
  * Vaughan truncation: leftover double-divisor term modulus de*k up to n -> fails.
  * Cantarini 2026: diagonal version dEH_mu suffices (weaker, no max over y or a).
  * diagonal: x = F-kz => mu(F-x) = mu(k)mu(z); expand Lambda(F-kz) => modulus d only;
    good range via Theorem 4.5 (mu-in-AP; saving beta/p).  Affine-linear two-point
    Chowla also from Thm 4.5 (n=2).
  * summation over d of |mu-sums|: number of d of degree r is q^r -> cancels saving
    (pass 8 correction: leftover = q^{n-e} poly, not q^{eta(n-e)}).
  * SS Cor 6.1 applied with variable z: for e=deg k <= E := alpha n/(1+alpha):
       S(k) << q^{(n-e)(1-c)}, c = beta(1-alpha)/(2p);
       sum over k <= E: q^{n(1 - c/(1+alpha))}: exponential saving OK.
- **Remaining gap** (historical, now superseded by the degree-slice lemma and
  the final note): this old k-range gap was closed by the theta<->theta' trade
  and finally by degree slices; the final theorem uses Bagshaw Thm 2.6 for
  all moduli (thresholds 75353 p^2 Goldbach, 212000 p^2 twin).

## 3. Tensor geometry / other
- Arithmetic tensor geometry (OpenAI batch): no purchase on Goldbach (monotonicity
  calculus for asymptotic ranks; same no-go as BSD).  Nothing in this route is AG.
- Tensor notes on the BSD project (old-PC paths `D:/Projects/codes/BSD`:
  `no_go_tensor_bsd.md`, `gaps_to_openai.md`; not present on this machine).

Template-by-template imitation attempts in `IMITATION_ATTEMPTS_1_5.md`: SS Cor6.1 handles all-mu but not coprime; Gou-Wang-Xu works only large-q and s=2 determinant absent; Sawin 2024 full AP not monic slice/product; variance all-class loses sqrt(phi); integer analogues open.

Other cohomology theories assessed in COHOMOLOGY_ALTERNATIVES.md (l-adic Weil discriminant, rigid/p-adic, Das-Howe configurations, trace/Kloosterman sheaves, incidence/motivic/automorphic): none removes the constant/missing-determinant/Lambda-congruence obstruction.  Finite probe `discriminant_weil_probe.py`: Stickelberger identity 0 mismatches; |S|/p^(D/2)=0-2.24; GX/Deligne bounds 10^11-10^19 / 10-10^4 times larger, confirming constants are the issue.

Cohomological Betti/constant attempts 1-7 recorded in COHOMOLOGY_BETTI_ATTEMPTS.md; D=1 hyperelliptic worsens to O(d sqrt q), Newton volumes only 2-10x smaller than crude, no uniform bound.

Web refresh on Betti bounds: Pan-Zhang-Zhang arXiv:2601.20179 sharp ~deg(X)d^n; Hu-Teyssier arXiv:2502.11060 conductor polynomial -> O(d^D); no cohomological base <sqrt(q) as d->infty (LITERATURE_2026.md sec.10).

Attempted direct use/imitation of Pan-Zhang-Zhang (2601.20179), Hu-Teyssier (2502.11060), Wan-Zhang (Adv Math 2026): all give Betti O((2d)^D)/O(d^D), same obstruction at fixed q; recorded BETTI_BOUNDS_IMITATION.md.

Newton/variance probe betti_variance_probe.py: nv^(1/D) grows from 2.0 to 7.3 (d=3..7), moments random-like (max|S|/p^(D/2)=1-2.3); top slice D=d-1 has S=0 identically in small tests.

Web refresh uniform trace/monodromy/two-point Chowla (LITERATURE_2026.md sec.11): closest Sawin-Shusterman arXiv:2512.24080 large-q short trace sums; Entin/Perret-Gentil/Kowalski distributional/large-q monodromy; no fixed-q deterministic trace or untruncated Lambda x mu affine-box theorem.

Fouvry-Shparlinski-Xi full-text audit: p->infty with fixed degree d, short coefficient boxes gamma<1, constants depend on d; F0 family via Sawin 2021 large-field limit; does not apply fixed-q d->infty or Lambda x mu/S2 (LITERATURE sec.12).

Representation-theoretic monodromy attempt: rank-one quadratic sheaf has Z/2 monodromy; fixed Q breaks S_d symmetry; single-Frobenius trace phase cancellation not accessible; recorded COHOMOLOGY_ALTERNATIVES.md sec.9.

Spectrum/monodromy probe spectrum_monodromy_probe.py: Fourier support of S(Q) only trivial invariance k_0..k_{D-1}=0 (weight<=d-D); factorization types match S_d with TV 0.07-0.15 (full symmetric monodromy consistent, finite).

Seven cancellation methods tried one-by-one in CANCELLATION_METHODS_ATTEMPTS.md; all stop at Betti (2d)^D, rank-one abelian monodromy, one-class large-sieve loss, L-function conductor, parity, or reversed-limit/Burgess constants.

Inverted-mechanism attempt (Poincare/Verdier + dual large sieve) in INVERSION_ATTEMPT.md: duality preserves Betti and eigenvalue abs values; root number only; no bound.

Invented tailored target UABS in UABS_INVENTED.md: |S_D(k)|<=C(q) q^{D/2} uniformly in ambient d; implies pointwise |W(k)|<<q^{d/2}, S2<<q^n (enough for dEH Step2); numerical max ratio 4.81 (p=3),4.00(p=5).  Symmetry check uabs_symmetry_probe.py: translation exact; scaling only when lambda^{d-D}=1; reciprocal preserves mu but breaks slice map on zero constants; full Aff normalization step fails.

UABS reciprocity split: v_t=0 mu(f*)=mu(f), v_t=1 mu(f)=-mu(g), v_t>=2 zero (all tested 0 mismatches); slice maps to homothetic low-coeff family, not lower-dimensional; no degree-independent reduction.

t-adic/homothetic UABS attempt in UABS_TADIC_ATTEMPT.md: reciprocal slice is congruence mod t^L on line with free top D-1 coeffs; t^L character group/conductor grows; local factor only v_t; stationary-phase/Weil recursive gives (2d)^D q^{D/2}; no bound.

t-adic character/L-function web refresh (LITERATURE sec.13): closest Sawin 2018 Witt-vector Dirichlet L-functions q->infty fixed prime-power conductor; no fixed-q growing-conductor theorem; subspace arrangement cohomology not applicable.

Detailed Sawin 2018 t-adic character check: fixed conductor exponent d>=4, q->infty equidistribution over W_{d,q}; no fixed-q growing conductor, line/residue, or Lambda x mu product version.

Sawin 2018 t-adic character expansion attempted: orthogonality mod t^L expresses slice sum via [z^d]1/L(z,Lambda); roots |alpha|=sqrt q give binomial(d+M-1,M-1)q^{d/2} (M~L), exponential loss; needs uniform average over growing-conductor Witt characters (missing).

Plancherel probe tadic_character_probe.py: max residue sum / p^((d-L)/2)=0.96-2.60; RMS c_d small vs binomial bound (e.g. 2.52 vs 2268); supports square-root character-average target but finite.

Extended L-infinity probe: max_r|a_d(r)|/p^((d-L)/2) in 0.90-3.08 (tested p=3,5,7); UABS slice ratio max 3.85(p=3),4.40(p=5), q95~2.67, q50=1.0; consistent with O(1) constant but finite.

Attempt to bound uniform t-adic constant recorded in UABS_BOUND_ATTEMPT.md: Plancherel/Cauchy loses q^{L/2}; per-character binomial d^{O(d)}; recursion/Weil gives (2d)^D; needs new L-infinity phased character-average theorem (even d^C relaxation unproved).

Closest L-infinity/phased-average methods imitated in SPECTRAL_IMITATION_ATTEMPT.md: large sieve loses q^{L/2}; Sawin vertical Sato-Tate ignores Lambda(r) phases; individual L bounds exp(O(d)); amplification lacks trace formula/Hecke relations; no proof.

Scalar-line transform of t-adic slice: G=H x U, H=F_q^x; line sum selects characters trivial on H, reducing to principal-unit p-group U of order q^{L-1}; Plancherel still L2 only; additive/tower transforms no gain.

Further p-group U transforms tried in PGROUP_TRANSFORM_ATTEMPT.md: conductor tower, Witt/Artin-Hasse, Pontryagin duality/reciprocity, p-adic stationary phase, nonabelian Aff overgroup, reciprocal involution; none reduces/ bounds phased average.

p-group transform probe pgroup_transform_probe.py: U_L invariant factors C3,C3^2,C9xC3,C9xC3^2 (p3 L2-5) and C5,C5^2 (p5); log homomorphism only L<=p; scalar-line reciprocal identity exact in 5/5 finite checks.

Deterministic skeleton formalized and compiled in Lean 4.36/Mathlib: lean/Goldbach/Deterministic.lean proves S2=pair sum, S2=D+OffPair, and (AB-star) summation implication S2<=C*D; analytic hypothesis open.

Lean deterministic skeleton extended: lean/Goldbach/Deterministic.lean now also proves sign orthogonality sum_sign_mul and random-sign identity sum_signed_S2_eq_card_mul_D; compiled exit 0 with no sorry.

Extended UABS probe exhaustive p3 n<=6/F5 n<=4/F7 n<=3: max |S_D|/p^(D/2)=6.11, max W=5.00, max S2/q^n=8.35, max linear=1.73; larger sampled max slice 6.22; no counterexample, weak inequalities hold with small constants.

Mobius incidence homology defined and mapped via Stickelberger/crosscut to discriminant sheaf; homology_incidence_probe.py verifies Euler=mu on 518 small polys (0 mismatches), shows naive Betti rank 13/15 vs Euler 3; no small model/vanishing.

Mobius homology/divisor-switching transformation: S(Q)=-Σ_{h}Σ_{D<deg g<d,g|Q-h} μ(g) (verified p3 d5 D2 S=3); exact cutoff identity, no uniform bound at D~d/2.

Deligne/Weil route with UABS/order-complex machinery attempted in DELIGNE_MACHINERY_ATTEMPT.md: trace sheaf recovered, Betti O((2d)^D), naive homology rank ~q^D, smooth/discriminant vanishing cycles give d^D; no improvement.

Affine-fibration homogenization of Mobius homology: for D>=d/2, high-divisor incidence is affine bundle over M_s with fiber A^{D-s}; exact recursion S(Q)=-Σ_sΣ_wΣ_u mu(g0(w)+u), verified p3 d<=6 (2862) and p5 d<=4 (1375) 0 mismatches; summing boxes still loses q^{s/2}.

Parallel attack note PARALLEL_ATTACK.md: incidence affine fibration = major-arc decomposition; residual w,u sum is minor-arc analogue; separate w-cancellation loses q^{(D-s)/2}; need joint (w,u) cancellation (AFC) or spectral-sequence differential vanishing; not available fixed-q.

Sawin 2024 + UABS hybrid note SAWIN_UABS_HYBRID.md: for Lemma BC/dEH only any c0>0 power saving UABS-delta needed, not square-root 1/2; Sawin gives shape for single mu squarefree moduli (delta~0.34 at p3) but misses non-squarefree t^L, product Lambda x mu/coprime and fixed-high slice.

CORRECTION: single-mu prime-power t^L power-saving L-infinity bound is ALREADY covered by Sawin-Shusterman Ann Math 2022 Thm1.7 (all moduli, power saving, q condition satisfied by q>75353p^2); square-root 1/2 and product Lambda x mu remain open. See MILESTONE2_RESOLVED_SS22.md.

SS22 Thm4.5 product attempt in PRODUCT_SS22_ATTEMPT.md: short-divisor r<=R and long-divisor complement s<=R parts of S_D(k) get power-saving bounds; middle range r>R,s>R (both divisor/complement large) remains open (trivial q^D loses saving).

SS22 Thm4.5 parameter scan ss_parameter_scan.py: at theta=0.478, middle-range coverage fails for E=4-10,13-15 (achieved min 0.0111 vs thresholds up to0.0322); lowering theta to0.45 still fails E9,13; SS22 parameters alone cannot close middle range.

MAJOR: FF_SS22_ASYMPTOTIC_PROOF.md proves FF-dEH and FF Goldbach unconditionally for all sufficiently large odd prime powers q=p^E (E>=3) using SS22 Thm4.5 short/long divisor split; middle range empty by parameter coverage; loses exact q>75353p^2 threshold (Q0 finite exceptions); twin adaptation pending.

FF_SS22 asymptotic proof updated: monic-normalization caveat recorded (forms monic, proof uses only form monicity); explicit eps=delta=0.02 checks; twin side via Prop h-twin unaffected by Lemma BC.

Exact-threshold attempt in EXACT_THRESHOLD_ATTEMPT.md: SS22 Thm4.5 parameter optimization max m0~0.01333 at theta=0.4737 still requires p>(2e/m0)^2~166254 for E=3 while main allows p>75353; SS22 main theorem covers p>685090; residual finite ranges remain (E3 p<166254, E4 p<~600? corrected e factor). Need sharper constants/separate argument.

SS22 n_forms factor analyzed in EXACT_THRESHOLD_ATTEMPT.md sec.3: arises from d(E_r)<=n max(...) product discriminant degree (SS22 eq4.24), not removable by statement tweak; need special resultant-degree bound or single-mu decomposition.

Four exact-threshold routes tried in FOUR_ROUTES_ATTEMPT.md: (1) special resultant degree n_eff<=1.22 impossible (two nonconstant comparable discs); (2) single-mu decomposition blocked; (3) finer multi-form theorem open; (4) residual fixed-q asymptotic no method.

Routes1-2 revisited with Mobius homology/Stickelberger/product identity in ROUTES12_MACHINERY_ATTEMPT.md: product character has conductor degree sum (no n_eff reduction); linear relation du+v=F gives two-point Chowla, no single-mu reduction/compression.

Route3 exact-degree SS22 corollary in PRODUCT_EXACT_DEGREE_THEOREM.md: deg E_i<=max{d_v-1+2m_i,k_i+m_i-1}; our pair sum D+n+3e gives R=112 alone gives p>92688, but joint with Bagshaw q-condition optimum theta=0.522515 gives R=fac=131.244 and p>127276 (4515 residual fields:4497 E3 primes<127277 plus E4 13, E5 {43,47}, E6 17,E8 7,E9 5). BAGSHAW_IMPROVEMENT_ATTEMPT: extending to p=75353 needs omega'>0.110 vs proof bound<0.1; Theorem2.4 9/10 must improve to<0.8898 and Bagshaw q-factor <=101; no quick tweak.

Sharper energy/small-j attempt in SHARPER_ENERGY_ATTEMPT.md: exact k=1 energy proved (q^m for m<=r) but inserted minimax stays 1.9N; k=2 averaged q^{4m} is random-count sharp; small-j sharpening reduces to AP mu two-point (Chowla), unavailable.

Literature check LITERATURE_2026.md §14: no improvement to Bagshaw Thm2.4 9/10 or averaged inversion energy found; arXiv:2610.28822 unvetted only citation, irrelevant; 2608.01203 finite-field boxes not F_q[T].

Z-side resumed in Z_RESUME_PLAN.md: priority (A) twin twisted EH_mu^h fixed h growing modulus uniform/growing k; (B) Goldbach growing shift h=N; (C) EH_Lambda/AC2 still open. FF notes retained.

FF->Z transformation via Alpoge/OpenAI tensor tools attempted in Z_TRANSFORM_WITH_TOOLS.md: tensor/Frobenius captures divisibility but not mu parity; GRH/theta-lift single-sum only; tensor excess one-sided/fixed-q, cannot give AC2 or Lambda x mu.

Z twisted EH_mu attack Z_TWISTED_EH_ATTACK.md: AC2=>EH_Lambda(theta) any theta<1, so twisted EH_mu needed only at arbitrary small theta'>0; twin target requires uniform growing-k Hughes bound normalized (N/k)L^-B; character orthogonality/large sieve fail; Goldbach growing shift even k=1 outside cap.

Weil/Grothendieck motivic attempt in MOTIVIC_Z_ATTEMPT.md: 1/zeta is mixed virtual Tate motive (weights0,2), not pure FF discriminant sheaf; no finite-type parameter space for integer mu; standard conjectures give weights not averaged/family/phase pair correlations; M1-M3 missing.

Alpoge invariant derivative D revisit in LEVENT_DERIVATIVE_ATTEMPT.md: D gives char0 differential calculus on CM theta values, but not integer mu parity, not a parameter family trace, not two-insertion Rankin-Selberg/parity; M1 restated M1', remaining gaps parity encoding + two-point averaging.

D-built cohomology attempt in DERIVATIVE_COHOMOLOGY_Z.md: D=q d/dq on q-expansions gives mod p kernel pth powers/Cartier (FF-like), but H1 modular-curve cohomology traces are Hecke eigenvalues not mu; H2 full q-series complex infinite no purity; need finite pure D-stable realization of mu/Rankin-Selberg coefficient.

Z Mobius incidence cohomology parallel in MOBIUS_COHOMOLOGY_Z_PARALLEL.md and z_homology_probe.py (n=2..500 0 mismatches): integer divisor order complex + Alpoge D/Cartier q-grading + prime-suspension T_p; large homology/no interval mixing remains.

Integer incidence homology identified with squarefree exterior algebra in EXTERIOR_HOMOLOGY_Z.md: H_{r-2}(Delta(P_n))=Q[e_{p1}^...^e_{pr}], mu=parity grading, global class prod_p(1-e_p), prime suspension T_p degree+1 with D T_p=p T_p D; no small-model/contraction differential yet.

Exterior Hopf/log operator note EXTERIOR_HOPF_Z.md: L(e_p)=log p e_p gives exp(sL)[m]=m^s and 1/zeta; T_p shifts L by log p; Lambda supported degree-1 prime-power exterior locus; no Hopf/algebraic operation implements additive n+m=N convolution (multiplicative vs additive gap).

Read Alpoge-Furman arXiv:2608.13637 in RANK_TRACE_MIMIC.md/LITERATURE §15: finite compression of Weil form + rank-trace inequality (corrected direction: rank P >= 2trP+4trQ-4b-||P+Q||_HS^2, a lower bound on positive rank) + inertia + prime-side HS second moment; not an upper bound on HS norm; direct application to AC2/incidence unclear.

Rank-trace follow-up RANK_TRACE_AC2_ATTEMPT.md: Lemma3.2 corrected to lower bound rank P>=...; AC2 needs upper bound on HS norm, opposite direction; would need lower bound distinct zeros not known; incidence rank already huge so lemma not small-model.

Alpoge-Furman Remark7.2 followed in FAREY_LARGESIEVE_AC2.md: weighted Farey large-sieve (1-q/Q)^2 valid X<=Q^2, gives family average over primitive chi low-modulus second moment candidate for AC2 q<=x^{1/2}; max_a/off-diagonal chi and sharp T remain.

Complete correspondence dictionary built in CORRESPONDENCE_COMPLETE.md: master table FF<->Alpoge D<->Alpoge-Furman compression/Gabor/rank-trace/Farey large sieve<->OpenAI tensor/two-point<->Z incidence/exterior; exact/partial/blocked labels; all gaps localized to parity/additive convolution/upper HS bound/uniform max_a.

Goldbach Z assembly attempted in GOLDBACH_Z_ASSEMBLY_ATTEMPT.md: conditional chain GRH+EH_Lambda(AC2)+twisted EH_mu => Goldbach/twin; Alpoge-Furman/Farey fails max_a/upper HS/sharpT; Z cohomology fails finite pure mu/additive convolution/growing modulus; no unconditional proof.

Four obstacle resolution attempt in FOUR_OBSTACLES_RESOLUTION.md: (1) strict finite pure uniform-Betti mu cohomology impossible due finite conductor/unbounded complexity, replace by growing compression/absolute; (2) additive convolution resolved conditionally by Grothendieck six functors R add_! (F_Lambda box F_mu)+Fourier; (3) caps are method-specific, need uniform-conductor sheaf; (4) sheaf large sieve keeps 1/phi but no F_mu; all reduce to pure trace sheaf/absolute cohomology for mu.

OpenAI two-point reread in OPENAI_READING_OBSTACLES.md: independent residue space~exterior primes; prohibited paths~incidence chains; Lemma8.1 spectral transfer/singular-value moment~S2/HS; confirms growing coefficient/shift cap and fixed modulus obstruction; no new sheaf.

Tensor geometry reread for AC2/EH and twisted EH_mu in TENSOR_GEOMETRY_TWO_TARGETS.md: excess threshold X^{-1/2+eps} vs EH N^{-theta}; multi-modulus cyclotomic degree/locations fail; no two-point/signed/parity functional; growing modulus/shift outside regular data; need budget m^{1+o}<=X, family-uniform, two-point, parity.

Summary of Z homology output in WHAT_Z_HOMOLOGY_GIVES.md: exact divisor complex chi=mu, exterior/sphere model, prime suspension T_p, L/log and 1/zeta, D/Cartier modp, exact divisor switching; no analytic bound/small model/upper HS/additive mixing.

Z analogues catalog in Z_ANALOGS_CATALOG.md: PNT/GRH/BV/EH; fixed-form Chowla & Lambda*mu (OpenAI/LWW/Hughes); averaged pair correlation/AF compression+Farey; no Z theorem gives EH>1/2 AC2 max_a growing moduli, twisted EH_mu growing modulus/shift, or finite pure small model for mu.

Two Z cohomologies + crosscut in TWO_Z_COHOMOLOGIES.md: standard Alpoge D deRham/Cartier + AF Weil compression; invented incidence/exterior; crosscut rho_s([m])=m^-s maps V=prod(1-e_p)->1/zeta, T_p->p^-s, L->-d/ds, zeta zeros=poles on Re1/2. Fails additive convolution (Mellin gives multiplicative) and prime powers/Lambda exterior obstruction.

Historical analogues for the two gaps recorded in HISTORY_TWO_GAPS.md: Gap1 BV/BDHT-EH/Montgomery-Yildirim/CLR/AF/Farey+KLM; Gap2 Chowla/Elliott/parity sieve/MRT/Tao fixed-form OpenAI-LWW-Lichtman-Hughes/BV/large-sieve; exact missing uniform max_a/growing modulus/shift.

FF-under-Z imitation template in IMITATE_FF_UNDER_Z.md: steps Stickelberger->incidence/Mellin, g=r+s^p->Alpoge D/Cartier q-series, fibres->T_p, short sums->GRH/AF, linear forms->fixed-form 2026, Bagshaw->AF Farey; assembly conditional on AC2 + twisted EH_mu.

AP substitution opening AP_SUBSTITUTION_OPENING.md: for fixed k,a substitute n=a+km gives forms km+a,km+a+h and bound (N/k)L^{-c}; summing k loses only log K (no 1/k or N^{theta'/2} loss). Remaining: uniform in growing k/a, arbitrary log exponent A (current fixed c), average term, growing shift h=N for Goldbach.

Modulus dependence quantified in MODULUS_DEPENDENCE_HUGHES.md: AP forms k m+a,k m+a+h give reduced fa=1,nu=h fixed (residue a cancels); progression congruence via chars mod k gives factor k, needing log x>=C k^{1/(A-1/2+eta)} or A~logk/logL; fixed-A fails for polynomial k; final log exponent capped 1/2-eta (Lambda*mu)/1-eta (mu*mu).

Period-uniform Hughes attempt PERIOD_UNIFORM_HUGHES_ATTEMPT.md: source gives factor a1*a2=k^2 (interval rescale k + congruence char mass k); gcd/prime splitting reduces indicator separation mass to 3^{omega(k)} (average log^O), but scale factor a1=k remains; need direct AP cofactor estimate scaling with AP length.

AP cofactor path AP_COFACTOR_PATH.md: Section3 AP estimate gives x/y density; direct congruence could cancel a1=k, but Type I/large sieve requires modulus y<=ff^{1/10}=exp(L^kappa/10)=N^{o(1)}, far below N^{theta'}; polynomial k would need kappa=1 forbidden.

Single-residue insight SINGLE_RESIDUE_INSIGHT.md: Goldbach diagonal residue a=N, twin transfer residue a=-h with signed mu(k)deg k; max_a was overstrong. Removes max_a obstacle; opens signed divisor switching for twin; growing k/log power remain.

Executed steps 1-4 in EXECUTE_FOUR_STEPS.md: (1) twin reduced to signed mu(k) discrepancy, no max_a; (2) AP substitution single residue, twin growth k vs Goldbach growing shift N; (3) small k<=exp(cL^kappa) TypeI AP/E^kappa plausible but large k tail open, fixed log exponent; (4) Goldbach growing shift, AC2 max_a upper pair correlation still open.

Signed twin BV attack SIGNED_TWIN_BV_ATTACK.md: signed sum = sum_{k<=K,m} mu(m)Lambda(km-h) with K<N^{theta'}<sqrtN; unweighted AP covered by BV level1/2, but quotient mu(m) expansion moves moduli kd above sqrtN; small-divisor part BV-accessible, balanced range is parity/μ barrier.

Vaughan product attack VAUGHAN_PRODUCT_ATTACK.md: apply LWW weighted Vaughan to Lambda(km-h); Type I moduli d<=U<sqrtN periodic counts K*gcd(m,d)/d + O(1), boundary/K factors need dyadic/hyperbola mu-BV; Type II q=de<=N^{2/5} possible, q>sqrtN needs new bilinear product estimate.

LWW engine product fit LWW_ENGINE_PRODUCT_FIT.md: weighted Vaughan on Lambda(km-h) gives Type II equation km-d*ell=h = 2x2 determinant equation, structurally matching LWW primitive-vector/SL2 Type II; need check fixed h, k<=N^theta cutoff, mu/roughness weights, Type I and log exponent.

LWW Prop4.2 fit check CHECK_LWW_PROP42_FIT.md: not direct black box (auxiliary a,b shift 2(a-b), only two coefficients, no k-support/roughness coupling); SL2 primitive-vector engine structurally suitable for km-d*ell=h, needs fixed-h major arc/weights adaptation and small-k split.

Attack items 1-3 imitating FF in ATTACK_123_IMITATE_FF.md: item1 twin formal sum k gives N L^{-c} log but uniform growing-k/arbitrary A + determinant adaptation missing; item2 Goldbach growing shift N/coefficient k, LWW Remark3 under GRH/Quasi-RH lead; item3 AC2 needs uniform AP Weil compression max_a/sharpT; AF/Farey only diagonal/lower-rank.

LWW Remark3 growing-shift attack in LWW_SHIFT_GRH_ATTACK.md: BV independent h; growing h enters coprimality/tau(h)=N^{o(1)}, TypeII determinant RHS h(a-b) and kernel H_{-h} changing primitive-vector estimates; even fixed h LWW only qualitative/loglog and Hughes fixed exponent<1/2, so N/L^A all A remains open.

Type I hyperbola attack TYPE_I_HYPERBOLA_ATTACK.md: after Vaughan, Type I reduces to two-linear-form mu(d1 r+m0)*R_Z(k1 r+c0)log with d1<=N^1/5, k1<=K, c0~kd; BV per AP loses U*K factors; need uniform coefficients/roughness and h-divisor handling; not automatic.

Tensor+FF-parallel synthesis TENSOR_AND_EXTERIOR_SYNTHESIS.md: tensor local labels for uniform growing coeff/family AC2; exterior tensor complex [d]x[m] on det[[k,d],[l,m]]=h models signed TypeII trace; arbitrary A via tensor amplification or finite-A transfer; missing small model/purity/two-point.

Fixed-A observation FIXED_A_SUFFICES.md: singular series bounded below absolute c>0, so positivity needs one fixed finite A0>0, not every A; transfer tail B0~C(A0)logN finite. Remaining compute A0 and get uniform fixed exponent >A0 (current 1/2,1).

A0 estimate COMPUTE_A0_TRANSFER.md: truncation b<=L^{A0} tail N L^{-A0}; finite C1,C2 log losses mean positivity needs fixed A* >= max(C1,C2)+1, not all A. Exact C1,C2/A* pending line-by-line HL/MV extraction; current exponents 1/2,1 must be raised above fixed A* or A* lowered.

Crude A* estimate added COMPUTE_A0_TRANSFER.md: b cutoff Y=L^{A0+2}, Cauchy tau3 squared/phi loss <=L^12 (sqrt L^6), Euler tails L^5; conservative A*=30 suffices for positivity; current exponents 1/2,1 far but target finite.

Tightened A* in COMPUTE_A0_TRANSFER.md §6 via exact pole order: sum tau3^2/phi ~ (log X)^5 (Dirichlet zeta^5 average log^4/partial summation) so C1=5 (safe6), Cauchy loss L^3; choose A0=1 tail L^-2, A1=4, A2=3 => A*=4 (safe5) suffices; fixed-form exponents 1/2,1 still need boost above4.

transfer_remainder_check.py upgraded: growth fit X>=1e4 slope5.784 consistent safe C1=6, tail table A0=1..5, minimal residual-exponent parameters A1=4,A2=3,A*=4, twin/Goldbach normalized singular factors min1.000000.

MAJOR correction in COMPUTE_A0_TRANSFER.md §7: exact lcm-pair weight w(z)=2^{#sq primes} exponents<=2 gives sum w^2/phi ~ C log X (numerics slope1.12), not tau3^2 log^5; Cauchy loss L^0.5; EH_Lambda needs >0.5, twisted EH_mu needs >1 due one log coefficient; A*=2 suffices (was4,30). Hughes exponents 0.5-eta,1-eta still just short; avoid log factor could drop A*>0.

S2 log-weight bookkeeping coded s2_weight_bookkeeping.py and COMPUTE_A0_TRANSFER §8: constant cumulative E_abs<=N L^-A gives weighted E<=N L^{1-A} (need A>1 strictly); if cumulative decays t^-delta then any A>0 suffices; termwise Hughes accumulated gives N L^{2-c}; finite N=50000 twin probe printed D_k stats.

Signed weighted TypeI/II insight SIGNED_WEIGHTED_TYPEIII.md: on squarefree f+h=km, mu(k)mu(f+h)=mu(m), log(f+h)-logk=logm, so S2=-sum_{k<=K,m}mu(m)Lambda(km-h)log m. Extra log m fits LWW coefficient bound |alpha_m|<=L^C R_Z (C=1), absorbed by arbitrary-A TypeII; removes separate weighted EH_mu/A2>1 obstacle; remaining hard core uniform growing-k TypeI/II.

LWW auxiliary-weight route LWW_AUX_WEIGHT_ADAPT.md: direct Prop4.2 needs prime-band products a,b; consider attaching LWW W to m/ell to recreate prime-product structure for Cauchy/QY; then fixed-shift matrix and recovery/sieve errors + k cutoff remain open.

LWW W recovery finite probe coded lww_w_recovery_probe.py / LWW_AUX_WEIGHT_ADAPT §5: N=20000,K=50, terms139330 marked-m fraction0.108, T3=-3360 but T3W(m)=81020, T3(1-W)=-84380, W(ell)=3979; shows recovery error major issue; asymptotic open.

lww_w_recovery_probe rho-scan: meanW 0.49..0.75, T3Wm/T3 -21..-25, error ratio huge all rho; W not pointwise ~1, LWW structured major-arc normalization needed; finite diagnostic only.

LWW structured residue probe lww_structured_recovery_probe.py / LWW_AUX_WEIGHT_ADAPT §6: bands P=385 exact m_W, mean Wbar=1, var~15, T3Wbar/T3 -24..-27 huge; pointwise recovery fails, full Section5 major-arc average needed.

LWW W divisor expansion verified lww_divisor_expansion_check.py / LWW_AUX_WEIGHT_ADAPT §7: W(n)=sum_{d|n}c_d exact for bands P1/P2, n<=50000 mismatches0; truncation avg error R1=0.174,R2=0.0028 factorial decay; need embed sum c_d into determinant engine.

R_Z restriction + W(m) embedding checked lww_typeiii_divisor_embed.py / LWW_AUX §8: R_Z(d)=R_Z(ell)=1 forbids band primes in d,ell so W must attach to m or k; finite W(m) divisor expansion direct vs expanded mismatch0, 4911 expanded terms, max k*q finite 9945; asymptotically q<=x^o; remaining bound expanded determinant uniformly in kq.

W(m) embedding analysis LWW_AUX_WEIGHT_ADAPT §9: q band divisors N^{o(1)}, sum|c_q|<=L^{O(K)}, kq<=N^{theta''+o} absorbed by slightly larger theta''; but LWW R_Z(m) roughness hypothesis fails for m/expanded u, need split smooth/rough m; open.

Candidate fix LWW_AUX §10: shift W bands ABOVE Z (a_i 1/4..1/3) so R_Z(m)=1 compatible with W(m)>0; q subpoly exp(O(L^{1/3}logL)); p>Z|m and p|n=km-h implies p|h impossible so coprime d,ell; split Z-smooth negligible via Dickman. Need redo LWW major-arc/Props with bands above Z.

Checked a_i<1/5 cap in LWW_AUX §11: sparse lemma log bound improves with larger logP (L^{1-a}logL=o(L) any a>0); divisor expansion x^o for any a<1; so bands in (1/4,1/3)>Z compatible with sparse estimate. Remaining: R_Z/band primes in rough variables, fixed-shift QY/operator adaptation.

LWW_ASSESSMENT update: under GRH theorem, twisted mu in AP mod q and twist psi mod K has pointwise bound <<sqrt(x)(log Kqx)^3 << x/L^A uniformly q,K<=x^{O(1)}; resolves earlier twisted-BV TypeI hurdle; remaining adaptation major-arc/TypeII fixed shift + bands above Z.

Structural mismatch LWW_AUX §12: LWW QY needs W on argument N with N=ah and Cauchy over common cofactor h; W on m/k gives no common variable. With bands above Z, R_Z(N)=1 allows W(N)>0, so attach W to N=km-h -> km-d*ell=a*h with subpoly a, then adapt QY to four-term equation; W(m)/k route dead for direct LWW.

W(N) bands-above-Z probe lww_wn_embed_probe.py / LWW_AUX §13: Z=3 bands>Z, R_Z on d,ell, terms9980, W(N) nonzero2381, T3W/T3=0.303, exact expansion mismatch4e-12; W(N) placement well-behaved vs W(m). Remaining four-term km-a r=h Cauchy/QY.

MAJOR structural match LWW_AUX §14: with bands>Z and W on N=km-h, expand W(N)=Σ_{a|N}c_a, N=ar; T3W=Σ_a c_a Σ_r H(a,r) Σ_{km=ar+h}1_{k<=K}μ(m)logm; Cauchy over common cofactor r gives bkm-a k'm'=h(b-a), exactly LWW QY bmn-ars=2(a-b) with shift h. Remaining H(a,r) moments, bands>Z local gcd, k cutoff, H_{-h}.

H(a,r) size/moment LWW_AUX §15: pointwise τ(ar)log can be N^o but a has O(KR) band primes so τ(a)<=L^{O(K)}; sum_{r<=R}H(a,r)^2<<R L^{O(K)} via tau^2 average; fixed log loss fits arbitrary-A, so weighted Cauchy over cofactor r plausible; implement weighted QY + fixed-h kernel.

Finite weighted Cauchy probe lww_qy_weight_probe.py / LWW_AUX §16: H_a(r),F_a(r) grouping verified for N5000,K30,Z3; 21 band a,423 pairs, Cauchy ratios<=1 max0.8505; H norms sizable confirming need L^{O(K)} moment.

Weighted QY issue LWW_AUX §17: Cauchy over r gives QY bkm-ak'm'=h(b-a) with extra weights H(a,r)H(b,r); pointwise τ(ar)log may N^o but sum H²<<R L^{O(K)}; possible if weighted QY moment theorem with common-cofactor weight τ(r)^2/H mean-square; or expand H into divisors/open.

Alternative Cauchy over m LWW_AUX §18: T3W=Σ_m μ(m)logm G(m), |μlog|<=L so Cauchy gives N L^2 Σ|G|^2; expand W and H into divisors gives QY k'D-kD'=h(k-k') with D=dell,D'=d'ell', bounded divisor weights, no H common cofactor; expand k cutoff/bands; promising vs H weight.

Exact QY match LWW_AUX §19: k'D-kD'=h(k-k') <=> (D+h)/k=(D'+h)/k'=m, exactly LWW fraction QY (mn+2)/a=(rs+2)/b with D=dell, denominator k<=K, shift h. No H common weight after expansion; remaining only large summed k,k'<=N^{theta'} operator-scale adaptation vs LWW a,b=x^o.

Large-k major-arc analysis LWW_AUX §20: LWW frequency k_f<=L^A0 separates phase via 6 chars using (abmnrs,k_f)=1 from bands>exp(L^1/10)>k_f; ours k,k']=K=N^theta can share primes k_f and are ~N^{2theta} summed vars not subpoly band products; need gcd split and operator/large-sieve treatment of k,k'.

LWW_AUX §21: gcd(k,k_f) solved by splitting c|k_f^∞ (tau(k_f)<<L^o, absorbable); large k,k'<=N^{theta'} major-arc phase coefficients remain; need treat k,k' as matrix/operator variables or prove uniformity of major-arc estimates with polynomial coefficient scale.

Large-k QY scaling quantified LWW_AUX §22 and qy_k_scaling_probe.py: naive Y=K major-arc bound loses factor K; finite N4000 S2/N 130->216 for K5->40; need operator/divisor-switching to reduce K loss to log or k as averaged factor variable.

K-loss recovery LWW_AUX §23: k<=K<sqrtN small divisor of N+h; QY has ~N K (m,k,k') triples; closing requires shifted-divisor correlation estimate over k,k' or LWW operator extended to extra k variable; naive divisor bounds insufficient.

Finite k-diagonal/offdiag probe qy_k_scaling_probe.py / LWW_AUX §24: N4000 K5..40 Diag/N 130->196 dominates, Off/N 0->20; diagonal plausible log/divisor moment absorbable, offdiagonal needs QY operator; suggests split K-loss recovery diagonal moment + offdiag.

Correction LWW_AUX §27: N L^9 is NOT o(N) (larger than N); diagonal only K-free, not log-saving; m-Cauchy kills μ sign, must return to sign-preserving r-Cauchy weighted QY and seek N/L^A saving.

Coding for gaps: qy_k_scaling_probe updated Off/(NK) (0.35-0.51 at K20/40, Off/Diag .04-.10); z_goldbach_shift_probe FFT C(N)=ΣΛ(n)μ(N-n) N<=2e5 rms/sqrtN ~3 constant mean|C|/N decays ~N^-1/2 (finite diagnostic).

AC2 finite q=1 probe ac2_zero_probe.py: first250 zeta zeros mpmath, Lorentzian pair sum F(T)/T 0.05->1.12 for T20..200, F/(NlogT) ~0.33..0.54; q=1 diagnostic only, no max_a/average proof.

Offdiag probe qy_offdiag_cancel_probe.py / LWW_AUX §26: Signed/Abs=1, OffAbs/N~K/4; m-Cauchy kills mu sign; correction §27: diagonal N L^9 also not o(N); need sign-preserving r-Cauchy weighted QY for N/L^A.

FF counterparts of last gaps catalogued in FF_COUNTERPARTS_LEFT.md: offdiag QY <-> FF uniform Cor6.1 sum over k (exponential q-saving); growing shift h=N <-> FF diagonal F-kz (degree only, no shift height); AC2 <-> Bagshaw averaged EH via discriminant sheaf/trace sums. Z lacks uniform k / growing h / max_a sharp-T analogues.

Simplification LWW_AUX §28: H(a,r)=H_0(ar) depends only on product N=ar=km-h; T3W=Σ_{k,m} μ(m)logm W(N)H_0(N); H_0 is divisor convolution μ*cV truncated, can expand divisors of linear form N like W; common-cofactor weight is H_0(D)H_0(D') on product args D=km-h,D'=k'm'-h.

CRITICAL correction LWW_AUX §30: full k-sum gives Λ(f+h) so unrestricted T3W is Λ×Λ twin correlation, NOT LWW Λ×μ (which has μ(N+2)); §29 comparison withdrawn. Cutoff k<=K essential; truncated μ(m) is the only LWW-like object; no full-k shortcut.

Spectral shifted-convolution attack SPECTRAL_SHIFTED_CONV_ATTACK.md: T3W=Σ_{k<=K,m} μ(m)logm A(km-h)W with A rough large-divisor Λ part, determinant km-dell=h; classical DI/Kloosterman/spectral methods could target truncated μ-weight uniformly k,k'<=K; full K gives twin ΛΛ parity barrier; no proof.

Direct T3W probe t3w_signed_truncation_probe.py / LWW_AUX §31: N4000 K5..full Signed/Abs 0.0016..0.127 strong mu cancellation (abs3-4.7e4 vs signed47..6042); supports signed r-Cauchy/LWW route; full k still grows finite no asymptotic proof.

T3W scaling probe t3w_scaling_probe.py / LWW_AUX §32: N1000..6000 theta .4/.48 abs/N 4.8->11.6, signed/N O(1) oscillatory (neg at N2k/6k), Signed/Abs up to .12 down to .003; strong mu cancellation supports sign-preserving QY/spectral, finite only.

Offdiag cancellation probe extended N=16000 K=48: Diag/N272.7, OffSigned/N=OffAbs/N15.03, Signed/Abs=1.0000; no sign cancellation persists, Off/Diag0.055; m-Cauchy still signless.

r-Cauchy sign probe qy_r_cauchy_probe.py / LWW_AUX §33: N10000 K10..160 QrSigned/Abs .026-.072 strong mu cancellation; T3W/N O(1) signed; T3W²/(R Qr) .06-.15 so trivial Cauchy bound still loose; supports r-Cauchy signs, needs operator QY bound.

Twin TypeII homology probe twin_typeii_homology_probe.py / TWIN_TYPEII_HOMOLOGY.md: 170 tuples N1500,K30; weighted parity trace equals T3W (-582.37319) mismatch0; ranks even88/odd82; divisor boundary changes det in 512/512 -> no natural differential; homology only exact chain model.

FF parallel Twin TypeII documented in FF_PARALLEL_TWIN_TYPEII.md: FF solves via SS Cor6.1 per-k saving q^{d'(1-c)} + q^e sum; Z lacks Lemma3.2 character translation, Cor2.7 short character sum, and uniform per-k saving; must replace by weighted QY or spectral/Kloosterman for km-dell=h.

FF direct imitation quantitative mismatch in FF_PARALLEL §6: FF q^e*q^{(n-e)(1-c)} exponential beats k; Z termwise fixed-k log gives N L^{1-c} not N/L^A, power N^{-delta} needs delta>theta'; must handle summed determinant k,k' not termwise.

Per-k vs across-k probe t3w_perk_cancellation_probe.py / LWW_AUX §34: N6000 K160 sum|t_k|/sum_a~0.3 (within-k cancellation), sum_t/sum|t_k| small/oscillatory 0.04-0.12 (across-k too); supports summed k QY operator bound.

Strengthened cohomology proposal STRENGTHEN_COHOMOLOGY_SL2.md: replace divisor incidence (fails preserve det 0/512) by SL2/Farey complex of determinant-h matrices with unimodular row/column moves preserving det; connects LWW primitive vectors; obstacles weights/cutoffs non-SL2, large boundary, mu non-smooth; finite graph test proposed.

SL2 determinant graph probe sl2_determinant_graph_probe.py / STRENGTHEN_COHOMOLOGY_SL2 §6: h=2,B=12 box vertices226 edges368 connected cycle rank143 boundary vertices43.4% edges58.7%; parity even128/odd98; confirms large cycles/boundary in finite truncated complex.

Imitate SL2/DI/BFI/modular-symbol/Eisenstein/tensor blueprint IMITATE_SL2_SPECTRAL.md: Smith-form/SL2 parametrization det matrices, Kuznetsov/DI/BFI spectral shifted convolution, Eisenstein boundary cohomology, adelic local labels; main mismatch non-automorphic mu weight, sharp large boundary, k up to N^theta; no proof.

Constrained SL2 weighted graph probe sl2_weighted_graph_probe.py / STRENGTHEN §7: h2 K15 B40 U=V5 Z3 rough; 31 vertices,0 edges/cycles (31 components), boundary8/31, weighted signed/abs .183; constraints destroy elementary moves/cycles.

QY matrix probe qy_matrix_operator_probe.py / LWW_AUX §35: N5000 21 bands M=GG^T PSD spectral radius1.6e6->1.4e7 K10..80, no negative modes; sign cancellation reduces entries but matrix norm huge/loose -> need deeper operator/spectral.

LWW Props adaptation failure line LWW_PROP_FAILURE_LINE.md: operator domains/coefficient count K^2, major-arc kernel scale Y vs K, primitive-vector congruence structure absent for arbitrary k, Cauchy Qr range N not N/Y; first failing estimate is Prop5.3/4.6 weighted operator moment uniform k,k'<=N^theta.

Weighted operator moment attempt WEIGHTED_OPERATOR_MOMENT_ATTEMPT.md: Cauchy over k,k' loses K or K^2; phase mod k_f only reduces count to K^2/k_f not cancellation; det=k'D-kD'=h(k-k') not fixed SL2 det; no prime-band tuple structure; need spectral direct summed k,k' bound. Finite probes confirm QY norm PSD/trace huge.

T3W scaling extended N=8000: theta.4 signed/N-.353 abs12.21 Signed/Abs-.029; theta.48 signed/N.0006 abs13.13 ratio~0.00005; abs grows, signed bounded/oscillatory, strong cancellation persists.

Twin TypeII programme TWIN_TYPEII_PROGRAMME.md initiated: Track A circle/spectral Kloosterman major/minor arcs for product exponential sums with mu; Track B weighted LWW operator moment for k blocks; Track C modular-symbol boundary+tensor local; Track D finite diagnostics; feasibility checks listed.

DFT spectrum probe t3w_dft_spectrum_probe.py / LWW_AUX §36: exact FFT correlation matches T3W 2201.504; abs spectral sum47430 ratio.046; low-freq |r|<=50 only1.4% abs energy; cancellation spread across frequencies (finite).

Global spectral/Kloosterman attempt GLOBAL_SPECTRAL_KLOSTERMAN_ESTIMATE.md: exact Parseval/DFT representation T3W=int Fhat Ghat*; major arcs q<=L^B controllable GRH/BV with polylog loss; minor arcs need additive-twisted mu exponential sums at growing rational q, no L-function/GRH bound; splitting AP loses q; conditional sqrt spectral bound would close.

Twisted mu literature check TWISTED_MU_LITERATURE.md: Davenport uniform max|S_mu(alpha;Y)|<<Y/L^A (all A, pointwise), Hajela-Smith/Baker-Harman conditional power Y^{b+eps} b>1/2, Wei Zhang 2204.04613 improves conditional via zero-density; no sqrt uniform under GRH. Pointwise N/L^A insufficient for DFT correlation (gives N²/L^{2A} or N L^C); need phase/spectral Kuznetsov or uniform sqrt.

Twisted mu exp finite probe twisted_mu_exp_probe.py / TWISTED_MU_LITERATURE §5: Y5000 q5..37 max/sqrtY .42-1.48 and rms .33-.83 vs GRH triangle sqrt(qY) ratio.19-.35; empirical square-root behavior; finite only; motivates averaged/large-sieve character bound.

Twisted mu large-sieve attempt TWISTED_MU_LARGESIEVE_ATTEMPT.md: exact average sum_a|S_mu|^2=q sum_{n==m(q)}mu mu; diagonal gives sqrtY RMS but max needs Chowla AP; GRH+chars triangle sqrt(qY); large sieve over q average O(Y) but max loses Q; finite probe matches sqrtY empirically; no proof.

Mobius Euler-characteristic attempt MOBIUS_EULER_CHAR_ATTEMPT.md: exact weighted cell model X(h,K) parity trace=T3W; no det-preserving differential (divisor fails 0/512; constrained SL2 graph isolated); total h gives Lambda x Lambda parity barrier; Euler integration needs purity/Betti small model absent; no analytic bound.

Tensor AC2 items1-5 TENSOR_AC2_1_5_ATTEMPTS.md: (1) no bilinear phase tensor functional; (2) m^2->m^{1+o} or moduli aggregation fails cyclotomic degree/union-class; (3) family-uniform/max_a tensor unavailable; (4) sharp T smoothing by dyadic Gabor windows feasible with log losses; (5) rank-trace direction gives lower not upper HS bound, impossible.

Item4 refined TENSOR_AC2_1_5_ATTEMPTS §6: boundary smoothing error << H(φ log)^2; target φ T x^eps requires H<=T x^eps/(φ log²); for T~x^eps, q~x^{1-4eps} needs H<=x^{-1+6eps}, exponentially narrow/derivative blowup; smoothing works only large T<<?; low-T/sharp sup remains obstructed by φ(q).

Two-boundary smoothing checked TENSOR_AC2_1_5_ATTEMPTS §7: upper/lower average leaves linear <psi,E+-E-> or at best quadratic ||E+-E-||^2 ~ H φ² log²; no improvement; still need H<=T/(φ), low T fails; multi-boundary/Richardson cannot kill quadratic without zero repulsion or averaged/maximal bound.

AC2 boundary alternatives AC2_BOUNDARY_1_3_ATTEMPTS.md: (1) dispersion of boundary cross reduces to offdiag zero-pair/max_a; (2) T-average/maximal inequality lacks orthogonality/cluster repulsion for zero exp sums, sup loses polynomial; (3) direct sharp cutoff dual Fejer kernel/phi² boundary is original AC2; none closes.

Tried AC2 historical analogues IMITATE_AC2_ANALOGS.md: (1) Montgomery gives diagonal/smooth, max_a/offdiag/sharpT fail; (2) KLM exact reduction only; (3) BDHT/BV level1/2/EH circular, large sieve diagonal; (4) AF compression lower rank not upper HS/max_a; (5) FF Weil/Deligne nontransferable; (6) GUE heuristic only.

Strong KLM/Yildirim C2 note STRONG_KLM_C2.md: pointwise Conjecture2 (F_q<=φ(q)T x^eps all q<=x^{1-eps}, a, T>=x^eps) implies AC2/EH_Lambda<1 immediately; unavailable (short-T T<x/φ(q), max_a/sharpT); still does not give twisted EH_mu; open conjecture.

Coding diagnostic ac2_dirichlet_family_probe.py: real chars mod8/12/24 T<=60; at logx=0 max/(φT) up to22.7 (cross terms add), at logx=10/100 max/(φT)~1.0-1.8 and max/avg~1.2-1.7 independent q; supports large-x phase randomization/C2 plausibility (finite only, no proof).

Step1 complex-char probe ac2_complex_char_probe.py (q=5,7,11 T=30) confirms large-x suppression max/avg~1.2-1.8 vs phi(q) at x=1. Step2 AC2_COMPLEX_AND_OFFDIAG.md: missing OFF-CHAR max_a|O_q|<<phi T x^eps reduces via explicit formula to short-window Lambda-Lambda pair correlation in AP; diagonal large sieve/Montgomery-Vaughan cannot prove max_a.

Twin circle-method pass TWIN_CIRCLE_ARC_ATTEMPT.md + twin_circle_rational_probe.py: major arcs fixed/polylog q controlled by GRH AP (power saving q K^{1/2}sqrtN) or pointwise Davenport N/L^B (summing m<=N/k no K loss); minor arcs remain open because pointwise bound integrated with Ghat loses N (L1) or gives N sqrt(log) (L2); finite rational probe max major |Fhat|~0.27 l1, random minor rms/l1~0.02 but spectral product ~100x T3W.

Added ac2_complex_logx_scan.py: q11 T30 104 logx values; only logx=0 gives max/avg=8.95; logx>=2 all ~1.2-1.8, max/(phi T)~1.0-1.6, no resonant spike up to1000 (finite only).

PAPER + LEAN PASS (latest): wrote `docs/paper/goldbach_full.tex` / `.pdf` (11 pages; FF unconditional asymptotic, FF twin q>212000p², exact-threshold gap/residual, conditional Z theorem, AC2/OFF-CHAR, Twin Type II, numerical enforcers, Lean scope). Added `lean/Goldbach/PaperSkeleton.lean` proving transfer positivity, QY fraction parameterization, determinant gcd split, and exact-degree rational 112; existing `Deterministic.lean` identity lemmas compile. Fixed E=4 residual endpoint typo 359->353 in notes.

FULL LEAN ARGUMENT PASS: added `Arguments.lean` (GoldbachRep/TwinRep existence from positive weighted sums, combined transfer chains, rational exponent saving 5/19, native_decide residual prime counts 4497+13+2+1+1+1=4515). Paper updated: all deterministic arguments Lean-verified, analytic conditions remain hypotheses.

FF NOTE REVISED (latest): `docs/paper/ff_goldbach_note.tex/pdf` now explicitly separates unconditional asymptotic Goldbach (q>Q0,E>=3), conditional exact threshold q>75353p² with Lemma BC erratum + 4515 residual fields, and valid twin q>212000p²; erratum twin wording corrected (twin does not use Lemma BC).

REVIEW PASS (latest): centralized duplicated sieve helpers in `scripts/numeric_utils.py` and shared LWW finite model in `scripts/lww_finite_model.py`; removed dead code in twin_circle probe; ENFORCERS now covers all 69 scripts + Lean files; stale FF claims in STATUS/NEXT/Z_ATTACK/FINAL_THEOREM/ASSEMBLED and z_progress updated to unconditional-asymptotic vs conditional-exact distinction.

GALOIS INVESTIGATION (latest): `GALOIS_GROUP_ACTION_INVESTIGATION.md` examines whether Gal(Qbar/Q)/SGA/Grothendieck can address gaps. Findings: FF uses canonical Frob_q + Deligne purity; over Q no canonical Frobenius/weight bound, Spec Z no finite-field trace formula, mu not finite-dimensional Galois trace, and cyclotomic Galois quotient is abelian so max_a is non-conjugacy Fourier l-infinity; none closes AC2 or twisted EH_mu; modest group Fourier/anabelian/Langlands paths only reformulate obstructions.

FF-GALOIS IMPROVEMENT NOTE (latest): `FF_GALOIS_IMPROVEMENTS.md` analyzes whether further Galois action improves FF. Already fully used (Frobenius/discriminant/Deligne purity); possible gains only via exact Betti/gcd(E1,E2) overlap in SS22 degree bound R=112->101 or fixed-q exact cohomology, both open; Bagshaw 9/10, twin modulus-degree restriction, and Lemma BC coprime product need new analytic/cohomological bounds, not merely Frobenius purity.

GALOIS LEAN PASS (latest): added `lean/Goldbach/GaloisResults.lean` (abelian conjugacy trivial; worst-case R=112, E1<=37/38, E2<=75/38; gcd saving 29/100 -> R=100.98; rational threshold 75353 check). Compiled; README/ENFORCERS/full paper Lean section updated.

TENSOR-FROBENIUS CANDIDATES (latest): `TENSOR_FROBENIUS_CANDIDATES.md` classifies Frobenius roles in tensor geometry (local Fermat x->x^p, auxiliary Dwork q-power, Galois class sigma_a) and tests candidates over Z: fixed-q cyclotomic sigma_a exact but growing compositum exponential/singleton classes; Adams/complex conj/Hecke/T_p/tensor-square each insufficient; no finite trace object for mu or additive Goldbach.

Z COHOMOLOGY ABSORPTION (latest): `Z_COHOMOLOGY_FROBENIUS_ABSORPTION.md` analyzes absorbing tensor Frobenius into Z cohomology. Fixed-q cyclotomic Frobenius IS absorbed algebraically via twisted exterior C_{Z,q}=Lambda^*⊗Q[G_q]^dual with T_{p,chi}=chi(p)T_p, crosscut rho_{s,chi}([m])=chi(m)m^{-s} -> 1/L(s,chi); local Frobenius partially via T_p/D; Dwork/Adams need divided-power sector+frobenius lift (not absorbed); tensor-square only algebraic, no additive/Hermitian convolution. No small model/purity/max_a/twisted EH gain.
ADDED to Z_COHOMOLOGY_FROBENIUS_ABSORPTION §9: gap scorecard; absorbed fixed-q model gives twisted Euler product/L-prime bookkeeping only, closes no gaps (AC2 max_a/pair correlation, twisted EH_mu additive convolution, Twin TypeII, Goldbach h=N, Li-Liu norm all unchanged).

PAPERS+LEAN FROBENIUS UPDATE (latest): all three PDFs updated with Galois action/tensor Frobenius/Z-cohomology twisted absorption, gap scorecard, FF exact-degree/gcd 29/100 route; added lean/Goldbach/CohomologyFrobenius.lean verifying twisted Euler product, twisted shift eigenvalue, D T_p=p T_p D, T_p^2=0.

NUMBER-FIELD EVIDENCE (latest): `NUMBER_FIELD_GOLDBACH_EVIDENCE.md` + `scripts/number_field_goldbach_probe.py`. Statements (G-K)/(T-K): local admissibility requires alpha≡0 mod all norm-2 prime ideals (Goldbach) and delta≡0 mod all norm-2 prime ideals (twin). Finite scans: Z[i] excluding norm2 prime gives 144 failures all inadmissible residue a+b odd, 0 admissible failures; admissible twin shifts have 22-26 large pairs vs 0 for inadmissible; Z[omega] no norm2 prime ideal, 0 additive failures and 13-25 large twin pairs for all tested shifts. No proof in general number fields; class group/units/Hecke obstructions noted.

ZHANG/TAO/MAYNARD APPLICABILITY (latest): `ZHANG_TAO_MAYNARD_APPLICABILITY.md` reviews Zhang bounded gaps/smooth-moduli distribution, Maynard multidimensional sieve, Tao/MRT log-averaged Chowla; none fills AC2/OFF-CHAR (no all-moduli max_a/sharp-T pair correlation), twisted EH_mu/Twin TypeII (sieve nonnegative/parity, log-average loses pointwise AP/growing modulus/shift), or FF exact boundary; only partial distribution/averaged analogies.

COHOMOLOGY PAPER (latest): `docs/paper/cohomology_theories.tex/pdf` (10 pages) surveys all cohomology/homology/tensor theories used (finite-field etale/Weil, analytic Dwork-Cartier/explicit formula/Li-Liu, integer order-complex/exterior homology, twisted C_{Z,q}, tensor H/J/P), maps, identities (Z_sheaf Stickelberger, rho_s V=1/zeta, rho_{s,chi}=1/L), gap analysis, Lean verification scope.

GOLDBACH_FULL USAGE SECTION (latest): added §6.2 "Where each structure enters the proof" + table explicitly separating active inputs (FF etale/Weil SS22; Z KLM AC2+explicit formula+Huang-Li/Cantarini; Bagshaw; transfers) from bookkeeping/obstruction models (incidence/exterior, twisted C_{Z,q}, tensor H/J/P, Dwork-Cartier). Rebuilt 15-page PDF.

GOLDBACH_FULL EXPANDED (latest): merged cohomology_theories detail into goldbach_full §6 (étale/Weil, explicit formula/Dwork-Cartier, incidence/exterior, twisted C_{Z,q}, tensor H/J/P, Frobenius candidates, maps, usage table, Galois threshold scope, gap analysis); PDF now 19 pages.

GOLDBACH_FULL SELF-CONTAINED (latest): removed dependencies on internal papers/notes; embedded cohomology theories detail (19→25 pages) and appendices A-D: Euler-product FF lemmas 1-3 proofs, twin Prop h-twin proof, short/long-divisor asymptotic slicing, exact-degree discriminant-radical proof + 4515 residual; internal note refs removed; PDF 25 pages compiled clean.

LEAN CLAIM AUDIT (latest): added `FullClaims.lean` (rational R/gcd implications) and `LEAN_CLAIM_AUDIT.md` mapping every deterministic claim in goldbach_full to Lean theorem, documenting which analytic/no-go statements remain unformalized (Euler product lemmas, transfer estimates, slicing, polynomial-degree proof, infinite crosscuts, no-go claims, cited external theorems).

COHOMOLOGY BROAD APPLICATIONS (latest): `COHOMOLOGY_BROADER_APPLICATIONS.md` surveys broader uses: finite-field etale/Weil (already broad: trace functions, character sums, function fields); order complexes/general poset Mobius topology, matroids/arrangements/Stanley-Reisner; exterior free-fermion/squarefree sieve/Redheffer; twisted cyclotomic finite Fourier/Hecke L models; Dwork-Cartier p-adic/modular; tensor excess-template; explicit formula/compression; research feasibility table; no RH/Goldbach/parity claims.

INVENTED COHOMOLOGY EXPANDED (latest): both `cohomology_theories.tex/pdf` (13pp) and `goldbach_full.tex/pdf` (28pp) now have detailed treatment of invented incidence/exterior homology: chain complex & reduced homology, homotopy type theorem (squarefree sphere/non-squarefree contractible), Hall/Mobius theorem proof sketch, exterior presentation, T_p/L/D/rho_s identities, comparison table with etale + missing Weil axioms, affine-fibration spectral sequence.

FF INVENTED COHOMOLOGY ADDED (latest): added detailed section on invented function-field Mobius incidence cohomology over F_q[t] in both cohomology_theories (15pp) and goldbach_full (30pp): chain complex C_•(Q)=⊕_h C~_•(Δ(P_{Q-h})), Euler trace, Stickelberger map to discriminant Kummer sheaf H_c^*(U,L), divisor switching/affine fibration recursion; t-adic/reciprocal reduction G=H×U, function B(R')=Σ_{s∈H}a_d(sR'), Witt-vector/Artin-Schreier-Witt characters mod t^L, L-functions c_d(Λ)=[z^d]1/L(z,Λ), Plancherel/per-character binomial bound, missing uniform growing-conductor average; UABS target and finite probes.

FF INVENTED LEAN PASS (latest): added `lean/Goldbach/FFInventedCohomology.lean` verifying finite abelian-group MulChar orthogonality, pair orthogonality, Fourier inversion, and scalar-line sum definition/identity for the invented FF/Witt-character layer; papers/README/ENFORCERS updated.

NEW COHOMOLOGY PRODUCTS (latest): `NEW_COHOMOLOGY_PRODUCTS.md` proposes new outputs from invented FF cohomology: coprime-restricted local complex C(f;k)=tensor C_P(k) with chi=mu(f)1_(f,k)=1 (new Lemma BC model), divisor-switching/affine-fibration exact package, Witt-character expansion identities, conjectures (uniform slice Betti/small-model, uniform Witt L-infinity, glued cross-h complex), extensions to higher-genus/Dedekind/multivariate/multiple forms, and next steps.

MACHINERY REORG + STEP1 (latest): created MACHINERY.md hen-first index; implemented/verified coprime-restricted local complex C(f;k): scripts/ff_local_complex_probe.py (1926 (f,k) pairs in F_3[t],F_5[t], exact chain matrices/homology/Euler 0 mismatches) and Lean FFLocalComplex.lean (Euler product/status identities); updated README/ENFORCERS/papers.

STEP2 FAMILY COMPLEX PROBE (latest): scripts/ff_family_complex_probe.py computes finite chain/homology/Euler compression ratios: F3 chain/hom~8, |Euler|/abs~0.024-0.037; F5 chain/hom~3, |Euler|/abs~0.03-0.12; coprime local complex C^cop avg chain/hom~2.5 (F3)/1.64 (F5), max9/4. Shows family homology rank ~q^D and Euler cancellation much stronger than homology compression; cross-h differential/small model needed.

STEP3 GLUED COMPLEX PROBE (latest): scripts/ff_glued_complex_probe.py tests naive glued poset (h,g) with strict divisor incidence; matches S(Q) only 2/9 cases F_3[t] (mismatches 7; e.g. Q=t^3,D=3 chi 308 vs -3); compatibility variant also fails (92 vs -3). Empty H_-1 and intersection correction terms missing; need Cech/Mayer-Vietoris bicomplex for valid cross-h gluing.

STEP4 CONDUCTOR PROBE (latest): scripts/ff_witt_conductor_probe.py computes K_L-coset projection/exact-conductor residual of B_L. Results p3/p5: L=2 condL/rmsB~0.58(p3),0.45(p5); L=3 ~0.97-1.0 (p3),0.995-1 (p5); L=4 p3 ~0.78-0.91. Top conductor dominates; conductor truncation fails; need direct high-conductor Artin-Schreier-Witt bound uniform in L.

STEP5 GENERALIZATION (latest): extended local complex/Euler model to Dedekind domains (ideal factorization, class group independent topology) and multivariate UFDs. Added general_ufd_local_complex_probe.py verifying F_3[x,y] degree<=2: 132132 (f,k) pairs, 0 mismatches. Analytic Frobenius/Hecke bounds remain extra requirement; FFLocalComplex Lean theorem applies verbatim to arbitrary exponent/share lists.

ELLIPTIC CURVE MACHINERY (latest): `ELLIPTIC_CURVE_MACHINERY.md` + `elliptic_curve_machinery_probe.py`: etale/Weil H^1 purity/trace applies (68 curves F3/F5/F7 Hasse/weight/trace 0 failures); ideal/divisor local complex extends to affine elliptic curve coordinate ring with class-group independent Euler identity; finite abelian Fourier/orthogonality applies to E(F_q),E[n] but GL2 Frobenius nonabelian; CM case splits via Hecke characters; no direct Goldbach/twin parity gap closure.

BSD COHOMOLOGY ANALYSIS (latest): `BSD_COHOMOLOGY_ANALYSIS.md` explains BSD needs rank-2 Galois/etale H^1(E), Selmer/Sha/regulator/periods/central analytic L-value; invented rank-one incidence/exterior cohomology cannot encode rank-2 Frobenius/Tamagawa/Sha/periods or prove BSD; CM factorizes L into rank-one Hecke chars but still needs periods/regulator/Sha; formal rank-2 determinant extension merely reproduces Euler product. Function-field BSD lives in Artin-Tate/Tate cohomology of surface, not divisor incidence homology.

ELLIPTIC AFFINE IDEAL PROBE (latest): added elliptic_affine_ideal_probe.py and detailed ELLIPTIC_CURVE_MACHINERY §7-8: A=F5[E\{O}] for y²=x³+x+1 has #E=9 class group, zeta_A=P_E/(1-5T) matches through deg6, ideal mu coefficients 1,-8,19,-17,-44,217,-431, direct squarefree counts b1=-8,b2=19 match; class-group characters E(Fq) finite abelian Fourier applies; new directions class-group-twisted local complex/ideal-UABS/higher genus identity, BSD data still outside.

ELLIPTIC CLASS CHARACTER PROBE (latest): scripts/elliptic_class_character_probe.py verifies Cl(A)=E(F5)=C9 for E:y2=x3+x+1; B1/B2 class distributions; twisted Hecke L_A(chi,T) and inverse Mobius coefficients degrees1-2 vs direct squarefree counts: 27 checks, 0 failures; Fourier inversion/Parseval on C9 diff3.6e-15. Exact class-group abelian bookkeeping only; BSD data absent.

RESEARCH TARGETS & COUNTEREXAMPLES (latest): `RESEARCH_TARGETS_AND_COUNTEREXAMPLES.md` focuses T1 Coprime-UABS, T2 Witt-uniform L-infinity (normalized q^{(d-L)/2}), T3 uniform slice Betti/small-model/cross-h; counterexamples C1 naive gluing fails (2/9 matches; 308 vs -3), C2 per-fiber Morse impossible (#squarefree ~q^D), C3 conductor truncation fails (top conductor ~100%), C4 coprime local complex exponential chain dimension; implications/proof routes/next experiments recorded.

COPIME-UABS FINITE SCALING (latest): scripts/ff_coprime_uabs_probe.py checks all Q,k,D: F3 max ratios 1.33-1.73 (deg<=4), F5 2.24-3.20 (deg<=3), no trend/counterexample. Finite only.

T2 BOUNDED CONDUCTOR THEOREM (latest): `WITT_BOUNDED_CONDUCTOR_THEOREM.md` proves T2 for every fixed bounded conductor L<=L0: |B_L(R)|<=C(q,L0)d^{L0-1}q^{(d-L)/2} via principal char + function-field Weil RH for Dirichlet L-polynomials (degree M<=L) + Fourier inversion; in particular L<=p proved. Uniformity in growing L remains the open obstruction for this Fourier/individual-Weil-bound route (q^{L/2}d^L prefactors); not a no-go for all methods.

STEP1 CECH RESOLUTION PROBE (latest): added ff_cech_mv_probe.py; exact Cech resolution of divisor cover preserves Euler S(Q) and homology rank=#squarefree but expands chain dimension by 2^m-1 (e.g. F3 Q=t3,D3 factor sum1135 max255). Split h-label differentials prevent compression; need non-split quotient/MV differential.

TWO-FIBER MV PROBE (latest): added ff_two_fiber_mv_probe.py; common-divisor intersection always has maximum gcd g (nonconstant) -> cone, reduced homology0; MV mapping cone Euler=sum mu, homology=direct sum no reduction. F3 Q=t3,D2 9/36 nonconst gcd all cones. Natural common-divisor gluing homologically trivial; compression needs non-topological spectral/Fourier chain map.

CROSS DIFFERENTIAL TOY SUCCESS (latest): scripts/ff_cross_differential_probe.py builds actual F3 order complexes S1 (f=t3+2t) and S0 (f=t3+t), defines odd chain map φ edge->(1,-1), verifies chain-map and d²=0; homology direct (0,1,1) -> cross (0,0,0), Euler0 preserved. Proves algebraic feasibility; uniform arithmetic global φ remains open.

CROSS-DIFF CANONICAL OBSTRUCTION (latest): `CROSS_DIFFERENTIAL_OBSTRUCTION.md` records that natural common-divisor/poset chain maps are induced through cones and zero on reduced homology; toy arbitrary lift cancels classes but is noncanonical; translation/scaling/factor deletion/affine h-shift do not preserve divisor complexes. T3b needs a canonical coefficient-space Fourier/Koszul operator.

COEFF-FOURIER OBSTRUCTION (latest): `COEFF_FOURIER_OBSTRUCTION.md` + `ff_coeff_fourier_probe.py`: translation h->h+c changes fiber Betti rank 14/27 pairs (F3 Q=t4,D2); Euler-trace DFT all 9 frequencies nonzero; naive coefficient-space Fourier/Koszul differential unavailable due varying rank/no sparse support; remaining routes t-adic/multiplicative chars, discriminant sheaf, or new homology pairing.

ROUTES 1-3 ATTEMPTED (latest): `THREE_ROUTES_1_2_3_ATTEMPTS.md`: R1 t-adic exact/bounded-conductor theorem but top conductor dense; R2 discriminant-sheaf probes Stickelberger0 mismatch, actual |S|/q^{D/2} 0-2.24, Deligne bound 10-1e4x, GX1e12-1e19x; R3 added ff_fiber_matching_probe.py: arbitrary pairing leaves |S|, gcd graph often empty/leaves 2-12 extra unmatched. None closes T1/T2/T3b.

ROUTES 1-3 CONTINUED (latest): WITT_BOUNDED_CONDUCTOR complement proves T2 for growing L=d-D+1 with bounded D<=D0 via D-variable Weil/Deligne bound; together bounded L and bounded D axes proved, open bulk L,D~d/2. Route2 same bounded-D via discriminant sheaf. Route3 matching probe updated: monomial-difference graph extra0-2 vs gcd2-12; best fixed monomial shift extra0-8; no canonical involution.

ROUTE1 FURTHER ANALYSIS (latest): `ROUTE1_FURTHER_ANALYSIS.md` shows bounded-L and bounded-D theorems leave central L,D~d/2 loss d^{min(D,L)}q^{min/2}; naive Weil/conductor bounds cannot cover all D+L=d+1. Needed: uniform slice Betti, 4th-moment/large sieve over Witt chars, special discriminant cohomology, or averaged transfer. Conductor probe updated with maxB/scale ratios (p3 L3/4 ~1.7-2.33; p5 L3 2.68-4.0).

ROUTES1-4 FURTHER (latest): `ROUTES_1_4_FURTHER_ATTEMPTS.md`; refactored ff_witt_utils.py and added ff_witt_fourth_probe.py: p3 max/rms 1.22-2.25 kurtosis1.5-3.3, p5 1.12-2.18; finite random-flat evidence. Route1 uniform Betti open/needs new vanishing; Route3 S_d broken/rank1 monodromy no reduction; Route4 averaged transfer reduces to S2/Plancherel no new closure.

L4/BETTI FURTHER (latest): `L4_AND_BETTI_ATTEMPTS.md`: fourth moment exact four-character/residue energy; finite probes Gaussian-like kurtosis1.5-3.3, small tails, no heavy peaks; fourth moment alone cannot give L∞; uniform Betti requires new Morse/Lefschetz/vanishing theorem; full Config_d/braid cohomology not uniformly bounded and coordinate slices non-generic.

MORSE/VANISHING/EULER ATTEMPTS (latest): appended to L4_AND_BETTI_ATTEMPTS §3-5. Key rigorous partial result: U_D smooth affine dim D, L_chi lisse rank1, so Artin vanishing gives H_c^i(U_D,L_chi)=0 for i<D and H^j=0 for j>D; only i=D..2D remain. No Morse poly(d) stratification, no further middle vanishing, no independent alternating-trace cancellation; duality/deck involution do not bound.

STRATIFICATION/WEIGHT/VANISHING ATTEMPTS (latest): `STRATIFICATION_AND_WEIGHT_ATTEMPTS.md`; observation: subexponential Betti B(U_D,L)<=exp(o(d)) suffices for FF (gives q^{d/2+o(d)} saving); multiplicity partitions p(d)=exp(o(d)) natural target, but stratum config cohomology/non-NC monodromy uncontrolled. Poincare duality pairs i,2D-i same sign reciprocal weights q^D/alpha, no automatic trace cancellation; deck involution splits but original trace. Coordinate-slice Morse/Lefschetz blocked; formulate V_subexp/Morse-subexp conjectures.

SUBEXP BETTI INDUCTION (latest): `SUBEXP_BETTI_INDUCTION_ATTEMPT.md`; target p(d)d^C natural from braid/config partition homology; suggested perverse middle-extension induction over root multiplicity strata; obstacles: fixed coordinate slice non-generic, discriminant non-NC monodromy, configuration local-system cohomology, D-uniformity. No proof.

SUBEXP BETTI LOW-D BASE (latest): added ff_discriminant_degree_probe.py verifying deg_c0 Disc=d-1 and deg_(c0,c1)<=2d-2, total2d-2. D=1 Betti<=d (punctured line Kummer), D=2 Betti<=Cd^2 (degree O(d) plane curve complement); induction to growing D remains open.

FULL BRAID SIGN BETTI (latest): ff_braid_sign_betti_probe.py computes Orlik-Solomon sign-isotypic Betti for full UConf_d d=2..5; Hilbert dims correct, all sign Betti ZERO. Full space sign local system acyclic (B3 Fox confirms). Naive partition homology heuristic unsupported; slice cohom is relative/boundary, requiring relative vanishing-cycle induction.

RELATIVE VANISHING-CYCLE TARGET (latest): ff_slice_projection_probe.py checks deg_{c0}Disc=d-1, deg_{ci}Disc=d (i>=1). Formulated VC(d): sum over critical values of projection p_D of Betti of vanishing cycles <= C p(d)d^C; induction would give subexp Betti; naive bound yields d^D. Needs critical-value cancellation via root-multiplicity strata.

VC D2 CRITICAL VALUES (latest): ff_slice_strata_probe.py: critical-value resultant degree in c1 is d(d-2) for d=3,4,5 (3,8,15), polynomial O(d^2); naive VC still costs O(d^2)*fiber Betti; need partition-stratum cancellation over critical values.

D2 CRITICAL PARTITION STRATA (latest): ff_slice_partition_strata_probe.py over Fp p=13..23 classifies D=2 critical points by root-multiplicity partition: d3 (3); d4 (2,2),(3,1),(4); d5 (5),(3,1,1),(2,2,1). All singular partitions (part>=3 or two doubles); <=p(d) types support collapse picture, VC bound still open.

D2 EXACT VANISHING RANK (latest): ff_slice_vanishing_rank_probe.py verifies parameterization deg c1=d-1,c0=d,c1'=d-2; cusps d-2 + nodes C(d-2,2) = C(d-1,2) finite critical points, rank1 each, total exact D=2 vanishing-cycle rank O(d^2); base case for VC.

D3 EXCEPTIONAL VALUES (latest): corrected VC for D>=3: singular locus persists, use finite equisingular exceptional set Exc_D. ff_slice3_special_values_probe.py (p=7,11; d=4,5) finds d4 (4); d5 (4,1),(3,2); all worse partition clusters. D2 exact O(d^2) base; general VC open.

CODIM-D STRATUM COUNT (latest): D=3 counts: (4) d-3, (3,2) (d-3)(d-4), (2,2,2) C(d-3,3), sum C(d-1,3). Pattern D=1,2,3 total C(d-1,D). If persists with nonzero local vanishing ranks, VC(d) is false at D~d/2 since C(d-1,D) exponential >> p(d)d^C; subexp Betti target not disproved but relative VC route blocked.

D4 COUNT CHECK (latest): ff_slice_D4_count_probe.py: d6,D4 codim4 partitions (5,1)=2,(4,2)=2,(3,3)=2/2=1 total5=C(5,4). Equal root symmetry divides counts; C(d-1,D) consistent D=1..4.

TOP SLICE D=d-1 VANISHES (latest): translation M_d=C x U_{d-1}; full sign acyclic => B(U_{d-1})=0, S_{d-1}=0. ff_high_D_vanishing_probe.py verifies S=0 for (q,d)=(3,3),(3,4),(5,3). Rules out naive binomial Betti growth; suggests low/high-D duality; intermediate D open.

DUALITY/TARGET REVISION (latest): finite traces not symmetric D<->d-1-D (d4 q3 -1,0,3,0; q5 1,0,-5,0); reciprocal only birational/boundary c0=0, no slice duality. VC blocked by C(d-1,D); revised primary weaker target TRACE(d): |S_D(Q;k)|<=q^{D/2} p(d)d^C uniformly (trace cancellation, not Betti). Finite probes consistent.

TRACE CANCELLATION MODEL (latest): alternating sign (-1)^{D-j} across codim-j strata reduces C(d-1,D) to alternating partial sum C(d-2,D) (ff_alternating_strata_probe.py). Middle D remains ~2^d/sqrt d exponential; sign alternation across strata insufficient for TRACE(d). Need same-stratum Frobenius phase cancellation or horizontal Leray monodromy; top slice zero shows global cancellation.

HORIZONTAL MONODROMY D2 (latest): ff_burau_monodromy_probe.py: monodromy on H_c^1(U_1,L) is reduced Burau t=-1; common invariants/coinvariants dim1 for m=d-1 even (d odd), 0 for m odd (d even), m=2..8. Horizontal invariant term <=1 for D=2; top-slice vanishing also needs exceptional terms.

EXTERIOR BURAU HIGHER-D MODEL (latest): ff_burau_exterior_probe.py invariants of Lambda^k reduced Burau t=-1 =1 if n-k even (n=d-2) else0; D=k+1 predicts horizontal invariant term <=1. Model conjectural (actual higher Gassner may differ); top-slice vanishing still needs cancellation with exceptional/local terms.

ACTUAL U2 BETTI + PURE GASSNER (latest): ff_actual_R_betti_probe.py h_c2(U2)=C(d-2,2)+1_{d odd}, h_c3=1_{d odd}, d=3..8, Euler=C(d-2,2); exterior model matches even d, misses one odd invariant. ff_gassner_pure_probe.py pure P_m Gassner t=-1 invariants dim1 for V and Lambda2 (m3..6); differs from full B parity; actual U2 matches full braid.

CORRECTED EXTERIOR MODEL (latest): ff_corrected_exterior_probe.py W=Lambda2(V) + inv line if d odd matches actual h_c2(U2) d3..8; W^{B_m} dim1 both parities. Caveat: V is p2 c1 monodromy, actual p3 c2 Gauss-Manin different; next compute p3 monodromy via codim3 strata.

P3 D4 MONODROMY TEST (latest): d4,D3 top slice; p3 fiber h_c2=1, one codim3 exceptional; top-slice vanishing forces scalar lambda!=1 => actual p3 invariants0. p2 Burau corrected model predicted1 => explicit proof p2 and p3 monodromies differ; need direct p3 Picard-Lefschetz.

P3 D5 SPECIAL VALUES (latest): ff_p3_d5_special_values_probe.py gives explicit four exceptional t=c2 values (2 type (4), 2 type (3,2)) for d5 c4=1,c3=2; local Picard-Lefschetz matrices still to construct.

P3 D5 NODE MONODROMY (latest): ff_p3_d5_node_monodromy_probe.py cubic nodes P_t; (3,2) transpositions, (4) sign flips; all det -1; node invariants0. Extra odd line determinant char hypothesis -> total invariants0; hypothesis open.

CORRECTION BURAU INVARIANTS + D6 NODE MONODROMY (latest): fixed invariants vs coinvariants in Burau/exterior probes. True Burau t=-1 invariants 0 for m>=3 (1 only m=2); coinvariants 1 for m even. Correct actual U2 Betti: h_c2=C(d-2,2), h_c3=0 all d>=3 (no extra line; d3 top zero check). Lambda^2 matches exactly; p2 Lambda^2 true invariants1 for d>=4 but actual p3 d4 invariants0. d5 node monodromy invariants0 on full H_c^2 dim3. d6 node sextic Q_t degree6; six transposition branches + three sign flips; rank6 => node/full H_c^2 invariants0. ff_p3_d6_node_monodromy_probe.py passes.

GENERAL SLICE BETTI FORMULA (latest): conditional proof p3 horizontal invariants 0 via node transitivity + sign flip. Inductive formula h_c^D(U_D,L)=C(d-2,D)=C(d-1,D)-C(d-2,D-1), verified D=1,2,3 and boundary top/top-1. Middle D exponential ~2^d/sqrt d => subexponential Betti target FALSE conditionally; TRACE(d) remains only route (needs cancellation factor 2^d/p(d)). D=4 predictions d5=0,d6=1; explicit D4 cluster monodromy next.

STEPS 1-4 (latest): Bertini/incidence proof sketch for node transitivity + sign flip => p3 invariants0 all d; local rank-one reflection lemma + D4 d6 count check (5-4=1); Lean SliceBetti.lean compiled (recurrence/top/near-top); ff_trace_vs_betti_probe ratios order1, no observed 2^d/p(d) cancellation => TRACE(d) also endangered, new mechanism needed.

STEPS 1-5 (latest): ff_trace_scaling_probe.py p2 d<=8,p3 d<=7 shows |S_D|/q^{D/2}<=1.732 O(1) while Betti grows (d8D4 normalized1 vs Betti15); TRACE survives finite scaling. Conjecture: S_D = signed Frobenius fixed-cluster count O(q^{D/2+o(d)}). D4 explicit matrices open; Bertini/reflection remain conditions; fallback Z/twin/AC2/residual documented.

NODE-TRACE TEST + STEPS 1-5 (latest): ff_node_trace_test_probe.py d5 D2: p3/p11 S2=q*#rational nodes but p7 no rational nodes yet S2=18 => naive weight-q rational-node trace FALSE; normalized still O(1). D4 explicit matrices still open; Bertini/reflection/Lean audit kept; TRACE survives finite scaling but needs actual mixed Frobenius weights, not rational nodes; fallback routes listed.

EXTENSION TRACES / WEIGHTED TARGET (latest): ff_trace_extensions_probe.py: p2 S2=0 n<=5; p3 sequence 3,-9,27=3*(-3)^(n-1); p7 18,-72 ratio -4. Normalized trace constant/decaying; mixed/lower weights; supports weighted TRACE, falsifies node-count. D4 explicit matrices still open; weighted cancellation target stated; fallback unchanged.

EXTENSION CHAR POLY / STEPS 1-5 (latest): p3 d5 D2 S=3,-9,27 -> char poly (x-3)(x^2+9), eigenvalues 3,3i,-3i = q*roots unity; p7 n2 ratio -4, n3 still heavy/Sage target; p7n3 timeout noted. D4 matrices still open. Weighted root-of-unity trace target formulated; fallback unchanged.

P7N3 + GENERIC Q (latest): C probe S2(F343)=57, p7 seq 18,-72,57; char poly x^3-18x^2+198x-1639 roots mags 12.6,11.4,11.4 ~1.8q mixed weights, normalized trace decays. Generic Q=t5+t4: p2 all0; p3 5,5,-19 normalized O1/decay. Weighted trace bound still supported; root-unity description too narrow. D4 matrices still open; fallback unchanged.

PRIME SCAN + D3 EXTENSIONS (latest): p5,7 base scan normalized max2.646 O1. D3 p3 extensions S3=-6,72,-702 normalized grows 1.15->5 over n; p7 rank3 truncation roots >q warning: cohom not necessarily degree D/rank3; Betti formula/cohom degrees need recomputation. D4 matrices open; weighted trace model unsettled; fallback unchanged.

LONGER P3 EXTENSIONS (latest): sparse Q=t5 S2=3,-9,27,-81,243 geometric; generic Q=t5+t4 S2=5,5,-19,-115,725 not order2 => cohom rank/degree unresolved; need n6 C/Sage or full perverse stalk calc. D4 matrices open; weighted trace model unsettled; fallback unchanged.

P3N6 RESOLUTION (latest): generic Q=t5+t4 sequence 5,5,-19,-115,725,-1387 satisfies order3 recurrence char (λ+3)(λ²+2λ+9), all roots magnitude3=q => total Betti3, h_c2=3,h_c3=0; generic slice formula restored. Sparse Q=t5 degenerate caused earlier warnings; generic pure weight q supports phase-cancellation TRACE. D4 matrices still open.

GENERIC D3 RESOLUTION (latest): Q=t6+t5 p3 seq -6,-36,27,648; char x4+6x3+36x2+135x+324, roots mags 3.81,4.72<5.196, order4=C(4,3); generic Betti formula confirmed at D3,d6. Sparse t6 degenerate; p5 bad (divides d), p7 Q=t5+t4 likely bad Q. D4 matrices still open; TRACE supported.

GOOD-PRIME CHECKS (latest): p5 d6 D3 sparse 5,-25,125 degenerate; random high 0,-50,0 non-geometric (n3 C); p7 d5 D2 random Q 9,45,57 char x3-9x2+18x+62 roots 1.71,6.02,6.02<7 -> good-prime bounded weights. D4 matrices still open; weighted trace supported.

P5 N4 GOOD-PRIME COMPLETION (latest): random high d6 D3 p5 S3=0,-50,0,-1250; char x4+25x2+625, all roots |x|=5=q, order4=C(4,3); Betti rank4 confirmed at good prime. p7 random D2 char roots<7. D4 matrices still open; weighted trace supported.

STEPS 1-5 D4/D7 (latest): abstract S5 standard reflection model D4 d6 rank4 invariants0; p2 d7 D4 traces 0,0,192,0 normalized O1; good-prime spectral pattern collected (all eigen <=q^{D/2}); TRACE viable, geometric D4 matrices/n5 remain open; fallback unchanged.

D4 D7 P2 N5-N6 (latest): sequence 0,0,192,0,0,-12288 normalized +3/-3; rank5 Newton fit inconsistent (predicts +12288 at n6) => D4 cohom rank/degree or Betti formula needs revision; normalized trace still O1. D4 geometric matrices still open; fallback unchanged.

D4 D6/D7 GOOD PRIMES (latest): d6 D4 p5 S4=25,625=25^n pure rank1 weight q^2 confirms Betti at d6; d7 D4 p3 n1..4 all 0; p2 0,0,192,0,0,-12288 still rank5 inconsistent; sparse/root-unity pattern suggests richer spectrum. Geometric D4 matrices still open; fallback unchanged.

D4 D7 N7 RESOLUTION (latest): p2 sequence 0,0,192,0,0,-12288,0 satisfies S_n=-64 S_{n-3}; eigenvalues λ^3=-64 magnitude4=q²; multiplicity sum=3 => rank3 not C(5,4)=5. Betti formula C(d-2,D) FALSIFIED at D4,d7. p5 traces -25,625; p3 zeros. Normalized traces still O1; need revised cohom-degree/Betti formula; D4 matrices open.

STEPS 1-5 (latest): D3,d7 p2 traces 2,-4,-40,48,352; D4,d8 p3 traces 9,117 normalized O1. Betti formula C(d-2,D) nonuniform; D4 ranks 0,1,3 fit C(d-4,2) on 3 pts; need more terms. Lean SliceBetti marked conditional/obsolete for actual Betti. Normalized traces still O1; fallback unchanged.

D3 D7 N6-N7 (latest): p2 seq 2,-4,-40,48,352,704,-1664; no order1-3 recurrence, order>=4; D4 d8 still 9,117; Betti formula unresolved; normalized traces O1; D4 matrices open; fallback unchanged.

D3 D7 N8-N9 RESOLUTION (latest): sequence through n9 satisfies order4 recurrence char (x-2)(x+2)(x^2-2x+8), weights all1 => rank4 not C(5,3)=10. Old Betti formula fails at D3,d7 too; no simple formula. Eigen magnitudes <=q^{3/2}, normalized traces O1. D4 d8/d4 matrices open.

D3/D4 D8 TRACES (latest): D3 d8 p3 -6,-6,135,1494,-7236 (order>=3); D4 d8 p3 9,117,-243,19521 (order unresolved); normalized O1. Rank table no simple formula; D4 matrices open; fallback unchanged.

HISTORICAL ROUTES 1-4 (latest): Fourier/stationary phase critical strata exponential; averaged large sieve plausible but no new input; Newton slopes mixed for p3, uniform p5/p7 no split; Katz reflection decomposes but no Frobenius phases. None gives uniform weighted trace bound.

ATTEMPTS (a)/(b) (latest): averaged S2/q^n O(1) in lemma_bc tests max .82, diagonal dominates; target averaged S2<=q^{n+o} still needs large-sieve/Kuznetsov. Newton slopes mixed p3 but uniform p5/p7 -> no p-adic splitting. No FF improvement yet.

FF ALTERNATIVE IDEAS (latest): new note FF_BOUNDARY_ALTERNATIVE_IDEAS.md records six ideas tried (FF BV/averaged S2, Fourier monic, Vaughan coprime, L-moment, local complex/affine fibration, threshold/twin). None closes Lemma BC; averaged S2/Off remains most promising but reduces to prime-pair growing modulus.

TWIN PARAMETER OPTIMIZATION (latest): optimized theta'=0.476635, theta=0.523366, c'=1e-7 yields Tc=211529.7, Tb=211255.5; twin threshold improved from 212000p^2 to 211540p^2. Paper tex/PDF still quote 212000 and need sync; script twin_param_check updated.

LEAN TWIN THRESHOLD (latest): lean/Goldbach/TwinThreshold.lean compiled; proves rational parameter constraints, M<=84.6, (2 e M)^2<211540 and Bagshaw factor<211540 using e<2.71828; analytic Cor6.1/Prop h-twin inputs remain conditions. Audit updated.

PAPER/ENFORCER SYNC + TWIN LIMIT (latest): papers/PDFs updated 212000->211540 with new params c'=1e-6; all enforcers + all Lean files pass. Prop7.1 parameter optimum ~211530; further twin improvement requires removing SS22 Thm4.5 eps<1/alpha0 constraint. Goldbach residual 4515 unchanged.

GCD-SAVING ATTACK (latest): ff_gcd_saving_probe.py at n190 worst ratios requires gcd degree>=55.1; random F3 gcd degrees avg3.05 max14 min0 => no uniform 0.29n gcd saving; residual4515 not removable by pointwise common-factor degree bookkeeping.

AVERAGED S2 CHARACTER ROUTE (latest): new note AVERAGED_S2_CHARACTER_ATTEMPT.md derives exact Dirichlet-character expansion; T_F(k) char sum; diagonal controlled by TChar |C_k(chi)|<=q^{n/2+o}; cross needs Kuznetsov/large-sieve cancellation. Twisted Lambda x mu correlation not covered by SS22; no proof. Clean two-part target.

TCHAR PROBE (latest): ff_tchar_probe.py p3 n3-5, p5 n3-4: max|C_k(chi)|/q^{n/2}<=1.316 O1; |T_F|/q^{(n-e)/2}<=0.4; diag/cross split shows strong cross cancellation (e.g. diag32.4 cross-31.4). Supports TChar+cross; proof still open; twin slicing/fallback next.

TCHAR EXTENDED + ATTEMPTS (latest): p3 n6/7,e3 max ratios2.455/2.532; p5 n5,e2 1.645; still moderate, cross large negative. Twisted Vaughan leads same twisted bilinear obstruction; cross needs Kuznetsov; twin y=x+h still m1=e; pivot options listed. No proof.

TCHAR N8-N9 + STEPS (latest): p3 n8/9 e3 max ratios2.020/3.136, |T_F|0.513/1.593; still polynomial/moderate. Twisted L/Rankin-Selberg lacks FF shifted-convolution input; cross target exact, needs Kuznetsov with fixed phase; pivot options listed. No proof.

ALL-K CROSS PROBE (latest): ff_cross_allk_probe.py p3 n4-6 S2/qn O1 max1.016; cross mostly negative/comparable; supports decomposition but no proof. Twisted bilinear stuck at character twist; decision: FF averaged S2 on hold, pivot Z-side Twin Type II/AC2.

Z-SIDE PROBES (latest): qy_r_cauchy signed/abs .026-.072, T3W²/(R Qr)<=.146; matrix M PSD rank1 dominant => naive operator norm insufficient. Minor arc Kloosterman gap remains; AC2 C2strong still open. No theorem improved.

QY RANK1 MODE (latest): qy_rank1_mode_probe N5000 K40; top2 modes carry 99.78% Qr; top eigenvector not proportional c_a (cos.391) or ones, supported on a=77,91,119; dominant arithmetic subset mode, not smooth. Need larger N/K rank scaling.

QY RANK SCALING (latest): qy_rank_scaling_probe N10k/20k K40..320; top mode fraction .85-.96 of Qr, support consistently a=77,91,119 (7*11,7*13,7*17); not finite artifact. Need main-term/subspace subtraction and residual test.

QY SUBSPACE SPLIT (latest): fixed S={77,91,119,1001,1309,1547,17017} carries ~97-99% Qr and T3W_main≈T3W; residual Qr only .2-2.5% total, rem T3W small; residual eigen frac .60-.78 of small block. Next analytic Type I main + residual.

QY RESIDUAL SIGNED/ABS + TYPE I (latest): residual signed/abs .029-.100 (strong), residual top2 modes .82-.93 of small block; Qr_rem .2-2.5% total. Type I expansion gives congruences modulo lcm(d,k) with shift h; no new bound. Subspace decomposition solid, analytic main/residual still open.

QY MAIN ENTRY PROBE (latest): a=77,91,119 (7*11,7*13,7*17) each ~1/3 T3W and same sign; smaller 1001,1309,1547 opposite sign ~2% each; no main cancellation; T3W_main/N slowly decreases; shifted congruences modulus lcm(d,k) up to NK -> Kloosterman gap.

QY LARGE-N SCALING (latest): N40k/80k; T3W/N and main/N decrease strongly for fixed K (K160 -3.3 -> -0.059), residual signed/abs tiny; residual ranks frac1~.46-.61 frac2~.68-.75. Finite trend supports possible smoothed o(N) cancellation; no proof.

QY N=160K CHECK (latest): main/N not decaying monotonically: +1.08,+1.47,-0.85,-2.69 for K80/160/320/640; earlier decrease was boundary fluctuation. True W smoothing needed. Residual s/a <5e-5 still.

QY W-EQUIVALENCE (latest): lww_qy_weight_probe confirms qy probes already use exact W(N)=Σ c_a for bands; N160k K-oscillation is sharp K cutoff/finite band artifact, not missing W. Next test smoothed/dyadic K cutoff.

QY SMOOTH K (latest): tent cutoff N40k/80k/160k; main/N still K-dependent and sign-oscillates at N160k (+0.5,+1.6,+0.16 for K80/160/320); residual s/a<5e-5. Not solely sharp cutoff; fixed finite bands/truncation issue. Pivot to minor-arc/AC2 unless full-band model.

GROWING-Q MU + AC2 (latest): FFT probe Y20k primes q<=997 max/sqrtY=2.639 at q881, RMS<=0.891, max/sqrt(qY) decreases -> square-root-like finite. AC2 existing scan worst max/avg 8.95 at logx0, logx>=12 ratio1.2-1.8; boundary obstruction unchanged. No proof.

FAREY MU MOMENT (latest): FFT probe Y20k Q<=400 A/(Q²Y)=0.182-.186 matches diagonal 18/pi^4=0.1848; offdiag tiny. Formulated BDHT/Farey large-sieve target Err<<Q²Y/log^A uniformly Q<=Y^theta'; no proof.

FAREY ERROR PROBE (latest): A-D Err/D within few% (sign varies) for Y10k-40k Q<=Y^.48; large sieve only O(Q²Y) constant; Ramanujan expansion reduces to μ(n)μ(n+h) weighted sums (Chowla/parity). No log-saving proof; pivot away unless new idea.

AVG CHOWLA / RAMANUJAN WEIGHTS (latest): w_Q max~2.6Q rms~.5Q mean~.35Q; averaged absolute Chowla gives Q Y^2/L^C vs target Q^2Y/L^A short by Y/Q~Y^.52; need weighted/second-moment (four-point) Chowla. Route blocked; pivot away.

Z DIAGNOSTIC CONSOLIDATION (latest): summary note Z_DIAGNOSTIC_CONSOLIDATION.md covers QY subspace split/scaling, Farey moment/error/Chowla weight mismatch, AC2, growing-q. Fresh active target chosen: AC2/C2strong dyadic maximal estimate; finite tuning otherwise paused.

AC2 MULTISCALE WINDOW PROBE (latest): q11 T<=30; Fejer max/(phi T) reduced ~3-4x (0.44 vs1.31 sharp), Gauss ~0.7-0.88; max/avg 1.5-2.9; cumulative max dominated by T'=T. Supports windowed C2strong but proof/maximal large sieve still missing.

AC2 HISTORICAL TOOLS (latest): MV/Gallagher needs zero gap delta control/max constant; Guth-Maynard needs Dirichlet polynomial form; zero-gap probe q5/7/11 min gaps ~0.84-1.26 near 2pi/log(qT) numerically but no unconditional proof; max_a cannot be replaced by average. No proof.

AC2 TECHNIQUES MIXED (latest): BV/EH max_a lacks bilinear structure; Montgomery kernel noncompact support; Katz-Sarnak family only; MV+zero-gap bound scales T^3 log² huge. All leave same gap; finite AC2 paused.

AC2 RATIO-CHAR DECOMPOSITION (latest): F_a=Σ_s χ_s(a)A_s; A0=avg, variation nonprincipal; finite max/avg1.2-1.8, sqrtphi||A||2 bound 2-3x loose. A_s is family average over characters i between χ_i and χ_iχ_s; target bound A_s via orthogonality/family L-functions; no proof yet.

AC2 RATIO PROFILE (latest): A0~phi*T; nonprincipal |A_s|~O(T log^C) finite (max60 at q11 T30). If |A_s|<<T log^C, Parseval gives max_a<=phi T log^C -> C2strong! Target: uniform ratio-family coefficient bound; explicit formula gives twisted congruence prime-pair sum.

AC2 RATIO T-SCALING (latest): max nonprincipal |A_s|/T O1 (q11 up to2.36), /(T log(qT))<=0.44; supports O(T log^C). Explicit formula reduces A_s to complete-family averaged short-window prime-pair in AP congruence mn=1 mod q; parity-sensitive, no proof.

AC2 L2/K FROBENIUS TARGET (latest): ||A_non||2/(sqrtφ T logqT)<=.31; ||K||F2/(T²log²qT)<=.42. Bound ||K||F2<<T²log^C implies max_a<=√φ||A||2<=φTlog^{C/2} -> C2strong! Sufficient target clean; zero-pair energy proof still missing. Pause finite AC2.

AC2 OFFDIAG K TARGET (latest): corrected target ||K_off||F²<<T²log^C; off2/(T²log²) .011/.040/.162 q5/q7/q11 T30; avoids diagonal phi T². Fourth-moment expansion over i!=j via character orthogonality; no proof.

AC2 OFFDIAG EXPLICIT EXPANSION (latest): derived exact integral formula K_ij via F_i; ||Koff||F² = total 4th moment - same-char diagonal; explicit formula + orthogonality selects four-prime congruence correlation. No proof; target exact.

AC2 RESIDUE FOURTH MOMENT (latest): exact expansion via P_r: total phi²|Σ_r P_r(s)conj P_r(t)|² minus same-char phi Σ_{mr=ns} four-prime; no max_a. No bound yet; next insert a_n(t) and averaged BDHT/moment.

AC2 EXPLICIT COEFFS/BOUNDS (latest): a_n(t) gaussian prime-power near log n≈t; offdiag 4th moment = phi²|Σ_r P_r(s)conj P_r(t)|² - phi Σ_{mr=ns} four-prime. Approaches: family L^4, BDHT/large sieve, divisor/Type I all fail on product-congruence four-prime parity term. No proof.

AC2 Q-AVERAGE OFFDIAG (latest): q5..13 T30 offdiag ratios<=.162; cumulative<=.084. Uniform ||Koff||<=Tlog^C implies sum_q max_a <=Q²Tlog^C target (sum phi~Q²). Averaged BDHT product congruence parity still open. Clean final target; pause/pivot if no new estimate.

LEAN AC2 RATIO BOUND (latest): AC2RatioBound.lean compiled; proves finite complex Cauchy and normSq(F_non)<=N² Σ_{s≠0}Σ_i normSq(K i cycShift s i), formalizing max_a<=phi*||Koff|| deterministic part. Audit updated.

AC2 THREE CLOSING ROUTES (latest): (1) subtracted family fourth moment loses T/phi; (2) dispersion lacks bilinear variable; (3) unit-interval zero count gives offdiag <=phi²T²log⁴, missing by phi². All fail; AC2 target paused/open.

AC2 HISTORICAL 3 METHODS (latest): spectral 4th moment gives total not subtracted short-window; dispersion lacks bilinear variable; Montgomery compact-support needs K~A log x, error depends K no uniform form-factor. No proof; all three quantitative failures.

AC2 INTERNAL METHODS (latest): 7 ideas tried: q-average, principal/real split (K00~5 tiny; real partial, complex dominates), conductor (prime q all primitive), conjugation, prime-power short window, q/T regimes (unit count loses phi²), moments over q. All leave same parity four-prime moment; AC2 paused.

AC2 KUZNETSOV/RTF ATTEMPT (latest): product congruence expanded to e(hmr/q) bilinear product-phase sums, not Kloosterman a+a^-1; would need reciprocity/Weil transform; relative trace formula requires level-aspect spectral bound with short window, unavailable. No proof.

AC2 HISTORICAL PRODUCT METHODS (latest): product phase inner Λ linear bound loses after m-sum; spectral 4th no Kloosterman kernel; torus RTF needs nonstandard test function; level-aspect loses q^θ; Weil/Katz-Laumon finite field breaks on integer Λ weights. No proof.

AC2 SELBERG SIEVE ATTEMPT (latest): upper-bound sieve not excluded by parity (upper bound), but absolute-value positive quadruple count loses oscillation; needs 4-prime short-window level q<=x^{1-eps} unavailable; GPY/Chen parity-breaking weights don't give subtracted 4th moment. No proof.

AC2 LARGE-SIEVE EXPLICIT COEFFS (latest): a_n L2~Tlogx; additive large sieve sum_r|P_r|²<=(x/(qT)+1)Tlogx; total fourth term phi² product loses phi²; small q crude absorbable, middle q fails; need subtracted large-sieve fourth moment. No proof.

AC2 SEVEN UPPER METHODS (latest): BDHT fixed q mismatch/phi²; CI/Young no AFE short window; Motohashi/DI no Kloosterman inverse; shifted conv no spectral kernel; Selberg positive count loses oscillation; frame bound (trK)²~phi²T²; function-field geometric works but no transfer. All fail; AC2 open.

AC2 EIGHT HISTORICAL FAMILIES (latest): circle method bilinear phase no decoupling; d4 shifted conv open; BFI no Kloosterman inverse; sieve loses oscillation; averaged Chowla short Y/Q; spectral no AFE/Kloosterman and level loss; function-field geometric works but no transfer; random matrix heuristic. No proof.

AC2 COHOMOLOGY CORRESPONDENCE (latest): applied C_{Z,q} twisted exterior/tensor-square; captures finite Fourier/ratio chars and fixed-q Frobenius/Euler factors, but lacks zero spectral complex, divided powers for Lambda prime powers, Hodge/Weil bound, and growing-q compression. No AC2 estimate.

AC2 COHOMOLOGY EXTENSIONS (latest): constructed divided-power sector (all prime powers/Lambda formally, infinite rank), formal spectral zero complex (kernel bookkeeping, zero repulsion open), growing-q compression dimension sum phi²~Q³ no small model. None yields bound; AC2 gap unchanged.

KAKEYA/DECOUPLING AC2 ATTEMPT (latest): product phase flat bilinear mixed Hessian constant; van der Corput/Weil exhausts geometry; prime weights/parity/zero repulsion untouched; no curved reduction found. Hong Wang tools not applicable without new reduction.

AC2 MOBIUS INCIDENCE ATTEMPT (latest): C_AC2 = direct sum over mr=ns tuples of tensor interval complexes; Euler char encodes four-Lambda congruence; Betti ~X^4/q huge, no cross-fiber differential, no Frobenius purity/Weil; fixed-q twist only bookkeeping. Does not prove Koff bound.

AC2 CROSS-FIBER DIFF ATTEMPT (latest): scaling m,n by same p preserves congruence and squares zero, but degree +2, Euler chi~X^4/q prevents acyclic compression; truncation boundary; divided powers break nilpotence; same-side transfers degree0/zero homology. No small model.

AC2 KOSZUL OPERATIONS (latest): Koszul d(e_p)=1-chi(p)x_p fixes degree1 and prime powers but infinite rank/trunc boundary; Z2 regrade fixes +2 partially; relative complex boundary = analytic Λ correlation; weighted Euler trace = target; no elimination of Euler/truncation/analytic obstructions.

FINITE FROBENIUS WEIGHT MODEL ATTEMPT (latest): truncated zero matrix finite but transcendental/no weight; C_Zq finite chars infinite exterior/no zero eigenvalues; Dwork p-adic not complex zeros/uniform dim; function-field geometric no transfer; U(N) heuristic. No genuine finite Frobenius-weight model; would need new Langlands/cohomology over Z.

LANGLANDS COUNTERPART AC2 (latest): identified GL2 principal series Ind(chi_i,chi_j), Rankin-Selberg four GL1 factor; counterpart = Kuznetsov/relative trace formula GL2, Kloosterman/torus geometric side; zeros analytic not finite Frobenius; over Q no finite Frobenius-weight cohomology; would need new Langlands/geometric realization.

LANGLANDS FOUR METHODS (latest): RS gives four-GL1 factorization/diagonal but no short-window bound; Kuznetsov lacks Kloosterman kernel/no level aspect; torus RTF test function mismatch/two pairs; Katz-Sarnak random matrix predictions only. All fail; AC2 open.

MAZUR THEORY AC2 ATTEMPT (latest): Eisenstein ideal/Mazur-Tate organizes diagonal/constant-term/mod-p congruences and Hecke Frobenius; no archimedean zeros/pair correlation, composite growing level uniform bounds, or zero-pair Frobenius weights. Does not close AC2.

CSY METHODS AC2 (latest): Soundararajan/Young/Conrey-Iwaniec-Soundararajan fourth/sixth moment templates rely on AFE shortening/central values; zero-pair kernel lacks AFE, variable height, four-prime congruence/level aspect; no proof.

AC2 DECOMPOSITION ATTEMPT (latest): Fourier dyadic kernel -> compact support bands + tail e^-2K requires K~logT no uniform Montgomery; log-window dyadic pieces no AFE; gcd/principal/real split leaves primitive 4-prime core; q,T regimes leave middle; decomposition isolates same missing core.

MATH PHYSICS IMITATION AC2 (latest): trace-determinant identity bookkeeping no Selberg; replica needs ensemble none; encounter graph leaves primitive four-prime core/no small parameter; random Euler/GMC heuristic only; finite abelian Fourier no nonabelian Selberg. No proof.

NONABELIAN TOEPLITZ ATTEMPT (latest): Heisenberg H3 nonabelian Plancherel verified; candidates Heisenberg/Weil/GL2(Fq); nonabelian Selberg needs Haar/ensemble/product potential absent from Lambda weights; local reps no zero-pair/level bound. No AC2 proof.

NONABELIAN HAAR ENSEMBLE ATTEMPT (latest): uniform Dirichlet-char Haar gives total/diagonal not variance K_off; Heisenberg/SL2/GL2(Fq) Haar Toeplitz gives representation constants not Lambda/zero kernel; U(N) Haar Toeplitz is heuristic; no product-form potential matches arithmetic correlations/variance. No proof.

NONABELIAN HOMOLOGY ENSEMBLE (latest): finite-group Q cohomology degree0 only; modular/Hochschild torsion congruences; equivariant orbit decomposition; Deligne-Lusztig genuine weights only finite field local GL2(Fq); automorphic/Shimura cohomology no zeros/short window. No K_off bound.

COHOMOLOGY FIVE TOOLS TRIED (latest): Q finite group H^>0=0; Fp H1 Heisenberg dim2 residue labels; equivariant orbits gcd/divisors; Deligne-Lusztig local GL2(Fq) weights only; Shimura no zeros/short window. All no K_off bound.

MATROID THEORY AC2 (latest): discrete log linearizes mr=ns to rank1 congruence matroid; incidence Boolean/divisor Betti huge; finite-field Orlik-Solomon gives trivial Frobenius weights, no Λ/zero kernel; KL/Chow/Bergman organize strata only. No AC2 bound.

RMT NORMALIZATION (latest): CUE surrogate q11 T30 gives normalized K_off ~0.12 (range .077-.205 for lx10; .091-.156 lx100) matching actual .162/.099 and scale T²log². Problems: independent spectra vs character relations; small-q pre-asymptotic; ensemble avg vs uniform; L-zero repulsion unproved; Lambda/parity absent; no determinantal kernel.

RMT HYBRIDS AC2 (latest): with random multiplicative, CFKRS factors, BDHT/BV, Montgomery, Chowla/sieve, Toeplitz/GMC; normalize/explain finite q growth but all heuristic/no deterministic uniform bound. Blockers unchanged.

TYPE III WEAPONS AC2 (latest): primitive core symmetric Type III bilinear sum; Vaughan/BV/BFI need smooth/Kloosterman/missing side; Green-Tao additive linear primes not multiplicative congruence; GPY averaged only; decoupling flat bilinear; no weapon; function-field only.

IMITATE FF GEOMETRIC TYPE III (latest): congruence over F_q is quadric and Weil applies unweighted; prime weight W_q(a) arbitrary function on F_q, interpolation degree/heaf rank ~q -> Weil bound q^{3/2} useless; composite ring; no low-conductor Frobenius sheaf; Katz-Laumon preserves rank. No bound.

Z COHOMOLOGY LOW-CONDUCTOR CHECK (latest): C_Zq char dim phi(q)~q; exterior/divided powers infinite; local complex mu not Lambda/coprime bulk; spectral zero dim~phi*Tlog; no low-conductor trace for W_q; rank at least ~q; no function-field imitation.

PURITY TWIST ATTEMPT (latest): Tate/Kummer/Dwork twists shift weights only; C_Zq already pure weight0 chars; spectral complex unit eigenvalues under GRH but infinite/no trace; divided powers p-adic/nonuniform; rank/conductor/trace obstructions unchanged. No twist gives Weil bound.

MODIFY Z COHOMOLOGY PURITY (latest): log p not finite Frobenius trace; needs s-D-module/Gauss-Manin derivative; truncation rank grows/boundary; Spec Z no global Frobenius; finite-field weight W_q rank~q; artificial finite unitary model no arithmetic trace. No modification yields purity/Weil bound.

AC2 RH/TENSOR ASSESSMENT (latest): GRH theorem puts zeros on line but not spacing/pair correlation; Montgometry compact support/Lorentzian noncompact; tensor geometry H/P/J handles first-order off-line excess not second-order Hermitian on-line zero-pair, lacks uniform moduli/max_a/two-point functional. AC2 remains distinct open problem.

LEVENT GRH ABSORPTION AC2 (latest): absorb GRH on-line zeros, CM theta D local valuation/weight, single-character Stepanov square-root bounds, single-variable theta-lift multiplicity; lacks averaged moduli/max_a, two-insertion Rankin-Selberg, signed Hermitian cancellation, mu parity, zero-pair repulsion. Extending theta-lift to two-insertion RTF open.

TWO-INSERTION THETA RS AC2 (latest): formal Hermitian period of two CM theta lifts/doubling gives signed integrand and product L; but two-variable Stepanov/determinant sign cancellation, family-uniform level aspect/max_a, integer mu/Lambda parity identity, zero-pair explicit formula/repulsion all missing. No proof.

TWO-INSERTION DOUBLING ATTEMPT (latest): classical theta/Heisenberg Hermitian period gives additive orthogonality, not multiplicative mr=ns; character insertion returns abelian Fourier core; Siegel theta counts rep numbers not Lambda/mu parity; no two-var Stepanov/conductor/zero-pair. No proof.

LOGARITHM LINEARIZATION AC2 (latest): discrete log makes mr=ns additive mod q-1 but loses integer prime size/Lambda/parity/zero window; analytic log/d log L gives additive prime powers/Lambda as D-module in s but infinite/no finite Frobenius and zeros analytic pair correlation still open. No proof.

AC2 UNIFORM PROBE (latest): implemented scripts/ac2_uniform_probe.py; ran q<=12 all chars, T<=100, logx=10/100. max/(phiT)<=1.521, offdiag/(T^2log^2)<=0.028, sum_max/(Q^2T)~0.372. Finite diagnostic only; no proof.

AC2 PRIMITIVE CACHE (latest): scripts/ac2_primitive_probe.py; ran q<=20,T<=100 (80 primitive chars) and q<=11,T<=200 (26 primitive). Sharp T100 sum_max/(Q^2T)~0.41-0.43; offdiag q19 .633->.091; q11 T100->200 .0247->.0117; Fejer/Gauss reduce boundary excursions but T25 max/avg ~1.8-2.2. Finite diagnostic only.

AC2 QGROWTH CUE BASELINE (latest): q=19,23,29,31 T=100 actual sharp offdiag .091->.204 (logx10), .145->.267 (logx100), tracking Poisson/CUE random baselines (.13-.28); implies uniform ||Koff||^2 target requires genuine cross-character cancellation beyond GRH/generic pair correlation. No proof.

AC2 MOMENTS Q43 LOGX (latest): cached zero probe q=29,31,37,41,43 T=100 dense logx; actual max/(phiT) 1.64-1.88 (below CUE/Poisson 2.0-2.34), F2/(phiT)^2~1.22-1.27, F4~1.65-1.82, Gaussian-like max/RMS 1.4-1.7; direct max stable, Koff norm target demoted as too strong. Finite diagnostic only.

AC2 MOMENT DISTRIBUTION (latest): moment_analysis.py on cached q=29..43 T=100; maxdev/RMS~2.3, avg maxdev/GaussExt~0.90, kurtosis~2.75; Gaussian-extreme picture, simple fourth-moment envelope loses phi^{1/4}; need high-moment/exponential tail or arithmetic cancellation. Finite diagnostic only.

AC2 A-NORM TARGET (latest): promoted E_q=mean_a|F-A0|^2=sum|A_s|^2 <= phi T^2 log^C as primary target; q47,53 T100 max/(phiT)<=2.277, E_norm<=3.40; T scaling decreases 5.3-5.7->1.5-2.0; Lean theorem ac2_deviation_normSq_le_sum compiled. No proof.

AC2 E_q DECOMPOSITION (latest): cached q=29..53 T=25..100 E_q=D_q+C_q; at T=100 avg D_norm .77, C_norm .70-1.25, C/D .9-1.6; both sides must be controlled, D alone insufficient. Finite diagnostic only.

AC2 SHIFT PROFILE (latest): D_s uniform across s, D_norm~1.8 phi/T, E_norm~3.9 phi/T at T=100; E second-moment Cauchy target needs T>>phi/log^C, so direct Gaussian-extreme max / high-moment target likely needed for uniform q. Finite diagnostic only.

AC2 MOMENT TAIL (latest): high moments up to r=6; logx25 heavy-tailed outliers (q53 m4=8.41,m12=1e6,maxdev/RMS=4.4) invalidate simple Gaussian-tail assumption; moment bound B_r saturates actual max but fixed-r has phi^{1/(2r)} loss. Finite diagnostic only.

AC2 OUTLIER PROBE (latest): worst residue decomposes collectively: top5 character pairs <10% D, many ratio shifts align in phase, |gamma-delta|<=2 carries most D; no sparse outlier; A0=sum Kii correction recorded. Finite diagnostic only.

AC2 PHASE ENVELOPE (latest): dense logx q43,47,53 T100; logx5 coherent regime max~2.57, logx>=10 max<=2.28, maxdev/L1<=0.79, no fixed outlier residue; spikes at specific logx; L1 target possible but hard. Finite diagnostic only.

AC2 L1 TARGET (latest): deterministic maxdev<=L1=sum|A_s| Lean-verified (ac2_ratio_l1_bound); cached L1_norm decreases 2.1->1.06-1.25 with T=25->100, maxdev/L1<=0.79; l1 target sufficient but loses phase cancellation. Finite diagnostic only.

AC2 DFT STRUCTURE (latest): F_a-A0 is DFT of A_s at discrete log t_a (prime q); Hermitian symmetry exact, L1/L2 random-like, logx25 partial phase coherence/autocorr correlates with outlier; logx100 near random. Need DFT max/autocorr/additive-energy bound. Finite diagnostic only.

AC2 AUTOCORR TARGET (latest): exact DFT identity gives maxdev<=sqrt(sum_h|R_h|); finite q=29..53 T=25..100 bound tight (maxdev/bound~0.9-1.0), sum|R_h|/(phi^2T^2)<=1.29; new sufficient target sum|R_h|<<phi^2T^2log^C. Finite diagnostic only.

AC2 AUTOCORR DECOMP (latest): sum|R_h| dominated by cross character pairs 78-93%, spread across lags (<=10 gives 33-64%); no row/local-lag reduction. Finite diagnostic only.

AC2 AVG AUTOCORR (latest): Cauchy over q gives target sum_{q<=Q} S_q << Q^3 T^2 log^C; cached q=29..53 T<=100 S_avg_norm .29-1.37 and aggregate bound tight vs actual. Finite diagnostic only.

AC2 AVG AUTOCORR LEAN (latest): added Lean theorem ac2_summed_maxdev_bound ((sum m)^2 <= N sum S if m^2<=S), compiling; arithmetic S_q bound remains external.

AC2 AVG AUTOCORR T-SCALING (latest): T*S_avg_norm roughly constant ~29-33 actual, ~16-18 CUE (logx100); S_q~c phi^2 T, so averaged target Q^3 T^2 has extra T margin; stronger Q^3 T target plausible; analytic proof still open.

AC2 SHIFT MAX TARGET (latest): pointwise |A_s|<<Tlog^C would give L1/triangle AC2; cached q=29..53 max |A_s|/(Tlog)<=1.04, avg .28-.60 decreasing T. Still needs cancellation across i in A_s (Cauchy loses sqrt phi). Finite diagnostic only.

AC2 SHIFT GAUSSIAN (latest): max_s |A_s|/sqrt(D_s) tracks sqrt(2log phi) (ratio .78-1.22), avg |A|²/D 1.5-3; pointwise shift target splits into D_s<=T²polylog + maximal incoherence max A_s²/D_s<=log(qT). Finite diagnostic only.

AC2 SHORT HEIGHT (latest): T=5..100 q=29..53; E_norm grows ~phi/T, D_s/T² up to18 (rules out D_s target if q>>T), S_norm stays ~1-3.6, max |A_s|/(Tlog)<=1.74; direct pointwise/A_s and averaged S routes more viable. Finite diagnostic only.

AC2 SHIFT WINDOW (latest): sharp/Fejer/Gauss A_s pointwise scan q=43,47,53 T=100 dense logx; sharp max |A_s|/(Tlog)<=0.781, smoothing reduces scale 2-3x but same structure. Finite diagnostic only.

AC2 GRAM PSD (latest): K Hermitian PSD via positive Lorentzian kernel, eff rank ~55-60%, trace/(phiT)~1.1; positivity alone insufficient (loses phi). Finite diagnostic only.

AC2 FOURIER FACTOR (latest): Kij=int e^{-2|xi|} A_i(xi) conj A_j(xi), A_i single-character zero sum; quadrature matches direct K, |xi|<=1-2 captures maxdev/E. Weight no 2pi. Finite diagnostic only.

AC2 FOURIER AUTOCORR (latest): fixed-xi C_s/E .51-.63, C/(sqrt phi E) .07-.10; weighted abs integral vs A_s loss factor2-3; need xi oscillation/large sieve. Finite diagnostic only.

AC2 FOURIER IBP (latest): signed/abs xi-cancellation factor .28-.40, but derivative/abs ~60-85 (T scale); naive IBP loses T and fails. Need arithmetic character cancellation. Finite diagnostic only.

AC2 SUFFICIENT TARGET LIMITS (latest): random scaling shows E/Eq~phi/T, S_norm~sqrt(phi)/T, A_s~sqrt(phi T), D_s~phi T: all l1/l2/A_s/S targets fail asymptotically for q>>>T^2; direct max Gaussian-extreme prediction sqrt(log phi/T)<<1 fits data ~3-8 constant. Need direct maximal/TypeIII, not sufficient intermediate targets.

AC2 SHORT HEIGHT GAUSSIAN (latest): direct max Gaussian ratio maxdev/(sqrt(2log phi)RMS) avg .9-1.3 max<=2.0 down to T=5; direct max remains plausible while l1/l2 intermediate targets fail q>>T². Finite diagnostic only.

AC2 RMS TARGET (latest): correct second-moment scale E_q << phi^2 T log^C (observed E/(phi^2T) 3.3-5.2 avg), plus Gaussian max maxdev<<sqrt(log phi)RMS x^eps; gives AC2 in short-height T>=x^eps. Replaces too-strong E<<phi T^2. Finite diagnostic only.

AC2 RMS DECOMP (latest): D/(phi^2T)~1.8-2.3 constant, C/(phi^2T)0.9-4.4, E 2.9-6.5; spread over ~half phi shifts, no sparse reduction. Finite diagnostic only.

AC2 D ENERGY DIAG (latest): D_q=||Koff||² dominated by phase-free zero-pair diagonal Ddiag (Ddiag/D .83-1.04); zero counting gives Ddiag<<phi²T log²; remaining D_cross/C_q need oscillation/character orthogonality. Finite diagnostic only.

AC2 DCROSS (latest): dense logx D_cross/D -0.44..+0.36, positive logx5, negative logx10; D within .65-1.55 Ddiag; needs oscillation estimate. Finite diagnostic only.

AC2 E/D RATIO (latest): logx5 E/D 6.6-9.7 coherent, logx>=10 1.38-3.30; finite supports E~D constant but rank-one PSD counterexample means arithmetic cancellation needed. Finite diagnostic only.

AC2 C INTERFERENCE DECOMP (latest): C_q spread over many offsets d (top5 18-32%, effective 25-39); no sparse/conjugate reduction; collective Type III. Finite diagnostic only.

AC2 RMS SHORT (latest): E/(phi^2T) avg1.4-5.1 max10.1 down to T=5, maxdev/G avg .92-1.30; RMS/Gaussian target holds short-height; analytic proof open. Finite diagnostic only.

AC2 FOURIER TRUNCATION (latest): |xi|<=1 captures D/E/C within few%, |xi|<=2 <1%; can truncate Fourier proof target. Finite diagnostic only.

AC2 DISTANCE DECOMP (latest): d<=2 captures 76-89% D, 55-99% E; d<=4 93-99% D, 68-100% E; 10-30% tail d4-10, dyadic distance decomposition possible. Finite diagnostic only.

AC2 DYADIC SHELL (latest): D≈Ddiag shell-by-shell, geometric decay ~4/doubling; near d<=2 ~80%; dyadic proof structure with per-shell Ddiag zero-count bound and tiny cross interference. Finite diagnostic only.

AC2 DYADIC DCROSS (latest): shellwise |Dcross|/Ddiag <=0.096 logx25, <=0.044 logx100 for d<=32; signs alternate; per-shell zero-count Ddiag + interference bound would prove D target. Finite diagnostic only.

AC2 SHELL LOGX WARNING (latest): shell diagonal dominance only at large L=logx; at logx5/15 shell D/Ddiag up to24/4.9 from intra-shell coherence and cross-shell cancellation; L>=25 ratios <=0.1 (mostly). Asymptotic in large x but needs oscillatory shell estimate. Finite diagnostic only.

AC2 LOGX RESONANCE (latest): scan logx 5..1000 q43,47,53 T100; max maxdev/(phiT)<=1.31 at logx5, avg .53-.55; no larger resonance; logx0 coherent x=1 artifact. Finite diagnostic only.

AC2 ZERO DENSITY (latest): cached q29..53 T100 max2 zeros per unit interval (avg1.03-1.05), far below O(log qT); Ddiag zero-count bound has room. Finite diagnostic only.

AC2 PROOF ARCHITECTURE (latest): consolidated deterministic reductions, RMS+MAX targets, R1(Dcross)/R2(Cq/E~D)/R3(Gaussian max) remaining conjectures; no proof yet.

AC2 FOURIER L2 BOUND (latest): positive int w |C_s|² bound is 44-86x E, too lossy; signed xi cancellation essential. Finite diagnostic only.

AC2 BERNSTEIN SHELL (latest): local window bound max/(b*local)<=3.01 supported; short-L average ~10x Ddiag and spikes up to235x Ddiag; long-L equidistribution needed. Finite diagnostic only.

AC2 SUP T PROBE (latest): cumulative max over T'<=100 attained at T'=100 in all q=43,47,53 logx25/100; no intermediate-T excursion. Finite diagnostic only.

AC2 SUBGAUSSIAN TARGET (latest): formulated (SG) mean exp(tZ)<=exp(Ct^2); finite logMGF/t^2 .39-1.54, maxZ 2.8-5.5 consistent; would imply R3 maxdev<=sqrt(log phi)RMS if proven. Finite diagnostic only.

AC2 MGF LEAN (latest): added Lean ac2_mgf_max_bound; deterministic MGF->max bridge verified, analytic (SG) remains external.

AC2 LOCAL BERNSTEIN LONG L (latest): L centers <=1e5 q43; max/(b*localavg)<=1.031; localavg/Ddiag .965-1.072; supports local Bernstein + long-L equidistribution architecture. Finite diagnostic only.

AC2 FREQUENCY COINCIDENCE (latest): per-pair shell frequencies repeated ~1% mult2, Dlong/Ddiag~1.024; dense near-spacings need exponential-sum control. Finite diagnostic only.

AC2 LOCAL AVG DISTRIBUTION (latest): 20 random large-L centers q43; localavg/Ddiag .93-1.22, Bernstein<=1.068; no huge spike. Finite diagnostic only.

AC2 LOCAL AVG PROOF ATTEMPT (latest): local average =Ddiag+oscillatory dense-frequency sum; absolute bound huge; long-L large sieve gives average not max; missing maximal/local exponential-sum/equidistribution theorem. Finite diagnostics consistent but proof blocked.

AC2 ADDITIVE ENERGY (latest): absolute shell cross-term bound Wabs/Ddiag=41-156; phase cancellation essential; no triangle-bound local average proof. Finite diagnostic only.

AC2 RANDOM LARGE LOGX (latest): 25 random logx up to1e6 q43,47,53 T100; max maxdev/(phiT)<=.790 avg~.50; E_norm<=2.88; no resonance. Finite diagnostic only.

AC2 LARGE SIEVE ATTEMPT (latest): tried Montgomery-Vaughan large sieve (no frequency separation), long-L average vs max, additive energy 41-156 loss, explicit formula returns Type III; RMS cross-shift needs character orthogonality. No proof.

AC2 INDEX (latest): added docs/notes/AC2_INDEX.md cataloging all AC2 notes and current blocked status.

AC2 AUTOCORR LEAN (latest): formalized `ac2_autocorrelation_bound` in Lean (ZMod, unit character) proving normSq(sum zA)<=sum_h||R_h||; compiled.

AC2 TYPE III QUANTITATIVE (latest): explicit-formula reduction to TIII-RMS `sum_{q<=Q}E_q<<Q^3 T log^C`; standard tools lose factor q/Q or lack parity-breaking; no proof.

AC2 SHELL MAXIMIZE (latest): Nelder-Mead search L<=1e4 q43 T100; maxD/Ddiag 1.189-1.203, no large resonance. Finite diagnostic only.

AC2 CONDITIONAL LEAN (latest): added ac2_conditional_endpoint_bound verifying M<=N T X from E<=N²TL, M²<=KE, KL<=TX²; compiled.

AC2 SHELL MAXIMIZE q47/53 (latest): maxD/Ddiag 1.155/1.132 decreasing with q; no resonance. Finite diagnostic only.

AC2 LOCAL BERNSTEIN q47/53 (latest): q47/53 shell .5-1; Bernstein<=1.041, localavg/Ddiag .969-1.072, consistent q43.

AC2 LOCAL BERNSTEIN q53 shells (latest): 1-2/2-4 ratios .524/.256, localavg/Ddiag .935-1.086; consistent all q43,47,53 shells.

AC2 CONDITIONAL POINTWISE LEAN (latest): added ac2_conditional_pointwise_bound combining RMS sum bound, pointwise MGF/K bound, KL<=TX² -> normSq<= (NTX)^2; compiled.

AC2 ALMOST PERIODIC RESONANCE (latest): Kronecker coherent ceiling Dcoh/Ddiag 65-235; finite L<=1e6 scans miss huge-L alignments; x^eps could absorb if Diophantine scale controlled, currently no input. Finite diagnostic only.

AC2 DIOPHANTINE INPUT (latest): almost-periodic coherence requires Diophantine lower bounds/equidistribution for zero-ordinate linear combinations; no such input from GRH/zero density; x^eps room needs quantitative L0. New independent obstruction.

AC2 REPORT (latest): consolidated AC2 work into docs/paper/ac2_report.tex/pdf (6 pp.); README twin threshold corrected to 211540p²; all original enforcers/Lean compiled.
