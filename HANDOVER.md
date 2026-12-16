# Handover: Goldbach project (2026-12-15)

Snapshot commit: see `git log -1`.  Repository root: this directory (copied to
`E:/Projects/codes/Goldbach` on the USB stick).

## 1. What the project is

Two halves:

- **Function field (proved / assembled):** Goldbach and twin-prime theorems over
  F_q[t] for q > 75353 p^2 (Goldbach) and q > 212000 p^2 (twin primes), modulo
  only the cited theorems of Bagshaw (Thm 2.6) and Sawin-Shusterman
  (Thm 4.5, Cor 6.1).  All transfer theorems, the boundary case (BC) of Cor 6.1,
  the twin low-degree range, and FF Lemmas 1-3 are proved in
  `docs/paper/ff_goldbach_note.tex` (PDF: `docs/paper/ff_goldbach_note.pdf`).
- **Integers Z (open):** attack on binary Goldbach over Z after GRH.  Status:
  - Li-Liu reduction `cS(N)-G(N) = <T_N v_N,v_N>`, `||v_N|| <= 1`; hypothesis R
    (`||T_N|| <= Lambda_N`) is claimed false at arbitrarily large even N
    (Yilin Liu, Hexagon 2611.00788v1; Lean not_R by Fu; our N=6006 gives ratio
    1.017 and N=39270 gives 0.953); S (`||T_N|| = o(S(N))` form) implies
    prime-pair asymptotics (Meng, Hexagon 2611.00966v1), so not a shortcut.
  - GRH is now a theorem (Alpoge 2026; OpenAI ERH Dec 2026).
  - Pair-correlation route (Kandhil-Languasco-Moree, Math. Ann. 394 (2026) 43):
    GRH + Conjecture 2 (all moduli q <= x^{1-eps}) => all-moduli EH_Lambda(theta)
    for every theta<1; weakened loss phi(q)^alpha gives level 1/(1+alpha)-4eps;
    alpha<0.918 suffices for theta=0.5214.  Conjecture 2 is open.
  - Two-point Chowla: OpenAI (2026-09-24) proved ordinary affine two-point
    cancellation for lambda/mu with fixed coefficients and absolute log
    exponent c; Lean formalization exists.  Lichtman (arXiv:2611.28392)
    improves fixed shifts to X/(log X)^{1-eps}.  NEW: Lu--Wang--Wu
    (arXiv:2610.20242v2, refs/hlc/) prove unconditionally the
    Hardy--Littlewood--Chowla case sum_{p<=x} mu(p+2)=o(pi(x)), equivalently
    sum_{n<=x} Lambda(n) mu(n+2)=o(x); remarks suggest general bounded f,
    log-log saving, and general h<=x under Quasi-RH (details not carried out).
    Hughes (arXiv:2612.15815v1, refs/hughes/) quantifies fixed affine forms:
    x L^{-1/2+eta} (one Mobius-type factor), x L^{-1+eta} (both), and
    pi(x)L^{-1/2+eta} for mu(p+nu) (fixed nu); amplifier/tensor bypasses W.
    Threshold dependence of the OpenAI method:
    `quantitative/07-spectral.tex` needs h < e^{3L-1}, L=(log X)^{1/A},
    A>=1000, i.e. log X >> (log h)^A, so growing shift N is out of range.
    Follow-up (docs/notes/OPENAI_THRESHOLD.md, source in
    refs/openai_two_point/): the A>=1000 cap is structural (Lemma 3.1 bounded
    independence forces A > 2(C1+1) >> 1; A=1 needs an interval longer than X;
    Prop. 8.4 gives log h < 3(log X)^{1/A}; moduli capped at
    log k <= O((log X)^{15/A})).  Hence both growing shift h=N and growing
    modulus k<=N^{theta'} are structurally out of range for this method.
  - Still open for Z: EH_Lambda(theta>1/2) (pair-correlation route conditional),
    and twisted EH_mu / linear forms in mu with growing shift/modulus, Lambda x mu,
    arbitrary log powers.  For the pair-correlation route, the pointwise-in-q
    Conjecture 2 can be weakened to an averaged-over-moduli form (AC2 in
    docs/notes/KLM_AVERAGED.md, refs/klm/); AC2 suffices for
    EH_Lambda(theta<1) and is still open.  See `docs/notes/Z_PROGRAMME.md`,
    `docs/notes/LITERATURE_2026.md`, `docs/notes/LEAN_FORMALIZATION.md`.
- **Tensor geometry (ERH) attempt:** closed for our targets; obstruction
  quantified in `docs/notes/BIG_THEOREM_TENSOR.md`, `TENSOR_IMITATION.md`,
  `scripts/big_steps.py` (tensor cap m <= X^{1/2-eps} vs EH excess X^{-theta}).

## 2. Repository layout

- `docs/paper/` -- `ff_goldbach_note.tex/pdf`, `z_progress.tex/pdf`.
- `docs/notes/` -- all ledgers and notes.  Start with `STATUS.md`,
  `Z_PROGRAMME.md`, `LITERATURE_2026.md`, `S_HYPOTHESIS_NUMERICS.md`,
  `LEAN_FORMALIZATION.md`, `BOUNDARY_GAP.md`, `NOTES.md`, `ASSEMBLED.md`
  (superseded draft header), `FINAL_THEOREM.md` (superseded draft header),
  `NEXT.md`, `ENFORCERS.md` (root), `FF_GRAM.md`, `TWIN_FF.md`,
  `TRANSFER_H.md`, `TRANSFER_MV.md`, `Z_ATTACK.md`, `Z_ATTACK2.md`,
  `PLAN_Z_TENSOR.md`, `ERH_READING.md`, `BIG_THEOREM_TENSOR.md`,
  `TENSOR_IMITATION.md`, `NOTE_6006_and_boundary.md`, `FF_GOLDBACH_CHECK.md`,
  `OPENAI_THRESHOLD.md`, `KLM_AVERAGED.md`, `LWW_ASSESSMENT.md`, `AOKI_FF.md`,
  `COMMON_BLOCKER.md`, `ROUTE3_ATTEMPT.md`.
- `scripts/` -- Python enforcers/computations (see `ENFORCERS.md` at root).
- `data/` -- `probe_results.csv`, `gramz_6006.npy`, `gramz_30030_top.npy`.
- `refs/` -- source papers (Li-Liu text, SS html, Bagshaw html, Huang-Li pdf,
  `openai_two_point/final.pdf`, `klm/` (KLM + CLR), `hlc/hlc_2610_20242.pdf`,
  `hughes/hughes_2612_15815.pdf`).
- `lean/OAI/NumberTheory/TwoPoint/Basic.lean` -- locally compiled Lean 4.36
  transfer of OpenAI algebraic identities + `LiouvilleLogSaving` statement
  (adapted with `noncomputable`).
- Root: `README.md`, `ENFORCERS.md`, `.gitignore`, `HANDOVER.md`.

## 3. Environment on the new PC

Tested here: Python 3.14.0; packages numpy 2.4.3, scipy 1.17.0, mpmath 1.3.0,
sympy 1.14.0, matplotlib 3.10.8; git 2.52; TeX Live 2025 `pdflatex` (path
`/c/texlive/2025/bin/windows/pdflatex`); Lean 4.36.0 + local Mathlib
at `/d/Lean/mathlib4` (also accessible as `/d/lean/mathlib4`).

Run from repository root:

    python scripts/verify_paper.py
    python scripts/verify_proofs.py
    python scripts/verify_prop81.py
    python scripts/bc_lemma_check.py
    python scripts/twin_param_check.py
    python scripts/ff_lem12_check.py
    python scripts/big_steps.py

Expected: all assert/PASS (see ENFORCERS.md).  Other scripts:
`probe.py`, `a2_probe.py`, `split_check.py`, `gram_z.py`, `a1_ops.py`,
`settle6006.py` (usage `python scripts/settle6006.py N T dt PL`), `fine6006.py`,
`znchars.py`, `ff_gram.py`, `ff_classmass.py`, `ff_probe.py`,
`ff_boundary_test.py`, `ff_aoki_check.py`, `ff_universality.py`,
`smallff.py`, `lemma_bc_probe.py`, `lemma_bc_scaling.py`,
`lemma_bc_second_moment.py`, `lemma_bc_offdiag_probe.py`,
`lemma_bc_offdiag_spectral.py`, `lemma_bc_verify.py`,
`discriminant_weil_probe.py`, `betti_variance_probe.py`, `spectrum_monodromy_probe.py`.

Build PDFs:
    cd docs/paper
    pdflatex ff_goldbach_note.tex   (twice)
    pdflatex z_progress.tex         (twice)

Lean local check (on this PC):
    cd /d/Lean/mathlib4 && lake env lean \
      /d/math/Goldbach/lean/OAI/NumberTheory/TwoPoint/Basic.lean
  Any Lean 4.30+ with Mathlib works (original OpenAI library pins
  Lean v4.34.1 + many dependencies and was not built here).

Notes referencing absolute paths from the old PC (updated with historical
markers; the external files are not present here):
- `docs/notes/ERH_READING.md`, `PLAN_Z_TENSOR.md` refer to
  `C:/Users/xiaos/Downloads/openai_math_2026-12-12/...` (OpenAI papers text).
- `docs/notes/NOTES.md` / `STATUS.md` mention `D:/Projects/codes/BSD` (old-PC
  path; this PC has `D:/Projects/BSD` but without those tensor notes).

## 4. Key numbers to not lose

- FF Goldbach threshold: q > 75353 p^2 (theta=0.5214-ish; alpha just above
  theta'/(1-theta'), delta_tilde=0.99; Cor threshold ~69.5k p^2, Bagshaw ~68.9k).
- FF twin threshold: q > 212000 p^2 (theta=0.52336, theta'=0.47665,
  c'=1e-7, eps=delta=(1-2c')/alpha0; Tcor=211805, Tbag=210399).
- Li-Liu finite model `||T_N||/Lambda_N`: 210 0.815, 2310 0.764, 6006 1.018
  (settled 1.017+-0.003), 30030 0.775, 39270 0.953, 43890 0.757, 46410 0.792,
  510510 0.786-0.888 on refined grids (grid not fully converged; coarse dt=1/2
  gives 1.037).  `||T_N||/S(N)`: 0.34, 0.158, 0.172, 0.065, 0.074, 0.057,
  0.058, 0.022-0.030 (510510).
- Lambda_30030 = 0.432310239587548 (matches Li-Liu to 15 digits).
- Peak Goldbach probe ratios 0.2848 (N<=60000), 0.187 (samples <=1e7).

## 5. Immediate next steps on the stronger PC

1. Z-side first input: attack AC2 (`docs/notes/KLM_AVERAGED.md`).  GRH
   currently gives AC2 only in the corner `T >= x^{1-eps}`, `q <= x^{1/2+eps/4}`
   (extended `q`-cap, sec. 6.1); low moduli `q <= x^{1/2}/log^B` are handled
   by Bombieri-Vinogradov for the EH sum (so only high moduli need AC2).
   Remaining gaps: `T < x/phi(q)` (off-diagonal Lambda x Lambda pairs in AP),
   `max_a`/off-diagonal character pairs, and the dyadic-scale requirement
   `q <= y^{1-eps}` in KLM's Theorem 4 (secs. 6.1-6.8).
2. Z-side second input: LWW 2610.20242v2 resolves fixed-shift `Lambda x mu`
   qualitatively and Hughes 2612.15815v1 quantitatively for fixed affine forms
   (`xL^{-1/2+eta}`, two Mobius-type factors `xL^{-1+eta}`; `refs/hlc/`,
   `refs/hughes/`, `docs/notes/LWW_ASSESSMENT.md`).  Remaining for twisted
   `EH_mu`: arbitrary log powers `x/log^A x`, growing shift `h=N` / growing
   modulus `k<=N^{theta'}`, `max_a` and `k`-sum, and the backward-shift
   orientation `mu(N-p)`.  Hughes's method is intrinsically fixed-form
   (normalisation by `x1=a1x+b1`, character mass `a2`, fixed period Q cost).
   Unvetted watch item: Aoki (Zenodo 24093999) gives a conditional reduction
   to a fixed-endpoint squarefree-modulus sum with `L^{-3}` saving at level
   `sqrt(N)(log N)^{12}`; Lee P1 proves only the signed aggregate, P2 a no-go
   for low-support termwise BV; all open (LITERATURE_2026.md sec. 7).
   FF-Aoki check (`AOKI_FF.md`, `scripts/ff_aoki_check.py`): C_1=n C_0,
   FF hypothesis (5)=FF-dEH_mu proved for theta'<1/2; boundary extension past
   deg k~n/2 fails Cor.6.1 condition e<=alpha D, second-moment route open.
   Boundary table n<=10 in `scripts/ff_aoki_check.py`: B_e/q^{2n-e} ~
   3.7e-2..5.3e-3 (~order-one q^{-n/2} at n>=8; target n^-8, i.e. n^-10
   saving over trivial), far above target at small n (evidence only; see
   `docs/notes/COMMON_BLOCKER.md`).  Universality check `ff_universality.py`
   (p=3 n<=8, p=5 n<=7, F=t^n/t^n+1/random): B_e/q^n and U_e/q^n stay O(1)
   (0.04-1.8 across samples), so B_e~c q^n is not special to F=t^n or p=3.
   Route-3 algebra attempted (`ROUTE3_ATTEMPT.md`): no factorisation;
   Lemma BC caveat: mu(kz) vs mu(z), monic-x slice c0=1; repair attempt
   in ROUTE3_ATTEMPT.md shows inclusion-exclusion does not close cleanly
   (trivial-tail loss; direct Cor6.1 on k(Q-g) needs tilde delta~1);
   ff_goldbach_note.tex has erratum remark rem:bc-gap + rebuilt PDF, but proof
   not repaired; coding probe lemma_bc_probe.py verifies exact multi-prime
   recursion W(k)=sum A(k prod P^r) with nonzero high-degree tail; direct
   linear-form route needs delta'<1-theta', raising threshold x2.44
   (>75353p^2), closed for current parameters.  Scaling probe
   `lemma_bc_scaling.py`: restricted W rms~q^{d/2} (c_eff~0.43-0.51), so
   average second-moment bound sum_k|W|^2<<q^{n+o(n)} would suffice via
   Cauchy; still open growing-modulus second-moment target.
   Second-moment diagonal/off-diagonal probe: S2/q^n O(1), but off/diag
   usually negative (-0.3..-0.86); off-diagonal cancellation essential.
   Literature audit: Sawin 2024 Prop 8.16 thresholds; Gou-Wang-Xu
   (arXiv:2611.18825, unvetted) FF Goldbach q>10^200 error q^{23d/24} uses
   cohomology long-divisor tail; adaptation to Lemma BC fails structurally
   (COHOMOLOGY_TAIL_ATTEMPT.md).  Offdiag probe: no fixed mu(k) sign and
   cancellation across gcd-degree strata (no single class to isolate).
   Analytic cancellation attempt (ANALYTIC_CANCELLATION_ATTEMPT.md): S2=D+Off,
   D<<q^{n+o(n)} unconditional and D=E_random[S2], so Off<<q^{n+o(n)} is
   equivalent to S2<=n^C D (open two-point Chowla-type estimate).  Spectral
   probe: S2/D=0.13-1.44 matches random-sign null; PR grows 1-2 to 5-8 and
   top-mode share drops to 0.19-0.30 (no low-rank identity).  Verification
   scan exhaustive small F and sampled p<=7: no counterexample, max S2/D up
   to 6.86, consistent with C~1-2; formalization plan in
   FORMALIZATION_PLAN.md (blocked until proof).
3. Optional numerics: N=510510 done (`docs/notes/S_HYPOTHESIS_NUMERICS.md`;
   refined ratio 0.785-0.888, dt=1/16 settled 0.785 at T=20; coarse dt=1/2
   gives 1.037; T=40 not run).  Further refinement of 510510 or 30030 is optional.
4. Optional: Hughes's Lean 4.35 formalization inspected (statements/excerpts in
   `refs/hughes/`); full OpenAI family 007 Lean 4.34.1 build remains optional.

Review passes cleaned dead code/duplication in scripts and synced stale notes
(early pass `1f649c2`, later passes through `41880d8`); all enforcers pass.

Git repo state: clean at the commit containing this file; full history is in
`.git` (copied with the project).  No secrets/credentials.
Note: on the USB/FAT filesystem git may report "dubious ownership"; either copy
the folder to a local disk first, or run
`git config --global --add safe.directory <path-to-Goldbach>`.
   Template-by-template imitation attempts recorded in IMITATION_ATTEMPTS_1_5.md; none closes Lemma BC/S2.
   Alternative cohomology theories assessed in COHOMOLOGY_ALTERNATIVES.md; no improvement over Gou-Wang-Xu discriminant framework.
   Betti/constant attempts 1-7 in COHOMOLOGY_BETTI_ATTEMPTS.md; Newton probe cohomology_newton_probe.py.
   Direct Betti-bound imitation attempt in BETTI_BOUNDS_IMITATION.md; PZZ/Hu-Teyssier/Wan-Zhang give (2d)^D/d^D, no improvement.
   Seven standard cancellation mechanisms attempted in CANCELLATION_METHODS_ATTEMPTS.md; no proof.
   Inversion attempt in INVERSION_ATTEMPT.md (Poincare/Verdier duality); no improvement.
   Invented tailored UABS theorem/target in UABS_INVENTED.md (uniform |S_D|<=C(q)q^{D/2}, implies S2<<q^n); probes uabs_probe.py, uabs_symmetry_probe.py, tadic_character_probe.py (translation exact; scaling only lambda^{d-D}=1; reciprocal breaks slice map; Plancherel RMS small vs binomial).
   t-adic/homothetic trace attempt in UABS_TADIC_ATTEMPT.md; no uniform bound.
   Attempt to bound uniform t-adic constant in UABS_BOUND_ATTEMPT.md; no proof (Plancherel loses q^{L/2}, Betti d^D).
   Spectral/amplification imitation attempt in SPECTRAL_IMITATION_ATTEMPT.md; no proof.
   Further p-group transforms in PGROUP_TRANSFORM_ATTEMPT.md; no bound.
   p-group transform probe pgroup_transform_probe.py recorded.
      Deterministic skeleton Lean file lean/Goldbach/Deterministic.lean compiled (Lean 4.36); formalizes S2=D+Off and AB-star summation step; analytic input open.
   Lean deterministic skeleton extended with random-sign expectation identity (sum_signed_S2_eq_card_mul_D) and sign orthogonality; compiled.
   Mobius incidence homology mapping and finite Euler/Betti probe in MOBIUS_HOMOLOGY_MAP.md / homology_incidence_probe.py.
   Deligne/Weil route with UABS homology in DELIGNE_MACHINERY_ATTEMPT.md; no improvement.
   Affine-fibration transformation of Mobius homology in MOBIUS_HOMOLOGY_MAP.md; probe affine_divisor_probe.py; no bound.
   Parallel incidence-homology/historical residual-sum attack in PARALLEL_ATTACK.md; joint (w,u) cancellation missing.
   Sawin+UABS hybrid target UABS-delta in SAWIN_UABS_HYBRID.md; single-mu squarefree template, prime-power/product gaps.
   CORRECTION: SS22 Thm1.7 covers arbitrary modulus M (incl. t^L) power-saving single-mu AP; milestone2 weak form already known; open core is product Lambda x mu / square-root. See MILESTONE2_RESOLVED_SS22.md.
   Product lambda×mu attempt via SS22 Thm4.5 in PRODUCT_SS22_ATTEMPT.md: short/long-small parts bounded, middle range open.
   SS22 Thm4.5 parameter scan ss_parameter_scan.py: middle-range coverage fails for many admissible E; no epsilon/delta fixes it.
   MAJOR asymptotic proof: SS22 Thm4.5 closes product slice for all sufficiently large q=p^E (E>=3), repairing FF-dEH/Goldbach asymptotically; exact 75353p^2 threshold lost; see FF_SS22_ASYMPTOTIC_PROOF.md (twin adaptation pending).
   FF_SS22 asymptotic proof: monic-normalization caveat checked; explicit eps/delta; twin side via Prop h-twin unaffected by Lemma BC.
   Exact q>75353p^2 recovery attempt in EXACT_THRESHOLD_ATTEMPT.md: SS22 Thm4.5 parameter cap and SS22 main q>685090p^2 leave finite residual fields.
   Four exact-threshold routes in FOUR_ROUTES_ATTEMPT.md; none closes gap.
   Routes1-2 machinery/historical revisit in ROUTES12_MACHINERY_ATTEMPT.md; structural blocks remain.
   Route3 exact-degree product theorem in PRODUCT_EXACT_DEGREE_THEOREM.md: Route3 exact-degree + Bagshaw joint threshold p>127276 (4515 residual fields); option1 attempted in BAGSHAW_IMPROVEMENT_ATTEMPT.md, requires improving Thm2.4 9/10->0.8898 and q-factor, not a small tweak.
   Sharper energy/small-j attempt in SHARPER_ENERGY_ATTEMPT.md; no improvement below 9/10.
   Literature check (LITERATURE_2026.md §14): no sharper averaging/energy bound found.
   Z-side resumed: Z_RESUME_PLAN.md sets priority twin fixed-h twisted EH_mu^h (growing modulus) then Goldbach growing shift, EH_Lambda/AC2 open.
   Transformation via Alpoge/OpenAI tools recorded in Z_TRANSFORM_WITH_TOOLS.md; no Z inputs obtained.
   Z twisted EH_mu attack in Z_TWISTED_EH_ATTACK.md; theta' arbitrary small but growing-k uniformity/N/k normalization missing.
   Weil/Grothendieck motivic Z attempt in MOTIVIC_Z_ATTEMPT.md; mixed weights/no absolute Frobenius obstruction.
   Alpoge D revisit in LEVENT_DERIVATIVE_ATTEMPT.md: derivative part qualified, gaps moved to parity/two-insertion uniformity.
   D-built cohomology attempt in DERIVATIVE_COHOMOLOGY_Z.md; finite pure realization of mu still missing.
   Z Mobius incidence cohomology parallel + D/Cartier + z_homology_probe in MOBIUS_COHOMOLOGY_Z_PARALLEL.md.
   Integer incidence homology exterior-algebra model in EXTERIOR_HOMOLOGY_Z.md; prime suspension T_p and D relation, no small model.
   Exterior Hopf/log grading note in EXTERIOR_HOPF_Z.md; additive-multiplicative convolution gap remains.
   Alpoge-Furman 2608.13637 compression/rank-trace identified as similar mechanism in RANK_TRACE_MIMIC.md.
   Corrected rank-trace direction in RANK_TRACE_AC2_ATTEMPT.md; no direct AC2/incidence upper bound.
   Alpoge-Furman Remark7.2 Farey weighted large-sieve mapped to low-modulus AC2 in FAREY_LARGESIEVE_AC2.md.
   Complete FF/Z/tools correspondence dictionary in CORRESPONDENCE_COMPLETE.md; z_homology_probe extended with prime-suspension check.
   Goldbach Z assembly attempt in GOLDBACH_Z_ASSEMBLY_ATTEMPT.md: stops at AC2 and twisted EH_mu; no unconditional proof.
   Four obstacles resolved/reformulated in FOUR_OBSTACLES_RESOLUTION.md; all collapse to missing pure trace sheaf/absolute cohomology for mu.
   OpenAI two-point reread against obstacles in OPENAI_READING_OBSTACLES.md; confirms caps, offers spectral transfer analog only.
   Tensor geometry matched against AC2/twisted EH_mu in TENSOR_GEOMETRY_TWO_TARGETS.md; exact barriers recorded.
   What Z homology gives summarized in WHAT_Z_HOMOLOGY_GIVES.md.
   Existing Z cancellation/small-model analogs catalogued in Z_ANALOGS_CATALOG.md.
   Two Z cohomologies and Mellin crosscut drafted in TWO_Z_COHOMOLOGIES.md; additive convolution/prime-power sectors missing.
   Historical lineage of both Z gaps in HISTORY_TWO_GAPS.md.
   FF-under-Z imitation template in IMITATE_FF_UNDER_Z.md; all available steps mapped, two analytic gaps remain.
   AP substitution resolves 1/k normalization for fixed k,a; remaining uniformity/log-power/shift gaps in AP_SUBSTITUTION_OPENING.md.
   Hughes modulus dependence quantified in MODULUS_DEPENDENCE_HUGHES.md: factor k from congruence chars, threshold exp(k^c), residue a cancels, log exponent capped.
   Period-uniform Hughes attempt reduces congruence mass to 3^{omega(k)} but scale factor a1=k remains in PERIOD_UNIFORM_HUGHES_ATTEMPT.md.
   Direct AP cofactor diagnosis in AP_COFACTOR_PATH.md: Type I AP density 1/y exists only up to subpoly ff^{1/10}; polynomial modulus blocked.
   Single-residue/signed twin transfer insight in SINGLE_RESIDUE_INSIGHT.md; max_a not needed.
   Steps 1-4 carried out in EXECUTE_FOUR_STEPS.md; major gain twin signed single-residue target; remaining growing-k/shift/AC2 gaps.
   Signed twin BV attack in SIGNED_TWIN_BV_ATTACK.md: quotient-Mobius weight moves moduli above BV; exact missing BV-type target recorded.
   Vaughan product attack in VAUGHAN_PRODUCT_ATTACK.md; Type I/II moduli pieces isolated.
   LWW determinant-engine fit for Type II km-d*ell=h in LWW_ENGINE_PRODUCT_FIT.md.
   LWW Prop4.2 fit checked in CHECK_LWW_PROP42_FIT.md; needs fixed-h/weight adaptation.
   Items 1-3 attacked imitating FF in ATTACK_123_IMITATE_FF.md.
   LWW Remark3 growing-shift analysis in LWW_SHIFT_GRH_ATTACK.md; h-dependent degeneracies, TypeII shift, arbitrary-A gap.
   Type I hyperbola attack in TYPE_I_HYPERBOLA_ATTACK.md; uniform coefficient/roughness obstacle.
   Tensor+FF-parallel synthesis in TENSOR_AND_EXTERIOR_SYNTHESIS.md; exterior tensor model for determinant TypeII and local tensor uniformity.
   Fixed finite A0 suffices for positivity in FIXED_A_SUFFICES.md; arbitrary-A requirement removed, need compute A0 and exceed it.
   Finite A* target estimated in COMPUTE_A0_TRANSFER.md.
   Conservative A*=30 sufficient target estimated in COMPUTE_A0_TRANSFER.md.
   Tightened A*=4 (safe5) via exact tau3^2/phi log^5 pole order in COMPUTE_A0_TRANSFER.md §6.
   Major correction: exact lcm-pair Cauchy weight log^1 reduces A* to2 in COMPUTE_A0_TRANSFER.md §7; twin target >1, Lambda target >0.5.
   S2 log-weight bookkeeping coded in s2_weight_bookkeeping.py; one log loss confirmed unless decayed/weighted EH_mu.
   Signed weighted TypeI/II note SIGNED_WEIGHTED_TYPEIII.md: mu(k) cancels, log m absorbed in LWW coefficients; no separate lost-log target if uniform TypeI/II adapted.
   LWW auxiliary-weight adaptation idea in LWW_AUX_WEIGHT_ADAPT.md.
   LWW W recovery finite probe in lww_w_recovery_probe.py; marked fraction0.108, recovery error dominates at finite N.
   Structured residue-average W probe in lww_structured_recovery_probe.py: mean Wbar=1, var~15, pointwise recovery fails.
   LWW W divisor-expansion identity verified in lww_divisor_expansion_check.py.
   R_Z restriction means only W(m)/W(k) viable; W(m) divisor embedding verified in lww_typeiii_divisor_embed.py.
   W(m) expansion absorption and R_Z roughness mismatch recorded LWW_AUX_WEIGHT_ADAPT §9.
   Bands-above-Z candidate resolves W/R_Z mismatch in LWW_AUX_WEIGHT_ADAPT §10; LWW major-arc adaptation open.
   Sparse lemma extends to bands above Z; cap 1/5 not fundamental (LWW_AUX §11).
   GRH pointwise twisted-Mobius AP bound recorded LWW_ASSESSMENT update; removes twisted-BV hurdle.
   Structural W-on-m mismatch and corrected W-on-N with bands above Z in LWW_AUX_WEIGHT_ADAPT §12.
   W(N) bands-above-Z finite probe in lww_wn_embed_probe.py: ratio0.303, exact expansion; four-term QY adaptation remains.
   Exact structural match to LWW QY via Cauchy over cofactor r, shift h(b-a), in LWW_AUX_WEIGHT_ADAPT §14.
   H(a,r) second moment R L^{O(K)} recorded LWW_AUX §15; weighted Cauchy over r plausible.
   Weighted Cauchy H_a(r),F_a(r) finite probe in lww_qy_weight_probe.py (max ratio0.8505).
   Weighted QY H(a,r)H(b,r) issue in LWW_AUX §17; needs weighted moment theorem.
   Alternative Cauchy over m avoiding H common weight, QY k'D-kD'=h(k-k'), in LWW_AUX §18.
   Exact fraction-equality QY match and large-k scale gap recorded LWW_AUX §19.
   Large-k major-arc obstacles (gcd k_f, K^2 summed variables) in LWW_AUX_WEIGHT_ADAPT §20.
   Gcd with frequency solved, large-k phase scale remains (LWW_AUX §21).
   Large-k QY scaling quantified in LWW_AUX §22 + qy_k_scaling_probe.py.
   K-loss recovery options (shifted divisor/extra operator variable) in LWW_AUX §23.
   k-diagonal/offdiag finite probe in qy_k_scaling_probe.py; diagonal dominates (130->196) per LWW_AUX §24.
   Diagonal QY rigorously bounded by average tau^3 (N L^O(1)); only offdiag remains (LWW_AUX §25).
   Gap coding added: updated qy_k_scaling Off normalization; z_goldbach_shift_probe C(N) rms/sqrtN~3.
   AC2 q=1 finite zero-pair probe ac2_zero_probe.py added.
   Offdiag probe shows no cancellation after m-Cauchy (Signed/Abs=1, OffAbs~NK); return to r-Cauchy sign-preserving route.
   FF counterparts of remaining 3 gaps documented in FF_COUNTERPARTS_LEFT.md.
   CRITICAL correction LWW_AUX §27: N L^O(1) is not o(N); diagonal K-free but no log saving; m-Cauchy not viable; need sign-preserving r-Cauchy weighted QY.
   Simplification H(a,r)=H_0(ar) depends only product; W(N)H_0(N) divisor coefficient on linear argument (LWW_AUX §28).
   Unrestricted k recovers fixed-shift LWW T3; cutoff k<=K sole extra (LWW_AUX §29).
   CRITICAL correction LWW_AUX §30: unrestricted k-sum = Λ×Λ twin correlation, not LWW; §29 withdrawn.
   Spectral shifted-convolution attack plan in SPECTRAL_SHIFTED_CONV_ATTACK.md.
   Direct signed T3W probe shows strong mu cancellation (Signed/Abs <=0.13) in LWW_AUX §31.
   T3W scaling probe shows strong mu cancellation (Signed/Abs small/oscillatory) in LWW_AUX §32.
   Sign-preserving r-Cauchy finite probe qy_r_cauchy_probe.py: QrSigned/Abs .03-.07, strong cancellation (LWW_AUX §33).
   Twin TypeII homology/chain probe verifies parity trace=T3W and no determinant-preserving boundary (TWIN_TYPEII_HOMOLOGY.md).
   FF parallel of Twin TypeII documented FF_PARALLEL_TWIN_TYPEII.md.
   Quantitative per-k vs q^e mismatch for FF imitation recorded FF_PARALLEL §6.
   Per-k/across-k cancellation probe in t3w_perk_cancellation_probe.py; both within/across k cancellation (LWW_AUX §34).
   SL2/Farey determinant-preserving cohomology proposal in STRENGTHEN_COHOMOLOGY_SL2.md.
   SL2 determinant graph probe: B12 226 vertices/368 edges/cycle rank143/43% boundary (STRENGTHEN_COHOMOLOGY_SL2 §6).
   SL2/DI/BFI/modular-symbol/tensor imitation blueprint in IMITATE_SL2_SPECTRAL.md.
   Constrained SL2 determinant graph has 31 isolated vertices/no edges under rough/cutoff constraints (STRENGTHEN §7).
   QY matrix operator probe PSD large norms in LWW_AUX §35.
   LWW Props adaptation failure line localized to Prop5.3/4.6 coefficient moment uniform K (LWW_PROP_FAILURE_LINE.md).
   Weighted operator moment attempt in WEIGHTED_OPERATOR_MOMENT_ATTEMPT.md; K^2 loss persists without spectral/direct summed bound.
   Twin TypeII multi-track programme in TWIN_TYPEII_PROGRAMME.md.
   DFT spectrum probe t3w_dft_spectrum_probe.py: cancellation spread across frequencies, low-freq tiny (LWW_AUX §36).
   Global spectral/Kloosterman attempt in GLOBAL_SPECTRAL_KLOSTERMAN_ESTIMATE.md; minor-arc twisted mu sums expose exact obstruction.
   Twisted mu literature check TWISTED_MU_LITERATURE.md: Davenport log saving insufficient; no uniform sqrt; need phase spectral correlation.
   Twisted mu exponential sum finite probe shows empirical sqrtY not sqrt(qY) (TWISTED_MU_LITERATURE §5).
   Twisted mu large-sieve/GRH obstruction quantified TWISTED_MU_LARGESIEVE_ATTEMPT.md.
   Mobius Euler-characteristic attempt in MOBIUS_EULER_CHAR_ATTEMPT.md; exact model but no bound.
   AC2 tensor items1-5 attempts in TENSOR_AC2_1_5_ATTEMPTS.md; only sharp-T smoothing feasible.
   Item4 sharp-T smoothing refined: fails for low T~x^eps, q large due H<=T/(φ) requirement (TENSOR_AC2_1_5_ATTEMPTS §6).
   Two-boundary smoothing cannot remove φ² H obstruction (TENSOR_AC2_1_5_ATTEMPTS §7).
   AC2 boundary alternatives 1-3 analyzed AC2_BOUNDARY_1_3_ATTEMPTS.md; all obstructed.
   AC2 historical analogues tried one-by-one in IMITATE_AC2_ANALOGS.md; none closes.
   Strong KLM C2 conditional consequence and missing proof recorded STRONG_KLM_C2.md.
   Added ac2_dirichlet_family_probe.py: finite real-Dirichlet pair correlation; large-x phases suppress max_a by phi(q); diagnostic only.
   Step1 complex-char probe + Step2 OFF-CHAR obstruction note AC2_COMPLEX_AND_OFFDIAG.md.
   Twin circle-method major/minor arc attempt TWIN_CIRCLE_ARC_ATTEMPT.md + probe.
   Added ac2_complex_logx_scan.py: logx scan confirms no off-origin max/avg spike in finite model.
   Added full paper docs/paper/goldbach_full.tex/pdf and Lean PaperSkeleton.lean (verified along with Deterministic.lean).
   Review pass: shared numeric_utils/lww_finite_model, cleaned ENFORCERS and stale FF status in summary docs/z_progress.
   Added GALOIS_GROUP_ACTION_INVESTIGATION.md: Galois/SGA analysis of remaining gaps; no proof, explains missing Frobenius/purity/mu trace.
   Added FF_GALOIS_IMPROVEMENTS.md: Galois already fully used; potential exact Betti/gcd overlap route open, other FF gaps not solved by Frobenius alone.
   Added GaloisResults.lean verifying Galois/overlap arithmetic; full paper section updated.
   Added TENSOR_FROBENIUS_CANDIDATES.md: no single Frobenius candidate closes gaps; candidate roles assessed.
   Added Z_COHOMOLOGY_FROBENIUS_ABSORPTION.md: fixed-q cyclotomic Frobenius absorbed by twisted exterior model; Dwork/Adams/additive convolution not.
   Papers updated with Galois/Frobenius/cohomology sections; added CohomologyFrobenius.lean.
   Added number_field_goldbach_probe.py and NUMBER_FIELD_GOLDBACH_EVIDENCE.md (norm-2 local obstructions/evidence in Z[i], Z[omega]).
   Added ZHANG_TAO_MAYNARD_APPLICABILITY.md: bounded-gap/log-Chowla methods do not fill remaining gaps.
   Added docs/paper/cohomology_theories.tex/pdf survey of cohomological/homological models.
   goldbach_full now self-contained 25 pages with cohomology details and Appendices A-D proofs; no internal note/paper dependency.
   Added COHOMOLOGY_BROADER_APPLICATIONS.md survey of broader applications/extensions.
   Expanded invented incidence/exterior homology in both cohomology_theories and goldbach_full.
   Corrected target and added full invented FF Mobius incidence cohomology + t-adic/Witt-character layer to both papers.
   Added NEW_COHOMOLOGY_PRODUCTS.md: concrete new cohomological constructions/conjectures/extensions from invented FF cohomology.
   Reorganized entry around MACHINERY.md; implemented/local-complex step1 Python+Lean.
   Step2: added ff_family_complex_probe.py and recorded finite chain/homology/Euler compression ratios.
   Step3: added ff_glued_complex_probe.py; naive glued complex fails Euler preservation; Cech/MV correction needed.
   Step4: added ff_witt_conductor_probe.py; top-conductor dominates, truncation fails.
   Step5: generalized local complex to Dedekind/multivariate UFDs; added general_ufd_local_complex_probe.py (0 mismatches).
   Investigated elliptic-curve applications; added ELLIPTIC_CURVE_MACHINERY.md and finite curve probe.
   Added BSD_COHOMOLOGY_ANALYSIS.md: BSD outside invented rank-one cohomology; needs rank-2 Selmer/period/regulator/Sha data.
   Added elliptic_affine_ideal_probe.py and elliptic affine ideal-zeta/Mobius/class-group section.
   Added elliptic_class_character_probe.py: class-group C9 twisted Hecke/Mobius verification.
   Added RESEARCH_TARGETS_AND_COUNTEREXAMPLES.md with T1/T2/T3 and C1-C4.
   Added ff_coprime_uabs_probe.py finite scaling (no counterexample).
   Proved T2 for bounded conductor L<=L0 (incl. L<=p) in WITT_BOUNDED_CONDUCTOR_THEOREM.md; growing L remains open.
   Review pass: deduplicated elliptic helpers/series, docs/index cleanup; all probes/Lean/enforcers pass.
   Step1 Cech resolution probe: exact Euler/homology but exponential expansion; non-split differential still missing.
   Added ff_two_fiber_mv_probe.py: common-divisor intersections are cones, MV gluing homologically trivial.
   Added ff_cross_differential_probe.py toy non-topological differential kills two sphere classes, Euler preserved.
   Added CROSS_DIFFERENTIAL_OBSTRUCTION.md: canonical common-divisor maps homologically zero; need coefficient-space Fourier/Koszul map.
   Added COEFF_FOURIER_OBSTRUCTION.md and ff_coeff_fourier_probe.py: translation changes rank, DFT not sparse.
   Attempted routes1-3; added THREE_ROUTES_1_2_3_ATTEMPTS.md and ff_fiber_matching_probe.py.
   Routes1-3 continued: bounded-D growing-L T2 theorem; monomial pairing edges better but noncanonical.
   Added ROUTE1_FURTHER_ANALYSIS.md: boundary axes leave central d^{min(D,L)} barrier; next uniform Betti/4th moment.
   Continued routes1-4: fourth-moment probe near Gaussian; uniform Betti/monodromy/averaged transfer assessed.
   Added L4_AND_BETTI_ATTEMPTS.md; fourth-moment tails and uniform Betti analysis.
   Appended Morse/vanishing/Euler analysis: Artin vanishing i<D recorded; remaining gaps.
   Added STRATIFICATION_AND_WEIGHT_ATTEMPTS.md: subexp Betti target, Poincare/deck cancellation obstruction, partition-stratification Morse conjecture.
   Added SUBEXP_BETTI_INDUCTION_ATTEMPT.md: partition-stratification/braid route and obstacles.
   Low-D base: symbolic discriminant degree probe; D1 Betti<=d, D2<=Cd^2.
   Full braid sign Betti probe: acyclic for d=2..5, so slice target must use relative cohom not total braid homology.
   Relative VC(d) target formulated; slice projection degree probe added.
   D=2 critical-value degree d(d-2) verified; polynomial count documented.
   D=2 critical points classified by root partition over finite fields; all singular partitions.
   Exact D=2 cusp/node count and total vanishing rank C(d-1,2).
   Corrected VC for D>=3 to equisingular exceptional set; D3 finite probe added.
   D=3 codim strata counts sum C(d-1,3); pattern C(d-1,D) warns VC false at D~d/2.
   D=4,d=6 check after symmetry: total C(5,4)=5; pattern consistent.
   Top slice D=d-1 vanishes by translation/full-space acyclicity; finite S=0 checked.
   Duality test negative; primary target revised to trace cancellation TRACE(d).
   Alternating codim-stratum signs reduce C(d-1,D) to C(d-2,D), still exponential; needs same-stratum/horizontal cancellation.
   D=2 horizontal monodromy identified with reduced Burau t=-1; invariant dims 1/0 by parity.
   Exterior-power Burau model for higher-D horizontal monodromy; invariants parity pattern.
   Actual U2 Betti formulas verified; pure Gassner invariants computed and compared.
   Corrected W model dims match U2 Betti; caveat p2 vs p3 monodromy.
   d=4 p3 monodromy scalar !=1; actual invariants0 vs p2 model1.
   d=5 D=3 four exceptional values computed explicitly.
   d=5 p3 node monodromy signed permutations computed; node invariants0.

   Corrected invariant/coinvariant confusion; actual U2 Betti h_c2=C(d-2,2),h_c3=0. Added d=6 p3 node monodromy script (rank6, invariants0).

   General slice Betti formula C(d-2,D) formulated/checked D=1..3; middle exponential => subexp Betti target false conditionally; TRACE(d) remains. D=4 predictions d5=0,d6=1.

   Bertini/local-reflection sketches; Lean SliceBetti compiled; trace-vs-Betti ratios order1 warning.

   Larger trace scaling supports TRACE (normalized O(1) up to p2 d8); node-trace conjecture proposed; D4 reflection matrices open.

   Naive node-trace falsified at p=7,d=5,D=2; TRACE scaling still survives, needs mixed-weight Frobenius analysis.

   Extension trace sequences computed; weighted Frobenius cancellation target formulated; D4 matrices open.

   p3 char poly (x-3)(x^2+9) found; extension script optimized but p7n3 still open.

   p7 n3 S2=57 via C, mixed-weight char poly; generic Q traces computed; weighted trace supported; D4 matrices remain open.

   Prime scan O1; D3 extensions grow with n and p7 degree truncation invalid => recompute cohom degrees before weight claims.

   p3 n1..5 sparse/generic traces computed; generic not order2; Betti degree ambiguity unresolved.

   p3 n6 generic trace resolves Betti: order3 char (λ+3)(λ²+2λ+9), h2=3,h3=0; sparse Q degenerate.

   Generic d6 D3 char poly obtained: rank4, roots below q^{3/2}; Betti formula confirmed at D3; sparse Q degenerate.

   Good-prime checks: p5 random D3 0,-50,0; p7 random D2 char poly roots<7.

   p5 n4 random D3 S4=-1250; char x4+25x2+625 rank4 roots |x|=5; good-prime Betti confirmed.

   D4 abstract S5 reflection model and p2 d7 D4 trace sequence added; spectral data synthesized.

   D4,d7 p2 n1..6 sequence gives rank5 inconsistency; normalized +-3 O1.

   d6 D4 p5 rank1 geometric 25^n confirmed; d7 D4 p3 zeros n1..4 and p2 mismatch.

   d7 D4 p2 n7=0; order3 char λ³=-64 rank3 not5; slice Betti formula falsified at D4.

   More traces: D3,d7 p2 2,-4,-40,48,352; D4,d8 p3 9,117; Betti formula revised/nonuniform; Lean audit updated.

   D3,d7 p2 n6,n7 computed; recurrence order >=4; Betti formula remains unresolved.

   D3,d7 resolved rank4 via order4 char (x-2)(x+2)(x²-2x+8); old formula fails there too.

   D3,d8 p3 and D4,d8 p3 traces computed; order/rank unresolved, normalized traces O1.

   Tried four historical routes (stationary phase, averaging, Dwork slopes, Katz monodromy); none closes weighted trace bound.

   Tried averaged k-sum (S2/qn O1 empirically) and p-adic slopes (nonuniform; blocked p5/p7).

   Added FF_BOUNDARY_ALTERNATIVE_IDEAS.md covering six alternative FF boundary ideas and obstructions.

   Twin parameter reoptimized: threshold 211540p^2 (Tc 211530, Tb 211255); paper sync pending.

   Added compiled Lean TwinThreshold.lean proving 211540p^2 threshold arithmetic.

   Papers/PDFs synced to 211540p^2; all enforcers/Lean pass; twin optimum exhausted within Prop7.1.

   Attacked 29/100 gcd saving: random probe gcd avg3 max14 vs needed55 => no uniform saving.

   Added AVERAGED_S2_CHARACTER_ATTEMPT.md: character expansion, TChar+cross target, obstruction.

   Added ff_tchar_probe.py finite support for TChar and cross cancellation.

   Extended TChar probe (max ratio 2.53 at p3 n7); twisted Vaughan/cross/twin fallback attempts documented.

   TChar scaling extended to n=9; twisted Rankin-Selberg/cross large-sieve attempts documented.

   All-k cross-character probe completed; FF averaged S2 on hold; pivot to Z-side Twin Type II/AC2.

   Rechecked QY r-Cauchy/matrix probes and minor-arc/AC2 status; sign cancellation holds but rank1 matrix blocks operator-norm proof.

   QY matrix dominant mode analysis: top2 modes 99.78% Qr, arithmetic support a=77,91,119.

   QY scaling N=10k/20k K<=320: dominant arithmetic mode support a=77,91,119 persists.

   Split QY main arithmetic subspace S from residual; main dominates Qr/T3W, residual small but low-rank.

   Residual QY signed/abs .03-.10; Type I expansion reduces to shifted congruences mod lcm(d,k), no proof.

   Entry-by-entry QY analysis: dominant a=77,91,119 same sign, no cancellation; shifted modulus lcm(d,k) obstruction.

   Large-N QY scaling shows main/N decreasing strongly; residual cancellation very strong.

   N=160k QY main/N oscillates with K; simplified model not asymptotically decaying; need actual W smoothing.

   Confirmed QY probes use actual finite-band W; oscillation from sharp K cutoff.

   Smoothed K cutoff test: oscillation persists N160k; finite-band model insufficient; pivot/reformulate.

   Growing-q twisted mu FFT probe completed (square-root-like); AC2 finite scan rechecked.

   Farey-averaged twisted-mu moment probe matches diagonal 18/pi^4; BDHT target formulated.

   Farey error probe completed; offdiag reduces to parity-sensitive μ×μ correlations; route on hold.

   Averaged-Chowla/Ramanujan weight analysis: absolute averaged Chowla short by Y/Q; weighted/4-point needed; route on hold.

   Consolidated Z-side negative diagnostics; fresh target AC2/C2strong dyadic maximal estimate.

   AC2 dyadic/Fejer/Gauss window probe added; smoothing reduces max/(phi T) 3-4x but max/avg remains ~1.5-2.9.

   Tried MV/Gallagher, Guth-Maynard, zero repulsion, averaged formulation for AC2; none proves maximal bound.

   Tried BV/EH, Montgomery, Katz-Sarnak, mixed MV+zero-gap for AC2; none closes max_a/zero-repulsion.

   Ratio-character decomposition of AC2 F_a computed; A_s family coefficient target formulated.

   Ratio-coefficient profile: nonprincipal A_s apparent O(T) scale; sufficient bound |A_s|<<T log^C would close C2strong via Parseval.

   A_s T-scaling supports O(T log^C); family explicit-formula reduction to AP prime-pair.

   L2/K Frobenius probe: sufficient target ||K||_F^2<<T^2 log^C gives AC2 max_a; finite support, proof open.

   Corrected AC2 sufficient target to off-diagonal K energy; finite ratios support; fourth-moment expansion formulated.

   Derived explicit off-diagonal fourth-moment expansion for K_off; no proof yet.

   Exact residue-class fourth-moment expansion for AC2 K_off derived; no bound.

   Inserted explicit-formula coefficients; averaged bounds attempted, remaining four-prime product congruence parity term.

   AC2 q-averaged offdiag probe supports target; sum over q gives Q²Tlog^C; no proof.

   Added compiled Lean AC2RatioBound.lean formalizing ratio-character Cauchy bound.

   Tried three closing routes for AC2 offdiag target; all blocked quantitatively.

   Tried spectral 4th moment, dispersion/Kloosterman, Montgomery repulsion one by one; quantitative obstructions recorded.

   Tried seven AC2 internal-structure methods; all leave same parity-sensitive four-prime moment.

   Attempted automorphic/Kuznetsov relative trace formula for AC2 product congruence; mismatch product phase vs Kloosterman and level-aspect bounds missing.

   Tried product-phase, spectral fourth moment, torus RTF, level-aspect Kuznetsov, Weil/Katz-Laumon one by one; no AC2 proof.

   Tried Selberg upper-bound sieve/parity route for AC2; loses oscillation and lacks 4-prime short-window level.

   Computed explicit-coefficient large-sieve bound; still loses phi² on total fourth moment, need subtracted inequality.

   Tried seven upper-bound fourth-moment methods for AC2; all fail quantitatively; AC2 open.

   Tried eight historical families for AC2 four-prime product congruence; all fail quantitatively.

   Applied Z cohomology/correspondence to AC2; captures tensor-square character/Frobenius algebra but lacks zero spectral complex/divided powers/Weil bound.

   Constructed divided-power, spectral zero, growing-q extension forms for AC2; all bookkeeping only, AC2 bound still open.

   Attempted Kakeya/decoupling reduction for AC2 product phase; flat bilinear phase, no curved geometry, arithmetic parity untouched.

   Applied invented Möbius incidence/exterior cohomology to AC2; exact Euler bookkeeping but huge Betti/no cross differential/no purity.

   Invented scaling cross-fiber differential for AC2; algebraically square-zero but degree+2/Euler chi/T truncation block compression.

   Tried Koszul/regrading/relative/weighted operations on AC2 incidence complex; formal fixes only, analytic obstructions remain.

   Attempted finite Frobenius-weight model for AC2; all five constructions fail genuinely; needs new geometric/Langlands realization over Z.

   Identified Langlands counterpart of AC2 zero-pair kernel: GL2 principal-series Kuznetsov/relative trace formula + Rankin-Selberg factorization.

   Tried four Langlands/spectral methods (RS, Kuznetsov, torus RTF, Katz-Sarnak) for AC2; all fail.

   Considered Mazur Eisenstein ideal/Tate theory for AC2; helps diagonal/Eisenstein side only, no zero-pair analytic bound.

   Tried Soundararajan/Young/CIS fourth/sixth moment methods for AC2; AFE/central-value mismatch blocked.

   Decomposed AC2 kernel/product congruence by frequency, log-window, gcd/character, q/T; all leave primitive 4-prime zero-pair core.

   Imitated math-physics determinant, replica/sigma, encounter, GMC, Toeplitz methods for AC2; heuristic only, no bound.

   Developed nonabelian Heisenberg/Fourier framework and H3 Parseval probe; Selberg/level bound still missing.

   Tried Haar/ensemble + product-form potentials (Dirichlet chars, Heisenberg/SL2/GL2(Fq), U(N)); all give total/constants, not K_off variance bound.

   Checked group/Hochschild/equivariant/Deligne-Lusztig/automorphic cohomology for nonabelian AC2 ensemble; no zero-pair bound.

   Tried five cohomology tools for nonabelian AC2 ensemble one by one; no zero-pair bound.

   Considered matroid/Orlik-Solomon theory for AC2; rank1 linear congruence/incidence bookkeeping only, no zero-pair bound.

   CUE surrogate gives normalization ~0.12 for K_off and matches q11 finite data; identified 7 RMT-to-arithmetic problems.

   Tried six RMT hybrids for AC2; normalization improved, proof still absent.

   Identified primitive AC2 core as Type III bilinear prime sum; surveyed weapons, none closes it.

   Attempted imitating FF geometric Type III bound over Z via F_q congruence; prime weight function has degree/rank ~q, no low-conductor bound.

   Checked Z cohomology for low-conductor Frobenius/sheaf; rank grows q/T/infinite, no low-conductor trace.

   Assessed purity/Tate/Kummer/Dwork twists on Z cohomology; shift weights but not rank/trace.

   Analyzed modifications for purity/Weil: s-D-module needed for log p/Λ, truncation unbounded, no finite Frobenius over Spec Z.

   Recorded assessment: GRH and current tensor geometry not sufficient for AC2; distinct on-line pair-correlation/level-aspect gap.

   Analyzed what can be absorbed from Alpoge GRH proof into AC2; GRH/single-character/CM D partial, two-point/uniform gaps remain.

   Attempted two-insertion Rankin-Selberg theta-lift for AC2; formal Hermitian period, four inputs still missing.

   Tried classical doubling/theta kernel for two-insertion AC2; additive vs multiplicative mismatch, character insertion returns core.

   Assessed discrete/analytic logarithm linearization for AC2; loses Lambda/parity/zero pair, no finite Frobenius.

   Added ac2_uniform_probe.py and ran q<=12, T<=100, all chars: normalized max O(1), offdiag ratio small; finite diagnostic only.

   Added primitive-conductor cached/windowed AC2 probe; Q=20 T=100 and T=200 q<=11 runs confirm decreasing offdiag with T.

   Ran q=19,23,29,31 T=100 actual vs Poisson/CUE baseline; actual sharp offdiag tracks generic q^2/T random growth, no extra arithmetic cancellation.

   Extended qgrowth probe with cached zeros/moments; q<=43 T=100 dense logx shows direct max/(phiT) stable O(1) below random baselines while Koff/Anon grows generically.

   Added ac2_moment_analysis.py: cached q<=43 moments show Gaussian-extreme fluctuations; fourth-moment envelope has phi^{1/4} loss.

   Ran q47,53 T100 and cached T-scaling; promoted ratio-Fourier E_q target, added Lean deterministic second-moment-to-max theorem.

   Decomposed E_q into Frobenius D_q + cross C_q from cache; both ~phi T^2, cross comparable.

   Shift profile shows D_s uniform, D_norm~phi/T and E_norm~phi/T; Cauchy second-moment target only viable if T large vs phi.

   Added high-moment tail probe: logx25 heavy-tailed outlier residues; Gaussian-tail route unsupported.

   Added outlier residue probe; outliers are collective shift phase alignment, not sparse pairs.

   Added dense-logx phase envelope probe; no fixed outlier residue, logx5 coherent regime, spikes at q53 logx15/25.

   Recorded L1 target and T-scaling; added Lean triangle bound ac2_ratio_l1_bound.

   Added DFT structure probe: F_a is DFT of A_s; logx25 partial phase coherence, logx100 random-like.

   Added autocorrelation/DFT maximal bound probe and target; bound tight and sumR_norm O(1).

   Decomposed autocorrelation bound: cross pairs dominate and lags spread; collective Type III core.

   Added averaged-over-moduli autocorrelation probe/target; finite scaling O(1) and tight.

   Added Lean theorem for averaged-moduli Cauchy step in averaged autocorr target.

   Observed autocorr S_q~c phi^2 T (T*S_norm constant), giving extra T room in averaged target.

   Added pointwise shift-coefficient bound target/probe; max|A_s|~O(T log) supported.

   Added shift Gaussian/D_s probe; pointwise A_s splits into D_s scale and maximal incoherence over shifts.

   Short-height T=5..100 scan: D_s/T² grows up to18, E_norm ~phi/T; S_norm and pointwise A_s remain moderate.

   Windowed pointwise A_s scan: sharp max <=0.781, smoothing reduces scale but not structure.

   Verified PSD Gram structure of K; full rank, trace bound loses phi.

   Validated Fourier factorization of Lorentzian kernel; low frequencies |xi|<=1-2 dominate.

   Added frequency-dependent autocorrelation probe after Fourier factorization.

   IBP diagnostic: xi cancellation factor ~3 but derivative loses ~T, so IBP route fails.

   Identified scaling failure of all l1/l2/A_s/S sufficient targets in q>>T^2; direct max random scaling sqrt(log phi/T) remains plausible.

   Short-height Gaussian-extreme probe supports direct max ratio ~1 up to q/T~10.

   Identified correct RMS target E_q<<phi^2 T log^C plus Gaussian max; finite scaling stable.

   Per-q E decomposition: D/(phi^2T) roughly constant, E spread over ~phi/2 shifts.

   Found D_q dominated by zero-pair diagonal with trivial zero-count bound phi²T log²; cross interference remains.

   Dense logx D_cross probe: interference oscillates +/-0.4D; Ddiag baseline.

   Dense logx E/D ratio probe; logx>=10 O(1), logx5 inflated.

   Decomposed C_q by character offset; spread over many offsets.

   Verified RMS target and Gaussian ratio in short-height q>>T cached scan.

   Truncation probe: |xi|<=1-2 captures D/E/C; truncation viable for proof.

   Distance decomposition of D/E; near pairs dominate, tail summable by Lorentzian.

   Dyadic distance shells show D≈Ddiag per shell and geometric decay.

   Shellwise Dcross <=10% Ddiag per shell.

   Dense logx shell probe: small-L shell norms can be >>D; asymptotic only at large L.

   Wide logx scan 5..1000: no larger resonances; logx0 coherent artifact.

   Empirical zero-density check supports Ddiag zero-count bound.

   Added AC2_PROOF_ARCHITECTURE.md consolidating reductions and remaining R1-R3.

   Negative result: positive L2-in-xi bound loses factor 44-86.

   Local Bernstein shell probe; promising local bound but short-L coherence huge.

   Sup_T probe: cumulative maximum attained at largest T in tested cases.

   Added MGF probe and explicit sub-Gaussian target (SG).

   Added Lean ac2_mgf_max_bound for sub-Gaussian maximum bridge.

   Local Bernstein at large L matches Ddiag within 7%, constant ~1.

   Frequency coincidence probe: exact repeats rare 1%, Dlong/Ddiag~1.024.

   Random-center local averages 20 samples; max 1.22 Ddiag.

   Recorded local-average proof attempt; average vs max gap isolated.

   Quantified absolute additive energy loss 41-156; phase cancellation required.

   Random large-logx sampling up to1e6 shows no resonances.

   Recorded proof attempts for maximal/local large-sieve and RMS inputs; obstruction isolated.

   Added AC2_INDEX.md.

   Lean-verified DFT autocorrelation bound ac2_autocorrelation_bound.

   Wrote quantitative Type III target and tool-loss analysis.

   Optimized shell kernel over L; max/Ddiag ~1.2, no resonance.

   Added Lean conditional endpoint algebra ac2_conditional_endpoint_bound.

   Shell maximization q47/53 ratios 1.155/1.132.

   Local Bernstein q47/53 confirms.

   Local Bernstein q53 shells 1-2,2-4 confirmed.

   Added Lean conditional pointwise AC2 bound ac2_conditional_pointwise_bound.

   Noted almost-periodic coherent ceiling 65-235 x Ddiag; huge-L Diophantine issue.

   Recorded Diophantine/equidistribution input needed for almost-periodic shell coherence.

   Wrote docs/paper/ac2_report.tex/pdf consolidating AC2 reductions, diagnostics, obstructions.
