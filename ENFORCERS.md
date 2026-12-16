# Numerical enforcers

Run every script from the repository root, e.g. `python scripts/verify_paper.py`.
Scripts live in `scripts/`; notes often refer to them by bare filename.

| script | enforces | output |
|---|---|---|
| `scripts/verify_paper.py` | master runner for `docs/paper/ff_goldbach_note.tex`: A Lambda identity, B FF-Lemmas 1-2, C FF-Lemma 3 partial sum, D F_3 exceptions, E FF orthogonality | `ALL CHECKS PASSED` (0.39606 vs 0.39610; 0.72470 vs 0.72481) |
| `scripts/verify_proofs.py` | exact transfer identities in F_3[t], n=5 (F1 mu^2, F3 S1, F4 S2, F5 twin S1/S2 with h=1) | `ALL PROOF IDENTITY CHECKS PASSED` |
| `scripts/verify_prop81.py` | steps of Prop. 8.1 (twin) in F_3[t]: parametrisation, inner sums, trivial count, exponent | `ALL PROP 8.1 CHECKS PASSED` |
| `scripts/bc_lemma_check.py` | boundary case of Cor. 6.1: slice decomposition `S=sum_D S_D`, Cor. 6.1 shape, trivial bounds, `delta_tilde<1`, `alpha>theta'/(1-theta')` (q=3, n=5,6) | `PASS: 9 boundary examples` |
| `scripts/twin_param_check.py` | Prop. 7.1 twin parameters: theta/theta'/alpha/eps/delta admissibility, `d0'<=(1-c')d`, thresholds `< 212000 p^2` | `ALL TWIN PARAMETER CHECKS PASSED` |
| `scripts/ff_lem12_check.py` | FF-Lemma 1 and 2 (q=3, deg<=8), including F=T | L1 0.39606 vs 0.39610; L2 0.72470 vs 0.72481; F=T 0.79161 vs 0.79221 |
| `scripts/qy_k_scaling_probe.py` | finite k-cutoff scaling of QY S2(K)/N plus Diag/Off ratios | K=5..40 Diag/N 130→196, Off/N 0→20 |
| `scripts/sl2_weighted_graph_probe.py` | constrained SL2 determinant graph h=2,K=15,B=40,U=V=5,Z=3 weighted parity | 31 vertices,0 edges/cycles, ratio0.183 |
| `scripts/sl2_determinant_graph_probe.py` | finite SL2 determinant-h matrix graph under elementary moves, box B=12 | 226 vertices,1 component,cycle rank143,boundary43% |
| `scripts/twin_typeii_homology_probe.py` | tensor incidence chain model [d]⊗[m] for determinant tuples; verifies parity trace = T3W and boundary test | mismatch0, ranks even88/odd82, boundary preserved0/512 |
| `scripts/farey_ramanujan_weight_probe.py` | Ramanujan weight stats Y=20k Q=161; max~2.6Q rms~.5Q | diagnostic |
| `scripts/twisted_mu_farey_error_probe.py` | exact Farey diagonal error A-D across Y=10k-40k | diagnostic |
| `scripts/twisted_mu_farey_moment_probe.py` | Farey-averaged second moment A(Q) Y=20k Q<=400; A/(Q²Y)~0.185 matches 18/pi^4 | diagnostic |
| `scripts/twisted_mu_exp_growing_q_probe.py` | FFT twisted-mu exponential sums Y=20k primes q<=997; max/sqrtY<=2.64 | diagnostic |
| `scripts/qy_smooth_k_probe.py` | QY tent-smoothed K cutoff N=40k/80k/160k | diagnostic |
| `scripts/qy_large_scaling_probe.py` | large-N QY main/residual scaling N=40k/80k | diagnostic |
| `scripts/qy_main_entry_probe.py` | entry-by-entry QY S contributions; a=77,91,119 each ~1/3 T3W, same sign | diagnostic |
| `scripts/qy_split_subspace_probe.py` | split QY matrix main S vs residual; main ~97-99% Qr, residual small | diagnostic |
| `scripts/qy_rank_scaling_probe.py` | QY eigenmode scaling N=10k/20k K<=320; persistent support a=77,91,119 | diagnostic |
| `scripts/qy_rank1_mode_probe.py` | dominant eigenmode analysis of QY matrix M=GG^T; top2 carry 99.78% Qr | diagnostic |
| `scripts/qy_matrix_operator_probe.py` | finite sign-preserving QY matrix M=GG^T over band divisors; norms/eigenvalues K=10..80 N=5000 | PSD, spectral radius 1.6e6→1.4e7, no negative modes |
| `scripts/qy_r_cauchy_probe.py` | finite sign-preserving r-Cauchy G(r), Qr_signed/abs and T3W^2/(R Qr) at N=10000 | QrSigned/Abs 0.026–0.072, ratio T3W²/(R Qr) 0.06–0.15 |
| `scripts/qy_offdiag_cancel_probe.py` | signed vs absolute offdiagonal QY at N=2000..16000 K=N^.4 | Signed/Abs=1.0000 (no cancellation), OffAbs/N~K/4 |
| `scripts/twisted_mu_exp_probe.py` | finite twisted μ exponential sums max_a/rms over primes q=5..37 at Y=5000 | max/sqrtY 0.42–1.48, far below sqrt(qY) |
| `scripts/t3w_dft_spectrum_probe.py` | exact FFT correlation DFT spectrum of T3W at N=4000,K=40 | direct=FFT=2201.50, spectral abs=47430, T3W/specabs=.046, low-freq energy tiny |
| `scripts/t3w_perk_cancellation_probe.py` | per-k vs across-k cancellation in T3W at N=6000, Kmax=160 | sum_t/sum|t_k| small (≤0.12), sum|t_k|/sum_a~0.3 |
| `scripts/t3w_scaling_probe.py` | signed T3W(N,N^theta) scaling N=1000..8000 for theta=0.4,0.48 | signed/N bounded/oscillatory, abs/N 4.8→13.1, Signed/Abs<=0.12 (near0 at N8000 θ.48) |
| `scripts/t3w_signed_truncation_probe.py` | direct signed T3W(N,K) vs absolute/full-k at N=4000 | Signed/Abs ~0.0016→0.13, /N grows 0→1.51 |
| `scripts/ac2_zero_probe.py` | finite q=1 Lorentzian pair-correlation sum from first 250 zeta zeros, cutoffs T=20..200 | F/T 0.05→1.12, F/(N logT)~0.33→0.54 |
| `scripts/z_goldbach_shift_probe.py` | FFT probe of k=1 growing-shift C(N)=Σ Λ(n)μ(N-n) up to 2e5 | rms(C)/√N ~3.0 across blocks; mean|C|/N decays ~N^-1/2 |
| `scripts/lww_qy_weight_probe.py` | finite cofactor grouping H_a(r),F_a(r) and weighted Cauchy ratios | 21 band a, 423 (a,r), max ratio0.8505<=1 |
| `scripts/lww_wn_embed_probe.py` | W on N=km-h with bands above Z=3; R_Z on d,ell; exact divisor expansion | mismatch4e-12, W(N)!=0 2381/9980, ratio0.303 |
| `scripts/lww_typeiii_divisor_embed.py` | embed W(m)=Σ c_q into Type II determinant sum; compare direct vs expanded, report max k*q | mismatch=0, expanded_terms=4911, max kq=9945 |
| `scripts/lww_divisor_expansion_check.py` | verify LWW W(n)=sum_{d|n} c_d divisor expansion for bands P1=[5,7],P2=[11,13,17,19]; truncation error R=1,2 | mismatches=0, avg errors 0.1741/0.0028 |
| `scripts/lww_structured_recovery_probe.py` | exact residue-average m_W/Wbar over P=385, variance and T3 weighted ratios | mean(Wbar)=1, var~15, weighted ratios table |
| `scripts/lww_w_recovery_probe.py` | finite LWW W rho-scan recovery probe on Type II determinant sum T3 at N=20000, K=50 | meanW, T3*W/T3, error/T3 table across rho |
| `scripts/s2_weight_bookkeeping.py` | S2 log-weight math: constant cumulative bound loses one log (N L^{1-A}), decaying t^-delta removes loss; small finite twin probe | symbolic plus N=50000 probe |
| `scripts/log_exponent_optimize.py` | compare transfer A* (>~2.5-3) with current fixed-form log exponents (Hughes 0.5/1, OpenAI c=delta/(6WA) tiny) | exponent shortfall table |
| `scripts/transfer_remainder_check.py` | Z transfer remainder/log-loss bookkeeping: `sum τ_3^2/φ` growth/fitted exponent, truncation tails, minimal finite `A*`, Goldbach/twin singular-series factors | fitted exponent 5.78 (safe C1=6), A*=4, min factors 1.0000 |
| `scripts/big_steps.py` | tensor-geometry attempt at Goldbach over Z, 8 steps (steps 1-7 asserted, step 8 OPEN) | `Checkable-step failures: 0`; step 5 verifies the `m<=X^{1/2-eps}` obstruction |
| `scripts/probe.py` | Li-Liu residual scale: 905 Goldbach pairs at N=30030, `Lambda_30030=0.432310239587548`, max ratio 0.2848 for N<=60000 | writes `data/probe_results.csv` |
| `scripts/a2_probe.py` | extended probe to N<=1e7 sampled + primorial-heavy (max 0.187) | see `docs/notes/NOTES.md` |
| `scripts/split_check.py` | identity (2.1); no unit self-negative for even N; `P_N=D_N+P_N^off` numerically | see `docs/notes/NOTES.md` sect. 6 |
| `scripts/gram_z.py` | real Z-side Gram matrix via Hurwitz zeta; harmonic spectrum, effective rank ~0.53 log N | see `docs/notes/NOTES.md` sect. 7 |
| `scripts/a1_ops.py` | finite-model operator norms P,D,K,T (Nystrom) | `||T||/Lambda_N = 0.81, 0.76, 0.99-1.00, 0.78` |
| `scripts/ff_gram.py`, `ff_classmass.py`, `ff_probe.py` | FF dictionary: class-mass identity, annulus Gram | see `docs/notes/FF_GRAM.md` |
| `scripts/znchars.py` | character group of (Z/N)^* for squarefree even N, odd characters | helper for `split_check`, `gram_z` |
| `scripts/smallff.py` | monic polynomial mu/Lambda/phi tables over F_p[t] (p=3,5) | helper for `ff_aoki_check`, `ff_universality` |
| `scripts/ff_aoki_check.py` | function-field analogue of Aoki's fixed-endpoint construction (F_3[t]): divisor identity `sum mu(k) deg k = -Lambda(m)`, `C_1 = n C_0`, `C_0(F;1)=0`, absolute-sum table and boundary second-moment/component tables | identity checks PASS; tables printed |
| `scripts/ff_universality.py` | boundary second moment and uncentered part across p=3,5 and multiple monic F | B/q^n, U/q^n O(1) table |
| `scripts/lemma_bc_probe.py` | Lemma BC gap diagnostics: counterexample, mu(kz) vs mu(z), exact prime-power recursion W(k)=sum A(k prod P^r), high-degree tail, direct linear-form slices and parameter-factor check | diagnostic printout |
| `scripts/lemma_bc_scaling.py` | scaling of restricted W(k) vs unrestricted A(k) across p=3,5 and multiple F; boundary slice/series decomposition | rms/q^d and c_eff tables |
| `scripts/lemma_bc_second_moment.py` | diagonal/off-diagonal decomposition of S2=sum_k W(k)^2 at boundary degree for p=3,5 | S2, diag, off normalized tables |
| `scripts/lemma_bc_offdiag_probe.py` | off-diagonal grouping by mu(k) sign and deg gcd(F-x1,F-x2) | per-modulus and gcd-degree contribution tables |
| `scripts/lemma_bc_offdiag_spectral.py` | S2/D vs random-sign null, singular-mode participation ratio and effective rank | spectral/null diagnostic table |
| `scripts/lemma_bc_verify.py` | exhaustive all-F small cases, sampled larger p/n, exponent scan for S2<=n^C D | finite verification tables |
| `scripts/discriminant_weil_probe.py` | Stickelberger identity and Weil/GX bound ratios for affine-box mu sums | mismatch count and bound-ratio table |
| `scripts/cohomology_newton_probe.py` | Newton-polytope normalized volumes of Disc(Q-h) and D=1 hyperelliptic cohomology comparison | Newton/Betti constant tables |
| `scripts/betti_variance_probe.py` | Newton base growth and exhaustive moments of S(Q) over monic Q | Newton/variance diagnostic tables |
| `scripts/spectrum_monodromy_probe.py` | additive Fourier spectrum of S(Q) and factorization-type vs S_d frequencies | Fourier/monodromy diagnostic tables |
| `scripts/uabs_probe.py` | exhaustive/randomized UABS search, weak-inequality checks, D/d and omega(k) outlier classification | ratio tables |
| `scripts/uabs_symmetry_probe.py` | tests translation/scaling/reciprocal symmetries for UABS architecture | symmetry check printout |
| `scripts/tadic_character_probe.py` | Plancherel probe of t-adic character coefficients and residue sums | RMS/max diagnostics |
| `scripts/pgroup_transform_probe.py` | U_L group structure, log test and scalar-line reciprocal identity | finite group/identity printout |
| `scripts/homology_incidence_probe.py` | order-complex Euler characteristic = mu(f), Betti ranks for open divisor intervals and small h-boxes | Euler/Betti printout |
| `scripts/z_homology_probe.py` | integer parallel: reduced Euler characteristic Δ(P_n)=μ(n) n=2..500 and prime-suspension μ(pn)=-μ(n) checks (0 mismatches) | `mismatches=0` and chain counts |
| `scripts/affine_divisor_probe.py` | verifies affine-fibration/divisor-cutoff recursion for D>=d/2 | identity checks |
| `scripts/ss_parameter_scan.py` | SS22 Thm4.5 q-condition vs middle-range coverage parameter scan | coverage/failure table |
| `lean/OAI/NumberTheory/TwoPoint/Basic.lean` | Lean 4.30 local check (Mathlib at /d/lean/mathlib4): Liouville affine dilation/ordered identities, `LiouvilleLogSaving` statement | `lake env lean` exits 0 |
| `scripts/ac2_dirichlet_family_probe.py` | finite real-character Dirichlet family mod 8,12,24, T<=60; weighted pair-correlation F_{q,a}(x,T) | large-x max/(phi T)~1.0-1.8, max/avg~1.2-1.7 |
| `scripts/ac2_complex_char_probe.py` | finite all-character prime moduli q=5,7,11, T=30; weighted F_{q,a}(x,T) | log x=0 max/avg up to 8.95; log x=10,100 ratio 1.2-1.8 |
| `scripts/ac2_principal_real_probe.py` | principal/real/complex F decomposition q5/7/11; principal tiny, complex dominates | diagnostic |
| `scripts/ac2_offdiag_q_average_probe.py` | q=5..13 offdiag K energy probe; ratios <=.162 | diagnostic |
| `scripts/rmt_cue_kernel_probe.py` | CUE surrogate normalization of K_off for q=11 T=30 | diagnostic |
| `scripts/nonabelian_heisenberg_parseval_probe.py` | finite Heisenberg H3 nonabelian Plancherel/Parseval probe | verified |
| `scripts/ac2_ratio_l2_probe.py` | ||A_non||2 and K Frobenius norm probe; K norm~T²log² | diagnostic |
| `scripts/ac2_ratio_T_scaling_probe.py` | A_s nonprincipal T-scaling q5/7/11 T10..30; max/T O1, max/(T logqT)<=.44 | diagnostic |
| `scripts/ac2_ratio_s_profile_probe.py` | ratio coefficients A_s by order; nonprincipal ~T scale | diagnostic |
| `scripts/ac2_ratio_character_probe.py` | ratio-character Fourier decomposition A_s; max_a vs sqrt(phi)||A||2 | diagnostic |
| `scripts/ac2_zero_repulsion_probe.py` | Dirichlet L zero gaps q=5,7,11 T<=30 | diagnostic |
| `scripts/ac2_multiscale_probe.py` | AC2 dyadic/FEJ/Gauss window max probe q=11 T<=30 | diagnostic |
| `scripts/ac2_complex_logx_scan.py` | finite q=11,T=30 scan over 104 log x values | only log x=0 has ratio 8.95; sampled log x>=2 ratio 1.2-1.8 up to 1000 |
| `scripts/twin_circle_rational_probe.py` | finite rational Fourier probe of F_K,G=A*W at N=3000,K=40,h=2 | major q<=20 max|Fhat|=0.273 l1; minor random q rms|Fhat|=143.1 |
| `scripts/numeric_utils.py` | shared integer sieve helper (`sieve_mu_lam_spf`, `sieve_mu`) used by finite probes | helper module (no standalone test) |
| `scripts/lww_finite_model.py` | shared finite LWW/Type-II model `build_FG` used by `t3w_dft_spectrum_probe` and `twin_circle_rational_probe` | helper module (no standalone test) |
| `scripts/ff_boundary_test.py` | boundary-case Cor. 6.1 diagnostic over F_3[t] | random/sample boundary sums vs q^d |
| `scripts/fine6006.py` | fine-grid finite-model norm probe at N=6006 (T,dt configurable) | prints ||P||,||T||/Lambda_N |
| `scripts/settle6006.py` | accurate K-tail finite-model probe at N=6006 | ratio ~1.017 +/-0.003 on default grid |
| `scripts/number_field_goldbach_probe.py` | finite evidence for Gaussian/Eisenstein Goldbach and twin local obstructions; excludes small-norm primes to expose norm-2 residue class | Z[i] 144 inadmissible failures/0 admissible; 0 inadmissible twin large pairs; Z[w] 0 failures |
| `lean/Goldbach/Deterministic.lean` | Lean 4.36/Mathlib abstract incidence model: `S2=Σ_{x,y}w_xw_yK`, `S2=D+OffPair`, sign orthogonality, random-sign expectation, `(AB-star)⇒S2≤C D` | `lake env lean` exits 0 |
| `lean/Goldbach/PaperSkeleton.lean` | Lean 4.36 transfer positivity, QY parameterization, determinant gcd split, exact-degree factor 112 | `lake env lean` exits 0 |
| `lean/Goldbach/Arguments.lean` | Lean 4.36 Goldbach/twin conditional chains, rational exponent saving, machine-checked residual counts 4515 | `lake env lean` exits 0 |
| `lean/Goldbach/GaloisResults.lean` | Lean 4.36 abelian conjugacy obstruction and rational arithmetic for exact-degree/gcd overlap route (`R=112`, gcd saving `29/100` gives `R=100.98`, threshold check) | `lake env lean` exits 0 |
| `lean/Goldbach/CohomologyFrobenius.lean` | Lean 4.36 twisted Euler-product/crosscut, twisted shift eigenvalue, `D T_p = p T_p D`, and `T_p^2=0` squarefree exterior identities | `lake env lean` exits 0 |
| `lean/Goldbach/FullClaims.lean` | Lean 4.36 rational-arithmetic claims for `R=112`, required gcd `29/100`, `R=101` insufficient / `R=100.98` sufficient | `lake env lean` exits 0 |
| `scripts/ff_family_complex_probe.py` | finite slice chain/homology/Euler and coprime-complex compression tables on F_3[t],F_5[t] | F3 avg chain/hom~8, |Euler|/abs 0.024-0.037; coprime avg chain/hom~2.5; F5 chain/hom~3, |Euler|/abs 0.03-0.12 |
| `scripts/ff_cross_differential_probe.py` | toy non-topological two-fiber chain map φ on actual F3 order complexes; checks chain-map and d²=0 | direct homology (0,1,1) -> cross homology (0,0,0), Euler preserved 0; toy only |
| `scripts/ff_fiber_matching_probe.py` | finite arithmetic matching probe for squarefree fiber homology classes: arbitrary vs gcd-graph pairing | F3 d<=5,D<=3 gcd extra2-12; monomial-graph extra0-2; best fixed monomial shift extra0-8 |
| `scripts/ff_coeff_fourier_probe.py` | coefficient-space translation/Fourier probe: Betti-rank variation under h->h+c and DFT support of Euler trace | F3 Q=t4,D2: 14/27 translation pairs change Betti rank; DFT all 9 frequencies nonzero |
| `scripts/ff_two_fiber_mv_probe.py` | finite two-fiber common-divisor intersection probe; checks every nonempty intersection is cone with apex gcd | F3[t]: 9/36 pairs Q=t3,D2 have nonconstant gcd, all cone/reduced homology0 |
| `scripts/ff_cech_mv_probe.py` | finite exact Cech resolution of divisor cover for C(Q); reports homology rank and chain expansion factor 2^m-1 | exact Euler S(Q), homology rank=#squarefree, chain factor explodes up to1135 on F3 degree<=3 |
| `scripts/ff_glued_complex_probe.py` | finite test of naive glued family poset `(h,d)` vs Mobius slice trace, F_3[t] | checked 9 cases, mismatches 7: naive gluing does not preserve Euler trace |
| `scripts/ff_witt_utils.py` | shared t-adic/Witt scalar-line `compute_B` helper | helper module (no standalone test) |
| `scripts/ff_witt_fourth_probe.py` | finite fourth-moment/kurtosis/max-RMS probe for B_L | p3 max/rms 1.2-2.25, kurtosis 1.5-3.3, tails small; p5 max/rms 1.1-2.2 |
| `scripts/ff_witt_conductor_probe.py` | finite conductor-stratification probe for t-adic/Witt layer `B(u)`, coset average over `K_L`, exact-conductor-L residual | p3 L=3 condL/rmsB~0.97-1.0; p3 L=4 ~0.78-0.91; p5 L=3 ~0.995-0.999; high conductor dominates |
| `scripts/general_ufd_local_complex_probe.py` | finite local-complex extension to multivariate `F_3[x,y]` degree<=2 (UFD, non-PID); normalised factorisation and Euler identity | 132132 (f,k) pairs, mismatches=0 |
| `scripts/elliptic_class_character_probe.py` | finite class-group character Hecke/Mobius and Fourier inversion probe on affine elliptic curve E/F5 (Cl(A)=C9) | 27 twisted identity checks, 0 failures; Parseval diff 3.6e-15 |
| `scripts/elliptic_affine_ideal_probe.py` | finite affine elliptic curve ideal-zeta/Mobius probe over F_5: closed-point counts, zeta=P_E/(1-pT), Mobius coefficients and direct squarefree counts | zeta equality through degree 6 True; b1=-8,b2=19 match; #E(F5)=9 |
| `scripts/elliptic_curve_machinery_probe.py` | finite elliptic-curve Frobenius/Hasse checks: all nonsingular short Weierstrass over F_3,F_5,F_7 | checked 68 curves, failures=0 (Hasse, H^1 root weight, trace formula) |
| `scripts/ff_coprime_uabs_probe.py` | finite Coprime-UABS ratios for all Q,k,D in F3[t] deg<=4 and F5[t] deg<=3 | F3 max ratios 1.33-1.73; F5 2.24-3.20; no finite counterexample |
| `scripts/ff_braid_sign_betti_probe.py` | Orlik–Solomon sign-isotypic Betti for full braid config d=2..5; Hilbert dims correct, all sign Betti 0 | finite diagnostic |
| `scripts/ff_actual_R_betti_probe.py` | actual U2 Betti h_c2=C(d-2,2)+1_{d odd}, h_c3=1_{d odd}, d=3..8 | formulas pass |
| `scripts/ff_trace_prime_scan_probe.py` | p=5,7 d<=7 D<=3 normalized trace scan; max 2.646 | diagnostic |
| `scripts/ff_trace_extensions_generic_probe.py` | p=3 d=5 D=2 extension traces n=1..5 sparse/generic Q | sequences 3..243 and 5..725 |
| `scripts/ff_trace_extensions_D3_probe.py` | d=6 D=3 p=3 extension traces -6,72,-702 | diagnostic |
| `scripts/ff_trace_p5n3_D3.c` | C p=5 F125 generic D=3 probe | compiled/run |
| `scripts/ff_D4_monodromy_model_probe.py` | abstract S5 standard-rep D4,d6 reflection model; 5 reflections rank4 invariants0 | pass |
| `scripts/ff_trace_D4_d7_p2_n5.c` | OpenMP C p=2 F32 D=4,d=7 trace S4=0 | compiled/run |
| `scripts/ff_trace_D4_d6_p5_n1.c` | C p=5 F5 d=6 D=4 S4=25 | run |
| `scripts/ff_trace_D4_d6_p5_n2.c` | C p=5 F25 d=6 D=4 S4=625 | run |
| `scripts/ff_trace_D4_d7_p3_n1..4.c` | C p=3 F3..F81 d=7 D=4 traces all 0 | run |
| `scripts/ff_trace_D3_d7_p2_n6.c` | C p=2 F64 D3,d7 trace S3=704 | run |
| `scripts/ff_trace_D3_d7_p2_n8.c` | C p=2 F256 D3,d7 trace -7424 | run |
| `scripts/ff_trace_D3_d8_p3_n1..5.c` | C p=3 F3..F243 D3,d8 traces -6,-6,135,1494,-7236 | run |
| `scripts/ff_cross_allk_probe.py` | all squarefree k degree e check S2=diag+cross; p3 n4..6 | diagnostic |
| `scripts/ff_tchar_probe.py` | finite-field character-twist TChar probe; max|C|/p^{n/2}<=1.32; T_F scales O1 | diagnostic pass |
| `scripts/ff_gcd_saving_probe.py` | random F3 long-divisor gcd probe: required 0.29n=55, observed max14/min0 | diagnostic |
| `scripts/ff_newton_slope_probe.py` | p-adic Newton polygons of known slice char polys | diagnostic |
| `scripts/ff_trace_D4_d8_p3_n1..4.c` | C p=3 F3..F81 D4,d8 traces 9,117,-243,19521 | run |
| `scripts/ff_trace_D3_d7_p2_n9.c` | C p=2 F512 D3,d7 trace -2560 | run |
| `scripts/ff_trace_D3_d7_p2_n7.c` | C p=2 F128 D3,d7 trace S3=-1664 | run |
| `scripts/ff_trace_D4_d7_p2_n7.c` | OpenMP C p=2 F128 D4,d7 trace S7=0 | run |
| `scripts/ff_trace_D4_d7_p5_n1.c` | C p=5 F5 D4,d7 trace -25 | run |
| `scripts/ff_trace_D4_d7_p5_n2.c` | C p=5 F25 D4,d7 trace 625 | run |
| `scripts/ff_trace_D4_d7_p2_n6.c` | OpenMP C p=2 F64 D=4,d=7 trace S4=-12288 | compiled/run |
| `scripts/ff_trace_D4_d7_probe.py` | p=2,d=7,D=4 extension traces 0,0,192,0 | pass |
| `scripts/ff_trace_p5n4_D3_random.c` | OpenMP C p=5 F625 rank-4 completion S3=-1250 | compiled/run (20 cores) |
| `scripts/ff_trace_p5n3_D3_random.c` | C p=5 F125 random-high D=3 probe S3=0 | compiled/run |
| `scripts/ff_trace_p7n3_random.c` | C p=7 F343 random-high D=2 probe S2=57 | compiled/run |
| `scripts/ff_trace_p3n4_D3.c` | C probe generic Q=t6+t5 over F_{3^4}, D=3 S3=648 | compiled/run |
| `scripts/ff_trace_p7n3_generic.c` | C probe p=7 generic Q=t5+t4 D2 F343 (data likely bad Q) | compiled/run |
| `scripts/ff_trace_p3n6.c` | C probe generic Q=t5+t4 over F_{3^6}, S2=-1387 | compiled/run via WSL gcc |
| `scripts/ff_trace_p7n3.c` | C finite-field probe S_2 over F_343 =57 | compiled/run via WSL gcc |
| `scripts/ff_trace_extensions_probe.py` | extension-field S_2 traces p=2 n<=5, p=3 n<=3, p=7 n<=2 | sequences computed |
| `scripts/ff_node_trace_test_probe.py` | d=5 D=2 rational node count vs S_2; naively falsified at p=7 | diagnostic pass |
| `scripts/ff_trace_scaling_probe.py` | larger finite-field trace scaling p=2 d<=8, p=3 d<=7; normalized |S|/p^(D/2)<=1.732 | diagnostic pass |
| `scripts/ff_trace_vs_betti_probe.py` | finite-field trace |S_D| versus C(d-2,D)q^{D/2} ratios small q,d | diagnostic |
| `scripts/ff_slice_betti_formula_probe.py` | checks inductive formula h_c^D(U_D)=C(d-2,D), d<=9 | identities pass |
| `scripts/ff_U3_betti_probe.py` | checks h_c^3(U3)=C(d-2,3)=C(d-1,3)-C(d-2,2), d=4..9 | pass |
| `scripts/ff_p3_d6_node_monodromy_probe.py` | numerical p3 monodromy on d=6 six-node subspace; 6 branches+3 sign flips, rank6, invariants0 | pass |
| `scripts/ff_p3_d5_node_monodromy_probe.py` | numerical signed-permutation p3 monodromy on d=5 node subspace; invariants 0, det -1 | pass |
| `scripts/ff_p3_d5_special_values_probe.py` | explicit d=5 D=3 exceptional t values: 2 (4), 2 (3,2), distinct | symbolic pass |
| `scripts/ff_p3_monodromy_d4_probe.py` | d=4 p3 monodromy: unique exceptional value, scalar lambda!=1 => invariants0 | logic/arithmetic pass |
| `scripts/ff_corrected_exterior_probe.py` | corrected W=Lambda2(+line) dimensions and B_m invariants, d=3..8 | invW always1 |
| `scripts/ff_gassner_pure_probe.py` | pure-braid Gassner t=-1 invariants for V and Lambda^2, m=3..6 | pure inv dim 1 |
| `scripts/ff_burau_exterior_probe.py` | exterior powers of reduced Burau t=-1 invariants pattern (n-k even ->1) | checked n<=6,k<=3 |
| `scripts/ff_burau_monodromy_probe.py` | reduced Burau t=-1 horizontal invariant dims for D=2, m=2..8 | pattern 1 even m, 0 odd |
| `scripts/ff_alternating_strata_probe.py` | verify alternating codim-stratum sum A(D)=C(d-2,D); middle remains exponential | identity verified |
| `scripts/ff_high_D_vanishing_probe.py` | finite check S_{d-1}=0 for (q,d)=(3,3),(3,4),(5,3) | all zero |
| `scripts/ff_slice_D4_count_probe.py` | D=4,d=6 codim-4 partition counts with root symmetry; total C(5,4)=5 | pass |
| `scripts/ff_slice_codim_count_probe.py` | symbolic/combinatorial D=1,2,3 codim-D stratum counts C(d-1,D) | identities pass d=3..9 |
| `scripts/ff_slice3_special_values_probe.py` | finite-field D=3 exceptional projection values classified by worse root clusters d=4,5 | finite diagnostic |
| `scripts/ff_slice_vanishing_rank_probe.py` | symbolic D=2 discriminant parameterization degrees and exact total rank C(d-1,2), d=3..6 | conditions pass |
| `scripts/ff_slice_partition_strata_probe.py` | finite-field D=2 critical points classified by root-multiplicity partition; all observed patterns singular partitions | finite diagnostic |
| `scripts/ff_slice_strata_probe.py` | symbolic D=2 critical-value resultant degree d(d-2) for d=3..5 | 3,8,15 pass |
| `scripts/ff_slice_projection_probe.py` | symbolic degree of Disc in each coefficient (d-1 for c0, d for i>=1), d<=5 | conditions pass for d=2..5 |
| `scripts/ff_discriminant_degree_probe.py` | symbolic check of discriminant degree in c0 (d-1) and (c0,c1) (<=2d-2), d<=5 | conditions pass for d=2..5 |
| `scripts/ff_local_complex_probe.py` | finite verification of coprime-restricted local complex `C(f;k)` Euler/homology on F_3[t],F_5[t] (`1926` pairs) | `p=3 maxdeg=3: 1120 pairs, mismatches=0; p=5 maxdeg=2: 806 pairs, mismatches=0` |
| `lean/Goldbach/FFLocalComplex.lean` | Lean 4.36 Euler characteristic of coprime-restricted local complex `C(f;k)`; acyclic bad primes and `(-1)^omega` squarefree-coprime sign | `lake env lean` exits 0 |
| `lean/Goldbach/FFInventedCohomology.lean` | Lean 4.36 multiplicative-character orthogonality and Fourier inversion on finite abelian groups; scalar-line sum identity for invented FF/Witt layer | `lake env lean` exits 0 |
| `scripts/elliptic_utils.py` | shared affine point enumeration helper for elliptic-curve diagnostics | helper module (no standalone test) |
| `scripts/ac2_uniform_probe.py` | uniform finite AC2 diagnostic over all q<=Qmax (all phi(q) chars, prime/composite), T<=100; default Qmax=10; run Qmax=12 T=100: max/(phiT)<=1.521, offdiag ratio<=0.028 | finite diagnostic pass |
| `scripts/ac2_primitive_probe.py` | primitive-conductor cached AC2 with sharp/Fejer/Gauss windows; q<=20 T=100 (127 chars ->80 primitive, 2 min) and q<=11 T=200 (26 primitive, 1.8 min); normalized max/offdiag decay with T | finite diagnostic pass |
| `scripts/ac2_qgrowth_baseline.py` | actual vs Poisson/CUE baseline q=19,23,29,31 T=100; sharp offdiag actual .091-.204 (logx10), .145-.267 (logx100) tracks random q^2/T growth | finite diagnostic pass |
| `scripts/ac2_qgrowth_baseline.py` | extended with zero caching + F moments (F2,F4,max/RMS,Anon); q=29,31,37,41,43 Tmax110 T=100 dense logx: actual max/(phiT)<=1.88, F2~1.22-1.27, F4~1.65-1.82, max below CUE/Poisson; finite diagnostic pass |
| `scripts/ac2_moment_analysis.py` | cached-zero F_a fluctuation/extreme analysis q=29..43 T=100; maxdev/RMS~1.85-3.32, kurtosis avg2.75, maxdev/GaussExt~0.90; fourth-moment envelope has phi^{1/4} loss | finite diagnostic pass |
| `scripts/ac2_a_norm_summary.py` | cached E_q/(phi T^2) summary q=29..53 T=25..100; T=100 avg 1.47-2.02 max 3.40; decreases with T | finite diagnostic pass |
| `lean/Goldbach/AC2RatioBound.lean` | finite Cauchy plus new deterministic `ac2_deviation_normSq_le_sum` (second-moment-to-max) | lake env lean exits 0 |
| `scripts/ac2_emoment_decomposition.py` | decomposes E_q=D_q+C_q for cached q=29..53 T=25..100; T=100 D_norm~0.77, C_norm~0.70-1.25, C/D~0.9-1.6 | finite diagnostic pass |
| `scripts/ac2_shift_profile.py` | shift/order profile q=29..53 T=100; D_s uniform ~0.02, D_norm~1.8 phi/T, E_norm~3.9 phi/T; no low-order dominance | finite diagnostic pass |
| `scripts/ac2_moment_tail_probe.py` | cached q=29..53 T=100 high moments r<=6; logx25 outliers m4 up to8.41, m12 1e6, maxdev/RMS up to4.40; no Gaussian tail | finite diagnostic pass |
| `scripts/ac2_outlier_probe.py` | outlier residue decomposition q=43,47,53 T=100 logx25/100; top5 char-pair <10% D, shift phase alignment dominant, nearby zero pairs carry most |D| | finite diagnostic pass |
| `scripts/ac2_phase_envelope_probe.py` | dense-logx envelope q=43,47,53 T=100; logx5 coherent max 2.4-2.57/L1~3; logx>=10 max<=2.28, maxdev/L1<=0.79 | finite diagnostic pass |
| `scripts/ac2_a_norm_summary.py` | now reports L1_norm too; q=29..53 T=25..100 L1/(phiT) decreases 2.0-2.1->1.06-1.25, <=sqrt(E_norm) | finite diagnostic pass |
| `lean/Goldbach/AC2RatioBound.lean` | added deterministic triangle bound `ac2_ratio_l1_bound` | lake env lean exits 0 |
| `scripts/ac2_dft_structure_probe.py` | DFT phase/autocorr structure q=43,47,53 T=100; Hermitian exact, L1/L2 random-like, phase coherence .54 at logx25 vs .04-.13 logx100 | finite diagnostic pass |
| `scripts/ac2_autocorr_bound_probe.py` | autocorr DFT bound maxdev<=sqrt(sum|R_h|); cached q=29..53 T=25..100 maxdev/bound~0.9-1.0, sum|R_h|/(phi^2T^2)<=1.29 | finite diagnostic pass |
| `scripts/ac2_autocorr_decomp.py` | autocorr diag/cross decomposition q=43,47,53 T=100; cross i!=j 78-93%, lags<=10 33-64% | finite diagnostic pass |
| `scripts/ac2_avg_autocorr_probe.py` | averaged-over-moduli S_q probe q=29..53 T=25..100; S_avg_norm .29-1.37, agg bound matches maxdev within ~10-40% | finite diagnostic pass |
| `lean/Goldbach/AC2RatioBound.lean` | added deterministic averaged-moduli Cauchy step `ac2_summed_maxdev_bound` | lake env lean exits 0 |
| `scripts/ac2_shift_max_probe.py` | pointwise max_s |A_s|/(Tlog(qT)) cached q=29..53; avg .28-.60, max 1.04, decreases T | finite diagnostic pass |
| `scripts/ac2_shift_gaussian_probe.py` | shift |A_s|^2/D_s stats q=29..53 T=100; max/√(2logφ) 0.78-1.22, avg ratio 1.5-3 | finite diagnostic pass |
| `scripts/ac2_short_height_probe.py` | T=5..100, q=29..53 short-height probe; E_norm grows ~phi/T, D_s/T2 up to18, S_norm ~1-3.6, max |A_s|/(Tlog)<=1.74 | finite diagnostic pass |
| `scripts/ac2_shift_window_probe.py` | sharp/Fejer/Gauss A_s pointwise scan q=43,47,53 T=100 dense logx; sharp max|A_s|/(Tlog)<=0.781 | finite diagnostic pass |
| `scripts/ac2_gram_psd_probe.py` | verified K Hermitian PSD (Herm err ~1e-16), full rank eff ~55-60%, trace/(phiT)~1.1 | finite diagnostic pass |
| `scripts/ac2_fourier_factor_probe.py` | Fourier factorization Kij=int e^{-2|xi|} A_i conj A_j; quadrature err ~1e-3; |xi|<=1 captures maxdev within 5%, |xi|<=2 exact | finite diagnostic pass |
| `scripts/ac2_fourier_autocorr_probe.py` | fixed-xi C_s/E ratio q=43,47,53 T=100; max|C|/E .51-.63, max|C|/(√φE) .07-.10, ∫|C| vs actual loss 2-3 | finite diagnostic pass |
| `scripts/ac2_fourier_ibp_probe.py` | Fourier IBP diagnostic q=43,47,53 T=100; signed/abs ratio .28-.40, derivative/abs ~60-85 | finite diagnostic pass |
| `scripts/ac2_short_height_gaussian_probe.py` | short-height Gaussian ratio maxdev/(sqrt(2log phi) RMS) q=29..53 T=5..100; avg .9-1.3, max 1.0-2.0 | finite diagnostic pass |
| `scripts/ac2_rms_target_probe.py` | E_q/(phi^2 T) q=29..53 T=25..100; avg 3.3-5.2 max7.1; Gaussian envelope tracks maxdev within 1-2x | finite diagnostic pass |
| `scripts/ac2_rms_decomp_probe.py` | per-q E/(phi^2T) 2.9-6.5, D/(phi^2T) 1.8-2.3 constant, C 0.9-4.4, effective shifts ~phi/2 | finite diagnostic pass |
| `scripts/ac2_d_energy_probe.py` | D_q vs positive zero-pair diagonal q=43,47,53 T=100; Ddiag/D 0.83-1.04, zero-count bound Ddiag<<phi^2 T log^2 | finite diagnostic pass |
| `scripts/ac2_dcross_probe.py` | dense logx D_cross probe q=43,47,53 T=100; Dcross/D -0.44..+0.36, large-logx mostly smaller | finite diagnostic pass |
| `scripts/ac2_ed_ratio_probe.py` | dense logx E/D, C/D q=43,47,53 T=100; logx5 E/D 6.6-9.7, logx>=10 1.38-3.30 | finite diagnostic pass |
| `scripts/ac2_c_interference_probe.py` | C_q offset decomposition q=43,47,53 T=100; top1 4-7%, top5 18-32%, eff d ~25-39 | finite diagnostic pass |
| `scripts/ac2_rms_short_probe.py` | short-height E/(phi^2T) q=29..53 T=5..100; avg1.4-5.1 max10.1, maxdev/G avg .92-1.30 | finite diagnostic pass |
| `scripts/ac2_fourier_truncation_probe.py` | Fourier truncation of D,E,C q=43,47,53 T=100; |xi|<=1 within few%, |xi|<=2 <1% error | finite diagnostic pass |
| `scripts/ac2_distance_decomp_probe.py` | zero-distance decomposition q=43,47,53 T=100; d<=2 captures 76-89% D, 55-99% E; d<=4 93-99% D | finite diagnostic pass |
| `scripts/ac2_dyadic_distance_probe.py` | dyadic shells q=43,47,53 T=100; D≈Ddiag shell-by-shell, geometric decay ~4 per doubling, near d<=2 ~80% | finite diagnostic pass |
| `scripts/ac2_dyadic_distance_probe.py` | now reports shellwise Dcross; |Dcross|/Ddiag <=0.096 for d<=32 (logx25), <=0.044 (logx100) | finite diagnostic pass |
| `scripts/ac2_dyadic_distance_probe.py` | dense logx shell probe; small L coherent shell norms >> full D, large L>=25 shell ratio <=0.1 | finite diagnostic pass |
| `scripts/ac2_logx_resonance_probe.py` | logx 5..1000 grid q=43,47,53 T=100; max maxdev/(phiT)<=1.31, avg .53-.55, no larger resonance; logx0 coherent artifact | finite diagnostic pass |
| `scripts/ac2_zero_density_check.py` | empirical zero density q=29..53 T=100; max2 zeros/unit interval, avg1.03-1.05, <<log(qT) | finite diagnostic pass |
| `docs/notes/AC2_PROOF_ARCHITECTURE.md` | consolidated proven reductions, finite evidence, remaining R1-R3 targets | documentation pass |
| `scripts/ac2_fourier_l2_bound_probe.py` | positive L2-in-xi E bound q=43,47,53 T=100; bound/E 44-86, too lossy | finite diagnostic pass |
| `scripts/ac2_bernstein_shell_probe.py` | local Bernstein test q=43 T=100; max/(b*local)<=3.01, but avg L<=20 ~10x Ddiag, max/Ddiag up to235 | finite diagnostic pass |
| `scripts/ac2_sup_T_probe.py` | T' cumulative max q=43,47,53 T=100; cumulative max attained at T'=100 in all cases | finite diagnostic pass |
| `scripts/ac2_mgf_probe.py` | empirical MGF proxy logMGF/t^2 q=43,47,53 T=5,25,100; range .39-1.54, maxZ 2.8-5.5 | finite diagnostic pass |
| `lean/Goldbach/AC2RatioBound.lean` | added deterministic `ac2_mgf_max_bound` (MGF bound implies z_a <= (log N + C t^2)/t) | lake env lean exits 0 |
| `scripts/ac2_local_bernstein_longL.py` | local Bernstein at L centers up to1e5 q43; max/(b*localavg)<=1.031, localavg/Ddiag .965-1.072 | finite diagnostic pass |
| `scripts/ac2_frequency_coincidence_probe.py` | per-pair frequency duplicates q43 T100; ~1% repeated mult2, Dlong/Ddiag 1.024-1.025 | finite diagnostic pass |
| `scripts/ac2_local_bernstein_longL.py` | extended --nrandom; 20 centers q43 shells; worst localavg/Ddiag 1.222, Bernstein<=1.068 | finite diagnostic pass |
| `docs/notes/AC2_LOCAL_AVG_PROOF_ATTEMPT.md` | records local-average expansion, abs additive energy blowup, and average-vs-max large-sieve obstruction | documentation pass |
| `scripts/ac2_additive_energy_probe.py` | absolute additive energy shell bound q43; Wabs/Ddiag 41-156, too big | finite diagnostic pass |
| `scripts/ac2_random_large_logx_probe.py` | random logx in [5,1e6] q=43,47,53 T=100; max maxdev/(phiT)<=.790, avg~.50, no high resonance | finite diagnostic pass |
| `docs/notes/AC2_LARGE_SIEVE_ATTEMPT.md` | attempted proof of maximal/local large-sieve + RMS inputs; documents frequency-separation failure, average-vs-max, additive-energy losses, explicit-formula Type III return | documentation pass |
| `docs/notes/AC2_INDEX.md` | index of AC2 notes, targets, diagnostics, negative attempts | documentation pass |
| `lean/Goldbach/AC2RatioBound.lean` | added Lean `ac2_autocorrelation_bound` (DFT autocorrelation bound for unit character z) | lake env lean exits 0 |
| `docs/notes/AC2_TYPE_III_QUANTITATIVE.md` | explicit-formula reduction and quantitative TIII-RMS target; documents losses of large sieve/Kuznetsov/Vaughan/etc | documentation pass |
| `scripts/ac2_shell_maximize_probe.py` | numerical shell maximization q43 T100 L<=1e4; maxD/Ddiag 1.189/1.203 for shells .5-1/1-2 | finite diagnostic pass |
| `lean/Goldbach/AC2RatioBound.lean` | added `ac2_conditional_endpoint_bound` (final RMS+MGF parameter algebra M<=NTX) | lake env lean exits 0 |
| `scripts/ac2_shell_maximize_probe.py` | q47,53 shell .5-1 maxD/Ddiag 1.155,1.132 decreasing with q | finite diagnostic pass |
| `scripts/ac2_local_bernstein_longL.py` | q47,53 shell .5-1 large-L centers; Bernstein<=1.041, localavg/Ddiag .969-1.072 | finite diagnostic pass |
| `scripts/ac2_local_bernstein_longL.py` | q53 shells 1-2 and 2-4 large-L centers; Bernstein <=0.524/0.256, localavg/Ddiag .935-1.086 | finite diagnostic pass |
| `lean/Goldbach/AC2RatioBound.lean` | added `ac2_conditional_pointwise_bound` (RMS+MGF+parameter -> per-a normSq <= (NTX)^2) | lake env lean exits 0 |
| `scripts/ac2_almost_periodic_probe.py` | coherent almost-periodic ceiling q43 T100; Dcoh/Ddiag 65-235; finite-L scans cannot rule out huge-L alignments | finite diagnostic pass |
| `docs/notes/AC2_DIOPHANTINE_INPUT.md` | records Diophantine/equidistribution input needed to control almost-periodic shell coherence; x^eps room insufficient without it | documentation pass |
