# Next steps (current ledger, 2026-12-15)

Status: function-field Goldbach is proved unconditionally asymptotically
(q=p^E>Q0, E>=3) and the exact q>75353 p^2 threshold is conditional on the
recorded Lemma BC boundary estimate (4515 residual fields); twin primes hold
for q>212000 p^2. See docs/paper/ff_goldbach_note.pdf and goldbach_full.pdf.
Z-side state in Z_PROGRAMME.md and LITERATURE_2026.md.

Open items (Z side):
1. **Linear forms in mu / twisted EH_mu over Z** -- the remaining input for the
   Huang--Li/Cantarini route.  Open two-point correlation (Chowla/Lambda*mu type).
   Pair-correlation of Dirichlet L zeros does not give it.  The OpenAI/Lichtman
   fixed-shift method cannot be made uniform in growing shift/modulus: its A>=1000
   threshold is structural (docs/notes/OPENAI_THRESHOLD.md).  NEW (LITERATURE_2026
   sec. 6): Lu--Wang--Wu (arXiv:2610.20242v2) prove unconditionally
   sum_{p<=x} mu(p+2) = o(pi(x)) (equivalently fixed-shift Lambda x mu); Hughes
   (arXiv:2612.15815v1) gives fixed-form quantitative x L^{-1/2+eta} (and
   x L^{-1+eta} for two Mobius-type factors, amplifier/tensor, bypassing W).
   Next target: arbitrary log powers x/log^A x, growing shift/modulus/AP,
   max_a and k-sum.  LWW_ASSESSMENT also records the fixed-form normalization
   obstruction and the backward-shift orientation obstruction mu(N-p).
2. **Pair-correlation Conjecture 2** of Kandhil--Languasco--Moree (or its
   g(q)=phi(q)^alpha form, alpha<0.918) -- would give EH_Lambda(theta>1/2) for all
   moduli.  Currently open; only averaged/Fourier pair correlation known.
   Weakened target: pointwise-in-q is not needed; the averaged-over-q form AC2 in
   docs/notes/KLM_AVERAGED.md suffices for the EH consequence (same exponent).
   GRH currently gives AC2 only in the corner T >= x^{1-eps}, q <= x^{1/2+eps/4}
   (q-cap extended in KLM_AVERAGED.md sec. 6.1); low moduli q <= x^{1/2}/log^B
   are handled by Bombieri-Vinogradov for the EH sum (so only high moduli
   q >= x^{1/2}/log^B need AC2); remaining gaps are T < x/phi(q), max_a /
   off-diagonal character pairs, and the dyadic-scale requirement (§§6.1-6.8).
3. Optional numerics: N=510510 done (docs/notes/S_HYPOTHESIS_NUMERICS.md; refined
   ratio 0.79-0.89, not fully grid-converged); further refine 510510 or 30030 only
   if wanted (lower priority; R is claimed false and S implies prime pairs).
4. Dead ends recorded: Li--Liu R (claimed false), S (implies prime pairs),
   tensor-geometry ERH machinery (sqrt barrier), Li--Liu finite models,
   growing-shift uniformity of OpenAI two-point method (structural threshold,
   docs/notes/OPENAI_THRESHOLD.md).

Housekeeping: all notes synced; z_progress.tex/pdf updated.
