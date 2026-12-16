# Existing Z-side analogues of analytic cancellation / small-model theorems

Question: are there original (integer-side) theorems corresponding to our
analytic-cancellation and small-model requirements?  We catalog the closest
ones and their limitations.

## 1. Analytic cancellation in Z (single sums / averaged errors)

- **PNT and zero-free region**: psi(x)=x+o(x), sum_{n<=x} mu(n)=o(x),
  sum Lambda(n)mu(N-n) etc.  Under GRH: sum_{n<=x} mu(n) << x^{1/2+eps}
  (classical explicit formula).  Covers single sums, not two-point
  correlations or AP max_a beyond sqrt.
- **PNT in AP / Siegel-Walfisz** (fixed modulus / log-power uniformity),
  **Bombieri-Vinogradov** (averaged level 1/2),
  **Barban-Davenport-Halberstam**, **Elliott-Halberstam** (conjectural
  level <1).  None reaches the required EH_Lambda(theta>1/2) for binary
  Goldbach; EH itself is open beyond 1/2.
- **Vaughan identity + large sieve / Type I-II**; classical bilinear
  estimates and Burgess bounds for character sums.  These underlie BV but
  lose the N^{theta/2}/max_a factors; no uniform growing-modulus log saving
  for Lambda*mu.
- **Average pair correlation / zeros**:
  Montgomery (1973), Montgomery-Vaughan; unconditional averaged second
  moment for zeta (and BGSTB-type for Dirichlet L); Alpoge-Furman finite
  compression/Gabor/rank-trace and Remark 7.2 weighted Farey large sieve.
  These give averaged zero counts/proportions or diagonal character
  second moments; AC2 (max_a uniform pair-correlation bound) remains open.
- **Two-point multiplicative correlations (fixed forms)**:
  * OpenAI (Sep 2026): fixed nonproportional affine forms, Liouville
    correlation << X/(log X)^c (absolute c>0); fixed residue classes.
  * LWW (Oct 2026) / Hughes (Dec 2026): fixed shifts, Lambda*mu /
    mu*mu << X L^{-1/2+eta} (mu*mu L^{-1+eta}); fixed forms/moduli;
    no uniformity in growing coefficients/shifts.
  * Matomaki-Radziwill / Tao / MRT: logarithmic-averaged Chowla,
    short-interval averaging, almost-all shifts; qualitative or averaged.
  None gives max_a over growing moduli k<=N^{theta'} or growing shift h=N.

## 2. Small-model / compression results in Z

- **Alpoge-Furman finite compression of Weil's Hermitian form**:
  finite d~N(T,2T) matrix G=P+Q; Gabor/Poisson exact frame; rank-trace
  inequality lower-bounds positive rank from trace and HS norm; HS norm
  from prime-side Montgomery-Vaughan second moment; Remark 7.2 weighted
  Farey large sieve over moduli for smooth weights.  Closest existing
  small-model/compression template, but size grows with T and it does not
  yield an upper bound on pair-correlation quadratic form or a small
  cohomology of mu.
- **Large sieve inequalities** themselves are finite-dimensional compressions
  of character/AP sums, with operator norm ~ (N+Q^2); they lose N^{theta/2}
  under max_a and ignore multiplicative cancellation.
- **Rank-trace/inertia**: Alpoge-Furman Lemma3.2 gives lower bounds on rank
  P from trace/HS norm; no upper-bound/compression preserving the Euler
  trace of mu.
- **Li-Liu operator T_N / Gram matrices**: finite Gram/operator models
  (scripts/gram_z.py, split_check.py) and spectral numerics; no small-rank
  model preserving the Goldbach pairing; R/S hypotheses remain open/false.
- **Exact finite matrix identities**: Redheffer matrix determinant =
  Mertens sum; diagonal matrix diag(mu(n)) has trace interval sum.  Dimension
  >=N and no prime-side/cohomological compression; not a small model.
- **Integer Mobius incidence/extensor homology** (ours): exact chain model
  chi~=mu and exterior algebra Lambda^*(V), but rank grows linearly; no
  small-model theorem.

## 3. Conclusion

Z-side literature has:
- rich analytic cancellation for single sums and averaged/AP results up to
  BV level 1/2;
- strong fixed-form/fixed-shift Chowla and Lambda*mu results ($2026$);
- one genuine small-model/compression template (Alpoge-Furman finite
  compression + Gabor + rank-trace + Farey large sieve).

It does NOT have:
- EH_Lambda(theta>1/2) / AC2 with max_a and growing moduli;
- twisted EH_mu uniform in growing modulus/shift and max_a;
- a finite-dimensional pure/small complex with Frobenius trace equal to
  integer mu parity and uniform Betti bounds.

Thus no existing Z theorem fills our two gaps; the closest ingredients are
the fixed-form two-point results and the Alpoge-Furman compression/Farey
large-sieve machinery, both with uniformity/max_a/sharp-T limitations.
