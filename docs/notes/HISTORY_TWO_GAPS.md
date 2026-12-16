# Historical analogues for the two remaining Z gaps

## Gap 1: EH_Lambda(theta>1/2) / AC2 (averaged pair correlation of zeros)

Classical lineage over Z:
- Selberg sieve / Bombieri-Vinogradov (1965), Barban-Davenport-Halberstam
  (1963-66): averaged primes in AP up to level 1/2; Elliott-Halberstam
  (1968) conjectures every level <1.
- Montgomery (1973): pair correlation of zeta zeros and prime-side second
  moment; Montgomery-Vaughan weighted Hilbert/large sieve.
- Yildirim (1991): pair correlation for Dirichlet L-functions; conditional
  implications to primes in AP.
- Chandee-Lee-Liu-Radziwill (2013, arXiv:1211.6715): asymptotic large sieve
  and simple zeros (averaged over primitive Dirichlet characters).
- Baluyot-Goldston-Suriajaya-Turnage-Butterbaugh (2024/25): unconditional
  Montgomery-type second moments (zeta; related L-function averages).
- Davenport-Wolke / Baier / Baker-Zhao / Iwaniec: weighted large sieve over
  Farey points with smooth modulus weights; "K principle".
- Alpoge-Furman (2026, arXiv:2608.13637): finite compression of Weil form,
  Gabor/Poisson frame, rank-trace inequality, prime-side HS second moment;
  Remark 7.2 weighted Farey large sieve over primitive characters mod q<=Q
  with weight (1-q/Q)^2, X<=Q^2, family-average simple/on-line proportions.
- Kandhil-Languasco-Moree (2026, arXiv:2411.19762): pair correlation
  Conjecture 2 under GRH implies EH_Lambda(theta<1); AC2 is the averaged
  weakening (KLM_AVERAGED.md).
Function-field analogue: Weil/Deligne purity, Sawin-Shusterman/Bagshaw
linear forms and EH; works because pure sheaves give uniform square-root
cancellation.

What history supplies: averaged second moments (diagonal characters/smooth
weights), lower bounds on simple/on-line zeros, Farey large sieve in
low-modulus range. What is missing: uniform max_a, off-diagonal character
pairs chi1!=chi2, sharp height cutoff T, and an upper bound on the positive
pair-correlation quadratic form (rank-trace goes the opposite direction).

## Gap 2: twisted EH_mu in growing modulus/shift (Lambda x mu in AP)

Classical lineage over Z:
- Chowla conjecture (1965) / Elliott conjecture (1979): two-point and
  averaged correlations of multiplicative functions.
- Selberg sieve parity problem (Selberg 1947; Bombieri 1965): sieve cannot
  distinguish primes from products with prescribed parity; Chen (1973) 1+2,
  GPY (2005), Zhang (2013), Maynard (2013) bounded gaps, but not binary
  Goldbach/twin.
- Matomaki-Radziwill (2015) short intervals; Tao (2015) logarithmically
  averaged Chowla; Matomaki-Radziwill-Tao (2019) averaged Chowla for almost
  all shifts; Tao-Teravainen odd-order correlations.
- Fixed affine forms (2026): OpenAI (Sep 2026) ordinary two-point Chowla
  with absolute log saving; Lu-Wang-Wu (arXiv:2610.20242) prime-Mobius
  Lambda(n)mu(n+2)=o(x); Lichtman (arXiv:2611.28392) fixed-shift
  X/(log X)^{1-eps}; Hughes (arXiv:2612.15815) amplifier/tensor two-point
  results X L^{-1/2+eta}, mu x mu X L^{-1+eta}, fixed forms/moduli.
- Classical bilinear/dispersion methods: Vinogradov, Vaughan identity,
  Fouvry-Iwaniec/Fouvry-Michel, Bombieri-Friedlander-Iwaniec; large sieve
  for AP gives BH/BV but loses max_a and growing modulus normalization.
- Function-field analogues: Sawin-Shusterman Cor. 6.1 Lambda x mu linear
  forms, Sawin 2024 squarefree progressions, Bagshaw composite moduli; our
  FF proof uses Frobenius derivative/character sheaves.
- Aoki (Zenodo, unvetted) and Lee (unvetted) reductions: signed divisor
  switching works; absolute/second-moment (Z1)-(Z3) remain open.

What history supplies: fixed-form/fixed-shift cancellation, averaged/log
Chowla, BV level 1/2 for primes, large sieve. What is missing: uniformity
in growing modulus k<=N^{theta'} with max_a, or growing shift h=N, plus
arbitrary log saving and the 1/k normalization (large sieve loses
N^{theta'/2}; character orthogonality loses 1/k).
