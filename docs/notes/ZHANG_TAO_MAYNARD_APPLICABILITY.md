# Zhang, Maynard, Tao: can their methods fill our remaining gaps?

We reviewed the standard bounded-gap and averaged-Chowla methods and tested them
against the two Z-side gaps (AC2/EH_Lambda and twisted EH_mu / Twin Type II)
and the FF exact threshold.  A literature lookup (OpenAlex/arXiv-style query)
returned the classical papers below and no new 2026 theorem directly matching
those targets; the assessment is mathematical.

## 1. Relevant works and their exact content

### Yitang Zhang: bounded gaps between primes (Ann. of Math. 179 (2014))
- Proves `liminf (p_{n+1}-p_n) <= B` with an explicit large B (later
  optimized to 246 and below).
- Mechanism: Goldston--Pintz--Yildirim sieve + a distribution-of-primes-in-AP
  theorem beyond level 1/2 for **smooth moduli / moduli with convenient
  divisor structure**.
- It does not fix the gap: it proves some bounded gap occurs infinitely often,
  not `p,p+2`. It does not prove twin primes.

### James Maynard: small gaps / dense clusters (Ann. of Math. 181 (2015);
Compos. Math. 152 (2016))
- Multidimensional Selberg sieve: for any admissible k-tuple, infinitely many
  n have at least m primes among `n+h_i`; gives bounded gaps and dense clusters;
  extends to Chebotarev subsets (`Dense clusters of primes in subsets`).
- Uses nonnegative sieve weights and pigeonhole among tuple positions. It
  cannot select a fixed pair `(h_i,h_j)` (e.g. 0,2); the parity problem remains.
- Even under strong distribution hypotheses it gives small **bounded** gaps,
  not exact `p,p+2`.

### Tao / Polymath / Matomaki--Radziwill--Tao: averaged Chowla and log averaging
- Tao (2016), "The logarithmically averaged Chowla and Elliott conjectures
  for two-point correlations": resolves two-point correlation in logarithmic
  density via entropy decrement.
- Matomaki--Radziwill--Tao (2015), averaged Chowla; Tao--Teravainen
  (2019) quantitative/logarithmically averaged correlations and odd-order
  correlations.
- These are **logarithmically averaged** or almost-all-shift statements, often
  for Liouville/Mobius rather than Lambda x mu. They do not give an
  unweighted fixed-N bound, not in arithmetic progressions with growing
  modulus and max_a, and not with exact log-power saving `N/L^A`.

## 2. Gap-by-gap assessment

### A. AC2 / EH_Lambda(theta>1/2)

Need:
    sum_{q<=Q} max_a sup_{T'<=T} F_q(x,T';a) << Q^2 T x^eps,
equivalently at fixed residue OFF-CHAR / short-window Lambda x Lambda pair
correlation in AP for **all** moduli q<=Q, with max_a and sharp T.

What Zhang/Maynard give:
- distribution beyond 1/2 only for smooth/convenient moduli (or bounded-gap
  applications), often averaged with well-factorable weights;
- no control of the sharp height cutoff T or pair correlation of Dirichlet L
  zeros;
- no all-moduli max_a bound.  In the Huang--Li transfer the Cauchy sum runs
  over moduli `z=[b^2,d]` with weight `tau_3(z)^2/phi(z)`, including primes and
  arbitrary large prime factors, not just smooth/convenient moduli (recorded
  in `Z_ATTACK2.md`).  Dropping non-smooth moduli changes the transfer.
- Maynard's sieve uses nonnegative weights and cannot isolate a fixed residue
  class/additive pair; it does not provide zero pair correlation.

Verdict: Zhang/Maynard supply a partial distribution tool (smooth moduli
beyond 1/2), already accounted for historically, but do not prove AC2/EH at
all moduli, max_a or sharp T.  Tao's log-averaged Chowla is about
multiplicative two-point correlations in log density, not Dirichlet-zero pair
correlation; no implication.

### B. Twisted EH_mu / Twin Type II

Need for fixed h (twins):
    sum_{k<=N^{theta'}} max_a |
      sum_{n==N(k)} Lambda(n) mu(N-n) - (1/phi(k)) sum_n Lambda(n) mu(N-n)
    | << N/L^A,
and for twin:
    sum_{k<=N^{theta'}} max_a |
      sum_{n==a(k)} Lambda(n) mu(n+h) - average | << N/L^A,
with `theta'>1-theta`, `theta>1/2`.  Equivalently the signed determinant
`T3W << N/L^A`.

Zhang/Maynard:
- both are sieve methods for **primes** (positive weights, lower/upper-bound
  sieves, tuple pigeonhole); they do not control `mu(n)` signs or
  `Lambda x mu` correlations.
- Maynard's multidimensional sieve deliberately averages over many shifts and
  uses nonnegative weights; it cannot isolate the fixed shift h or produce
  signed cancellation.  It gives bounded gaps, which is weaker than fixed-gap
  twin primes even in the prime-only setting.
- Zhang's dispersion/divisor switching handles single-prime distribution in
  AP beyond 1/2 for smooth moduli, not a two-point `Lambda x mu` correlation
  in growing modulus k<=N^{theta'} with max_a.

Tao/MRT:
- entropy decrement/log averaging produces logarithmic-density cancellation
  for correlations of multiplicative functions; it does not give an
  unweighted all-N bound, does not handle `Lambda x mu` AP with growing
  modulus/max_a, and does not fix a single shift pointwise.
- Tao--Teravainen quantitative progression estimates concern slowly growing
  coefficients outside exceptional scales; they do not cover all cutoffs or
  polynomial growing shifts/moduli (cf. OpenAI threshold notes).
- Even a strong log-averaged two-point Chowla result would not imply twisted
  EH_mu because the transfer needs an absolute log-power saving uniformly at
  every scale and every residue class.

Verdict: Zhang/Maynard sieve methods cannot cross the sieve parity barrier
for fixed-gap twin primes or signed `Lambda x mu`; Tao/log-averaged methods
provide adjacent averaged results but not the required pointwise,
AP-uniform, growing-modulus/shift estimate.

### C. Goldbach growing shift h=N

All obstructions above are stronger for `h=N` (backward shift) and growing
coefficient uniformity; none of Zhang/Maynard/Tao removes them.

### D. Function-field results

Our FF twin theorem already proves the exact fixed-gap statement (for every
fixed nonzero h, infinitely many f with f and f+h irreducible) for
`q>212000 p^2`; Zhang/Maynard bounded-gap methods are weaker in shape and
would not improve the constant.  Their sieve distribution does not address
the Lemma BC coprime boundary or Bagshaw's 9/10 averaged energy behind the FF
Goldbach residual.  Tao's log averaging is an integer/log-density tool and
does not apply to the function-field Frobenius/Weil framework.

## 3. What could be borrowed?

- **Zhang's dispersion/divisor-switching idea** might be tested as a partial
  Type I estimate for a restricted smooth-modulus sub-sum, but our transfer
  requires all moduli and the full Cauchy weight `tau_3(z)^2/phi(z)`; a
  smooth-modulus-only result does not close the gap.
- **Maynard's multidimensional sieve** can improve bounded-gap conclusions
  (e.g. in number fields/Chebotarev subsets) but cannot yield fixed h=2 or
  Goldbach because it uses nonnegative weights and pigeonhole over shifts.
- **Tao's entropy decrement** can support averaged/logarithmic Chowla-type
  corollaries (and motivates fixed-form worked results) but loses the
  unweighted pointwise scale and AP/growing-modulus uniformity required by
  twisted EH_mu.
- None of these yields a new finite trace/Frobenius object for mu or converts
  tensor valuations to signed two-point cancellation.

## 4. Summary table

| Method | Proves | Can help AC2/OFF-CHAR? | Can help twisted EH_mu/Twin? |
|---|---|---|---|
| Zhang 2014 | bounded gaps via smooth-moduli distribution | only partial smooth-moduli distribution; no all-moduli max_a/sharp T | no: prime distribution only, not Lambda*mu |
| Maynard 2015/2016 | bounded gaps, dense prime clusters, Chebotarev subsets | nonnegative sieve; no zero pair correlation | no: pigeonhole over shifts; cannot fix h or signed mu |
| Tao/MRT 2015-2019 | log-averaged Chowla/Elliott two-point | averaged multiplicative correlations; no L-zero pair correlation | no: log density, not pointwise AP/growing modulus/Lambda*mu; exceptional scales |
| Polymath/GPY optimizations | constants/bounded gaps | constants only | no parity break |

## 5. Verdict

Zhang's and Maynard's results are **bounded-gap** theorems and do not prove the
original fixed-gap twin prime conjecture; our conditional Z target is stronger
in conclusion and uses different unproved two-point hypotheses.  Tao's
entropy-decrement work breaks the two-point parity barrier only in a
logarithmically averaged, multiplicative setting, not in the sharp, AP-uniform,
Lambda x mu setting needed here.  Thus none of these methods fills AC2/OFF-CHAR,
twisted EH_mu/Twin Type II, or the independent FF exact-threshold boundary
gap; they provide partial distribution tools or averaged analogies already
reflected in the notes, not missing proofs.
