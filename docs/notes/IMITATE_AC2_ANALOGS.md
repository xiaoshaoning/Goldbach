# Trying the historical AC2 analogues one by one

Target (AC2):
    sum_{q<=Q} max_a sup_{T'<=T} F_q(x,T';a) << Q^2 T x^eps,
with Q<=x^{1-eps}, x^eps<=T<x, all characters mod q, sharp height cutoff.

## 1. Montgomery zeta pair correlation

Montgomery (1973) relates
    F(alpha,T)=sum_{0<gamma,gamma'<=T} T^{i alpha(gamma-gamma')} w(gamma-gamma')
to a prime-side quadratic form via the explicit formula; under RH obtains
F(alpha,T)~(1+o(1))T log T for |alpha|<1, plus unconditional averaged
second moment results (Montgomery-Vaughan, Baluyot et al.).

Imitation to AC2:
- For each fixed q,a, applying Montgomery's method with all characters
  mod q and weights chi(a) yields a prime-side double sum involving
  residues mod q. The diagonal/character average is accessible by
  Montgomery-Vaughan/large sieve (this is CLR/averaged large sieve).
- The max_a extraction requires off-diagonal character pairs chi1!=chi2;
  the prime-side double sum then has additive character weights and no
  known large-sieve cancellation uniform in a mod q. Recovering max_a
  from the diagonal average loses phi(q) or sqrt(phi(q)).
- Montgomery's smooth test window vs KLM's sharp height cutoff: sharp T
  gives Fejer-kernel boundary terms of size phi(q)^2 (TENSOR_AC2
  smoothing analysis), not controlled by the standard smooth-window
  second moment.
Status: diagonal/smooth part imitated (CLR/AF), max_a and sharp T fail.

## 2. Yildirim / KLM Dirichlet-L pair correlation

Yildirim (1991) and KLM (2026) define F_q(x,T;a) and prove:
GRH + pointwise conjecture F_q<<phi(q)T x^eps => EH_Lambda.
KLM's pointwise conjecture is stronger than AC2; their proof averages
moduli after summing the pair-correlation bound.
Imitation:
- Their Lemma 9 / Theorem 4 explicitly requires bounds on
  F_q^+(2y,t) at all dyadic scales y down to y~q; current GRH bounds
  need T>=x/phi(q) and q<=x^{1/2+eps/4}, leaving the bulk
  x^eps<=T<x^{1-eps} open.
- No internal step produces the averaged max_a bound; it is taken as a
  hypothesis.
Status: this is the exact reduction we already use; no new proof.

## 3. Large sieve / BDHT / BV / Elliott-Halberstam

The explicit formula makes F_q roughly a quadratic/prime-side object dual
to primes in arithmetic progressions mod q.

- Barban-Davenport-Halberstam and Bombieri-Vinogradov give level 1/2
  averaged estimates (diagonal modulus sums, max_a for primes but no
  pair-correlation quadratic form).
- Elliott-Halberstam (levels <1) is conjectural; AC2 is essentially its
  pair-correlation/Fourier-dual family-average form.
- Standard large sieve gives
    sum_{chi mod q}|D_chi|^2 = phi(q) sum_{n==m(q)}..., thus only
  diagonal/character-averaged information, and extracting max_a loses
  sqrt(phi(q)).
- Proving AC2 via EH/BV would be circular or would require the missing
  off-diagonal zero-pair correlation.
Status: no new bound; circular/EH-open.

## 4. Simple/on-line zeros and Alpoge-Furman finite compression

Alpoge-Furman (2026) prove proportions of simple/on-line zeros for zeta
and primitive Dirichlet L-functions using:
- finite compression G=P+Q of Weil's Hermitian form via modulated
  Gabor windows;
- Gabor/Poisson exact frame identity;
- rank-trace inequality and Sylvester inertia;
- prime-side Montgomery-Vaughan HS second moment.
Imitation to AC2:
- rank-trace gives a LOWER bound on rank of the positive/on-line part,
  not an upper bound on F_q/HS norm (proved direction in TENSOR_AC2).
- Their HS second moment is evaluated for fixed character/window, not
  max_a over all residues and sharp T; the diagonal average does not
  control off-diagonal character pairs.
- Even a lower bound on simple-zero proportions does not upper-bound a
  positive pair-correlation quadratic form.
Status: closest finite compression framework, but direction/uniformity
for AC2 missing.

## 5. Function-field Weil/Deligne analogue

In F_q[t]:
- mu(f)=chi(Disc f) is a pure rank-one quadratic sheaf; short character
  sums via Deligne purity give square-root bounds uniformly in boxes.
- Bagshaw/SS averaged EH beyond 1/2 for all composite moduli uses
  bilinear Kloosterman and averaged inversion energy; test/short
  character bounds are uniform in character/residue, sidestepping max_a.
Imitation over Z:
- no discriminant-character identity/Frobenius derivative for integer mu;
- no etale cohomology/purity over Z; LWW/OpenAI finite compression and
  tensor geometry lack two-point/signed purity and were analyzed as
  insufficient.
- GRH gives individual zero/prime bounds but not averaged max_a pair
  correlations.
Status: exact golden template, but characteristic-p mechanisms cannot be
transferred with current tools.

## 6. Random-matrix / GUE family pair correlation

Katz-Sarnak/Rudnick-Sarnak predict/verify (in function-field/large-q
limits) GUE pair correlation; finite zero calculations match GUE
statistically.
Imitation:
- Provides heuristics/constants for F_q ~ phi(q)T log? and supports
  square-root/empirical finite probes.
- Does not produce a deterministic upper bound with max_a/uniform q/sharp
  cutoff; no proof mechanism.
Status: heuristic only.

## Summary

Closest actual proof templates:
1/2/3: Montgomery-Yildirim-KLM + Montgomery-Vaughan/large sieve give the
diagonal/smooth part and exact reduction; max_a, off-diagonal characters,
and sharp T remain open.
4: finite compression/rank-trace gives lower rank, not upper HS/max_a.
5: function-field Weil/Deligne is the complete large-q analogue but not
transferable.
6: heuristic only.

No historical analogue proved AC2 in the needed averaged max_a/sharp-T
form. Repo clean at 87a7262.
