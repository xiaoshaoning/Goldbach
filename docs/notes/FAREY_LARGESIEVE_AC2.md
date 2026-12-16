# Alpoge--Furman Remark 7.2: weighted large sieve over Farey points and low-modulus AC2

In Alpoge--Furman (arXiv:2608.13637v2), Remark 7.2 gives a family-average
version of the finite-compression/Weil-form machinery over primitive
Dirichlet characters mod q, q <= Q, weighted by (1 - q/Q)^2.

## What Remark 7.2 says

- Summing the chain (1.2) over primitive chi mod q, q<=Q, with smooth
  modulus weights (1-q/Q)^2, the Montgomery--Vaughan diagonal bound
  (Proposition 5.4) is replaced by a **weighted large-sieve inequality**
  over Farey points {a/q}, with constant ~1.263 times the number of
  harmonics (instead of Q^2), valid for X <= Q^2 (the sharp cut-off is
  extremal strongly at {1/q}_{q<=Q}; the weight vanishing at q=Q removes
  it).
- With a Gevrey taper in place of the C^2 ramp, the resulting
  family-average proportions are ~0.811 simple/on-line and ~0.905 distinct,
  unconditionally.  The weighted constant is the sharp Davenport--Wolke
  "K principle" for Farey points (Baier, Montgomery--Vaughan, Ramare,
  Baker--Zhao; Iwaniec for prime moduli).

## Why this is directly relevant to the Z-side AC2 gap

AC2 (KLM_AVERAGED.md) needs uniform control of
  sum_{q<=Q} max_a sup_{T'<=T} F_q^+(x,T';a) << Q^2 T x^eps
for 1<=Q<=x^{1-eps}, x^eps<=T<x.
The existing analytic bounds split into:
- high modulus q > x^{1/2}: CLR averaged large sieve (alpha<=2-eps) covers
  characters averaged but not max_a;
- low modulus q <= x^{1/2}: KLM Theorem3/Yildirim need T >= x/phi(q), and
  CLR explicitly leaves alpha>=2 (q<=x^{1/2}) open.
Remark 7.2's weighted large-sieve inequality is exactly a **low-modulus
(q<=sqrt X) second-moment estimate over primitive characters and moduli**,
for a smooth Farey weight.  This is a new potential source for the
low-modulus AC2 range which was previously without any second-moment
control.

## Attempted translation to AC2

1. For each primitive chi mod q, use the Alpoge--Furman finite compression G
   of Weil's explicit form with Gabor-modulated window.  The HS norm of G
   is given by the prime-side second moment (Montgomery--Vaughan) with
   frequencies {log n: n<=X}.
2. Sum over primitive chi and moduli q<=Q with weight (1-q/Q)^2.  The
   weighted large-sieve inequality of Remark 7.2 gives
   sum_{chi mod q, q<=Q} ||G_chi||_HS^2 << (const) * (#harmonics) * ...
   in the range X<=Q^2, i.e. Q>=sqrt(X).  Depending on the correspondence
   between X and the AC2 parameters (x,T), this covers one side of the
   low-modulus range.
3. Obstructions to turning this into AC2:
   - Remark 7.2 averages over all primitive characters with character
     weights; AC2 has F_q(x,T;a) = sum_{chi1,chi2} chi1(a)chi2bar(a)G,
     and max_a keeps **off-diagonal character pairs** chi1 != chi2,
     which character averaging kills.  Recovering max_a from the diagonal
     average loses a factor ~phi(q) or sqrt(phi(q)).
   - The weighted large-sieve weights vanish at q=Q (smooth dyadic block),
     while AC2 sums all q<=Q with sharp boundaries; dyadic decomposition
     adds only logs, but max_a remains.
   - The compression proof uses smooth/Gevrey windows and (for the
     family-average version) T a power of log Q; AC2 uses a sharp zero
     cutoff ||gamma||<=T and T as large as x.  Passing from smooth/Gevrey
     to sharp cutoff needs a Fourier approximation bound in T.
   - The resulting quantity is a smoothed HS norm, not the sharp cutoff
     pair-correlation functional F_q; bounding HS norm by trace/rank does
     not upper-bound the quadratic form because rank-trace goes the other
     way (RANK_TRACE_AC2_ATTEMPT.md).

## Status

Remark 7.2 supplies a concrete **weighted Farey large-sieve inequality in
the low-modulus range X<=Q^2**, analogous to what AC2 needs for q<=x^{1/2},
and a family-compression template.  The diagonal/off-diagonal (`max_a`)
and sharp-cutoff issues remain; no proof of AC2 obtained.
