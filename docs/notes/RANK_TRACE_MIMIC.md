# Something similar in Alpoge--Furman (arXiv:2608.13637): finite compression + rank-trace inequality

We read L. Alpoge and R. Furman, "More than two thirds of the zeta zeros
are simple and on the critical line" (arXiv:2608.13637v2, Aug 2026), looking
for a technique analogous to our missing small-model/cancellation step.
The paper proves unconditionally that >2/3 of zeta zeros (and primitive
Dirichlet L zeros, Theorem B) are simple and on the critical line, without
RH, using the following mechanism.

## 1. The mechanism in Alpoge--Furman

- Weil's explicit formula gives a Hermitian form W(f,g) on test functions;
  its positivity is equivalent to RH.
- Restrict W to d ~ N(T,2T) modulated copies of a window phi: a finite
  d x d Hermitian compression G.
- Zero side: decompose
      G = P + Q + (tail of HS norm o(1)),
  where:
    * P >= 0 is supported on on-line zeros (each distinct on-line zero
      contributes a rank-one positive form);
    * Q is the sum over off-line pairs {rho, 1-rho}, each contributing a
      block of signature (1,1).  Hence n_+(Q) <= #off-line pairs
      (Lemma 3.1, inertia under pull-back).
- Prime side: trace G is computed by the Riemann-von Mangoldt formula,
      tr G = (1+o(1)) N(T,2T),
  and the Hilbert-Schmidt norm is computed from Montgomery's unconditional
  prime-side second moment / large sieve:
      ||G||_HS^2 = (R(phi)+o(1)) N(T,2T).
- Linear algebra engine (Lemma 3.2, rank-trace inequality): for Hermitian
  P >= 0 and Q with n_+(Q) <= b,
      rank P >= 2 tr P + 4 tr Q - 4b - ||P+Q||_HS^2.
  (Proof uses von Neumann trace inequality/Sylvester inertia.)
- Combining gives a lower bound on rank P (number of simple on-line zeros)
  purely from trace and HS norm of the compressed form; no small explicit
  model of the zero spectrum and no positivity of full W is needed.

## 2. Why this is similar to our barrier

Our FF/Z cancellation problem is also a "large-rank trace with missing
small model" problem:
- our Mobius incidence complex has large Betti rank but a small Euler
  characteristic/trace;
- we need to control a Frobenius/cohomological trace without constructing
  a small explicit model (MOBIUS_HOMOLOGY_MAP.md, EXTERIOR_HOMOLOGY_Z.md).
Alpoge-Furman show a viable alternative paradigm:
  instead of compressing to a small complex with the same trace, use
   (a) a finite compression whose trace and Hilbert-Schmidt norm are
       accessible from arithmetic (prime side),
   (b) an inertia/rank-trace inequality turning trace and second moment
       into control of the positive/unknown part.
This is exactly the kind of rank/second-moment estimate we attempted in FF
via S2 = D + Off and in Z via the incidence/exterior complex, but with the
crucial additional sign/inertia decomposition P+Q.

## 3. Candidate parallel for AC2 / EH_Lambda

AC2 involves the pair-correlation functional F_q(x,T;a) of zeros of
Dirichlet L-functions; this is a zero-side quadratic/Hermitian form of the
same Weil-explicit-formula type.  A possible adaptation:
- restrict the explicit form for primitive Dirichlet L-functions mod q to
  modulated test windows (as in Alpoge-Furman Theorem B);
- decompose the finite compression into P (on-line/positive) and Q
  (off-line pairs, positive index bounded by inertia);
- use GRH (now available in our programme) or the unconditional rank-trace
  argument to remove the sign obstruction;
- compute prime-side trace and HS norm using the second moment of primes in
  arithmetic progressions (large sieve/BDHT/Montgomery-Vaughan).
Potential obstruction: Alpoge-Furman's prime-side HS norm is for a fixed
L-function and a smooth window; AC2 needs a sum over all moduli q<=Q and
max_a with sharp height cutoff T, i.e. a uniform family version.  The
ordinary large sieve may supply an averaged HS norm, but max_a and the
dyadic range x^eps<=T<x remain (KLM_AVERAGED.md sec. 6.4).  Still, the
rank-trace inequality gives a concrete new template: prove a uniform
second-moment/inertia bound for the finite Weil compression in AP instead
of termwise character-sum bounds.

## 4. Candidate parallel for the integer incidence/exterior complex

For the exterior/incidence homology, one can also seek a Hermitian form on
a finite truncation of the exterior algebra (or on the box chain complex)
whose trace is the Mobius/prime correlation and whose HS norm is an
accessible second moment (e.g. diagonal D from S2=D+Off).  The rank-trace
inequality would then bound the rank of the positive part from trace/HS
norm, potentially bypassing the absent small-model/Morse matching.
At present no natural positive/indefinite split P+Q corresponding to
on-line/off-line or prime/composite terms has been constructed for the
exterior complex; this remains to be found.

## 5. Status

Alpoge-Furman's finite compression + rank-trace + prime-side second moment
is the closest published mechanism to our missing small-model theorem.
It suggests replacing "construct small complex" by "bound rank via trace
and HS norm + inertia."  Applying it directly requires a Weil-type
Hermitian form for the AP/pair-correlation or Mobius incidence object and
a computable HS second moment with the required max_a/growing-modulus
uniformity; neither is currently established.
