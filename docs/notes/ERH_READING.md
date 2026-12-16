# Reading notes: OpenAI ERH proof (Phase 0 of PLAN_Z_TENSOR.md)

Source: OpenAI, 'Extended Riemann hypothesis for Dedekind zeta functions'
(145 pp; Dec 12 2026).  On the old PC the extracted text was at
`C:/Users/xiaos/Downloads/openai_math_2026-12-12/extended-Riemann-hypothesis-for-Dedekind-zeta-functions.txt`;
that file is not present on this machine.  These notes cover only the skeleton (§2,
§4, §9-12 headlines).

## Proof architecture (Fig. 2.2)

  zero off the line
    -> Lemma 3.3: a union of intervals with a "persistent" weighted prime excess
       (total log length <= log q but sum_{p in E} (log p)/p exceeds log q + delta,
        persists under dilation)
    -> excess at multiplicity m (Def. 3.2) -> tensor construction T, T+
    -> THEOREM 5.5:  for every admissible family T (given the excess),
                     e(T) <= o(1).
    -> THEOREM 5.6:  there exists an admissible T such that
                     e(T) >= c0 A - o(A)   (c0>0).
    -> contradiction as A -> infinity.

where  e(T) = ( J(T+) - H(T) - B_low ) / n  ("excess per output"):
  T   = initial placed tensor (labels u and auxiliary functions),
  T+  = T with appended residue labels (mod q) and exact outputs (at D/100),
  H   = a geometric tensor functional in char 0 (archimedean),
  J   = a geometric tensor functional over F_q (Lemma 4.3: J(T) <= H(T) for integral T),
  B_low = the "allowance" for residue copies: sum of the J-increases from copying
          the residue labels,
  n   = number of outputs.

Key inequality (2.6), "adelic product formula for tensors":
   0 <= sum_p ( H(U) - B_p(U) ) <= log ||U||_2
for an integral tensor U, B_p(U) = sup over functionals at p allowed by Thm 4.2.

## Details extracted

§2.4 (from matrix rank to tensor functionals):
  - A matrix of labels: rows are basis vectors e_{y(i)}; rank = number of distinct
    values. Polynomial interpolation maps a row of powers (1,y,...,y^{M}) to this form.
  - "Copying y" = appending e_{y(i)} to each summand of T = sum_i e_i (x) e_{f1(i)} (x) ...
  - Placing indices at points in a plane allows separate local maps per group
    (tensor restriction).

§2.5 (adelic comparison):
  - Example U = [[1,1],[1,1+p]]: H(U) = log 2 but P(U) = log(1+1/p), gap > 0;
    "looking only for a common divisor of all entries would miss this gap".
  - Product formula (2.6); may make different integral changes of basis at
    different primes; need a single H valid at all primes (Thm A.1 of [ACH]).

§2.6 (upper bound from the prime sum):
  - powers of outputs via the matrix of translation by z on polynomials;
  - product formula applied to tensors with integral coefficients; recover basis
    vectors for the exact values.

§2.7 (lower bound from the extra digits):
  - one output ranging over 0..q-1, held at origin and at D=(1,0), no residue copies:
    H(T)=J(T+)=log q, e(T)=0.  Need the residue copies at D and the exact outputs
    at D/100 to generate a strictly positive excess per output.

§4 (the tensor functionals):
  - placed tensor = tensor whose factors ("legs") are placed at points of a plane;
  - H (char 0) and J (over F_q) are homogeneous, additive on tensor products,
    jointly convex in leg positions, satisfy the movement bound; H invariant under
    scalar; P at a finite place v: P(cT) = P(T) + log |c|_v, local integral maps
    cannot increase P (and P(T) = 0 for a unit, direct sum rule P(T (+) T') = P(T)+P(T')).
  - 4.4 reduction at a finite place; 4.5 convexity.

§9 (Dwork splitting / tags):
  - at a place v over p, coefficient ring R_v, "divisibility by p = coefficients in p R_v";
  - the Dwork-type splitting: use z^p = z (mod p) to correct an exponential
    generating series: "the coefficient of degree j in the correction has valuation
    ..." ; tag certificates give a quantitive local lower bound.
§12.2.2 "Using the prime excess": the excess of primes is what supplies the local
  activations (one "hit" of prime p in the window) that feed Theorem 5.5.

## What would be needed for our targets (from Phase 1)

EH_Λ(theta>1/2) is ALSO an excess statement (an excess of weighted prime counts in
a residue class, for average moduli q <= N^theta).  To adapt this architecture:

 (1) substitute "union of intervals + dilation" (Lemma 3.3 mechanism, driven by a
     zero off the line) by the assumption "sum over q<=N^theta of discrepancy large";
     need to convert that sum into ONE structured set of primes with excess delta.
 (2) the "copying"/residue-label machinery uses mod q of the *same fixed q*;
     EH averages over q up to N^theta -> uniformity in q is the crux.
 (3) the Fermat/Frobenius vanishing: primes in the interval divide Vandermonde-
     type integers because t^p = t mod p; restricting to p == a (mod q) has no
     direct substitute (nothing makes a fixed auxiliary integer vanish only at
     primes in one residue class).
 (4) The per-output bound "log |y| <= m log q + o(log m)" (with A=o(m)) requires
     the height bound: the excess delta must exceed log q / m; with EH excess
     delta = N/log^A N one needs m >> log^A N - different scaling from the
     zero-based excess (which is a constant delta in (1.6)-(1.10)).
