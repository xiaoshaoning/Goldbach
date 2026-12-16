# Attempt to assemble a proof of Goldbach over Z from the current machinery

We attempt to run the Z-side proof from the available machinery
(GRH theorem + Alpoge/OpenAI tools + our FF/incidence correspondences).
The assembly reaches exactly two open inputs; no unconditional proof yet.

## 1. The conditional assembly (standard reductions)

Inputs:
(A) GRH for all Dirichlet L-functions (theorem in our programme:
    Alpoge 2026 / OpenAI ERH 2026).
(B) EH_Lambda(theta) for some theta > 1/2:
    sum_{q<=N^theta} max_y max_{(a,q)=1} |psi(y;q,a)-y/phi(q)| << N/log^A N.
(C) Twisted EH_mu (diagonal / Huang-Li-Cantarini):
    sum_{k<=N^{theta'}} max_a |
       sum_{n==N (k)} Lambda(n) mu(N-n)
       - (1/phi(k)) sum_n Lambda(n) mu(N-n) | << N/log^A N,
    with theta+theta'>1.
Then Huang-Li/Cantarini implies binary Goldbach for all sufficiently large
even N.  Equivalently by KLM, GRH + AC2 implies (B), while (C) remains.

For twin primes, replace (C) by the Murty-Vatwani fixed-shift twisted EH_mu^h
(sum over k and residues a of Lambda(n)mu(n+h)); same obstruction.

## 2. Trying to prove (B)=EH_Lambda via Alpoge--Furman/AC2

We have:
- GRH gives pointwise per-character bounds but not average over moduli;
- KLM: GRH + AC2 => (B) for every theta<1;
- Alpoge--Furman finite compression + Gabor frames + rank-trace gives
  unconditional proportions of simple/on-line zeros for individual
  primitive L-functions and (Remark 7.2) family averages over primitive
  characters mod q<=Q weighted by (1-q/Q)^2 with a Farey weighted
  large-sieve bound valid X<=Q^2.

Why this does not yet prove (B):
1. AC2 needs sum_{q<=Q} max_a F_q(x,T;a) << Q^2 T x^eps.
   Alpoge--Furman's family average is over characters (diagonal
   chi1=chi2), while max_a retains off-diagonal chi1!=chi2; recovering
   max_a from character-average loses ~phi(q) or sqrt(phi(q)).
2. The rank-trace inequality is a LOWER bound on the rank of the positive
   part:
     rank P >= 2trP + 4trQ - 4b - ||P+Q||_HS^2.
   AC2 needs an UPPER bound on a positive quadratic/HS form; converting
   rank-trace to an HS upper bound needs a lower bound on distinct
   on-line zeros, which is not known (multiplicity uncontrolled even
   with GRH).
3. The weighted Farey large sieve is for smooth modulus weights vanishing
   at Q and smooth/Gevrey windows (with T a power of log Q in the family
   average); AC2 uses sharp q<=Q and sharp height cutoff |gamma|<=T,
   T in [x^eps,x).  Sharp-cutoff conversion and low-modulus range remain.
4. Even replacing max_a by average over a is insufficient for EH via
   Cauchy--Schwarz: the second-moment route loses x^{theta/2}
   (KLM_AVERAGED.md sec. 6.4).

Thus (B)=EH_Lambda is still open; AC2 remains the exact missing averaged
pair-correlation input.

## 3. Trying to prove (C)=twisted EH_mu via the Z cohomology/D/Cartier

We have built:
- integer divisor order complex Δ(P_n) with reduced chi = mu(n) (verified);
- exterior algebra model H_{r-2}(Δ(P_n))=Q[e_{p1}^...^e_{pr}],
  prime suspension T_p, log operator L, D=q d/dq with D T_p=p T_p D;
- mod p Cartier kernel q^{pm} from Alpoge D.

What is missing:
1. no finite-dimensional pure cohomology whose Frobenius trace is integer
   mu parity (the exterior complex is exact but infinite/high rank; no
   weight bound/small model);
2. no additive convolution operation coupling the multiplicative exterior
   algebra (prime factorization of N-n) with additive n+N-n=N;
3. fixed-form Hughes/LWW/OpenAI theorems apply only to fixed affine forms
   and sub-polynomial shift/modulus (log h < 3(log X)^{1/A},
   log l <= O((log X)^{15/A}), A>=1000 / optimistic A>22); (C) needs
   growing modulus k<=N^{theta'} (and growing shift h=N for Goldbach);
4. character orthogonality on growing modulus loses the 1/k normalization,
   and the ordinary large sieve loses N^{theta'/2} in max_a, both too
   large for a log-saving target.

Thus (C) remains open (and (C) for Goldbach, with growing shift h=N, is
harder than the twin fixed-shift version).

## 4. Conclusion

The current machinery is internally consistent but is not sufficient to
prove binary Goldbach over Z unconditionally.  The proof is reduced to:
  GRH (theorem)
  + (B) EH_Lambda(theta>1/2) [equivalently AC2]
  + (C) twisted EH_mu in growing modulus (diagonal for Goldbach / fixed-h
        for twin)
  => Goldbach/twin over Z.

No step from the built correspondences proves (B) or (C).  The missing
ingredients are precisely:
- an upper bound for the pair-correlation quadratic form F_q uniform in
  q<=Q and max_a (AC2), and
- a finite/cohomological realization of mu with additive convolution and
  growing-modulus uniformity (twisted EH_mu).
The attempt does not claim an unconditional proof of Goldbach.
