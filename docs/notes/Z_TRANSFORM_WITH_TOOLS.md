# Transforming the function-field theory to Z via Alpoge/OpenAI tools

Question: we know the Z-side cannot simply be derived from the function-field
proof; can we use (i) Levent Alpoge's GRH/Stepanov-theta-lift machinery and
(ii) OpenAI's arithmetic tensor geometry to transform the FF proof
(SS Lemma 3.2 + derivative distribution + Cor. 6.1) into a Z-side proof of
Goldbach/twin primes?

This note records the exact transformation attempt.

## 1. FF proof skeleton to be transformed

The FF proof (Goldbach/twin over F_q[t]) uses four algebraic facts special
to positive characteristic p:

(F1) **Frobenius translation-line character lemma**: for f = r+s^p M,
     s -> mu(f) is a Dirichlet quadratic character in s (SS Lemma 3.2),
     because the derivative of s^p is 0, so the discriminant depends only on r.
(F2) **Derivative fibre bound**: the map g -> g' has fibres of size at most
     q^{-min(m, floor((d-1)/p))} (SS Prop. 4.1), since g = sum T^i g_i^p.
(F3) **Short character sum** over affine boxes via Frobenius/vanishing cycles
     (SS Cor. 2.7), used in Prop. 4.3/Cor. 6.1.
(F4) **Single-mu/squarefree AP theorem** (Sawin/Bagshaw) built from (F1)-(F3),
     giving EH_Lambda beyond 1/2 and Lambda x mu (SS Cor. 6.1).
The Z transfers (Huang-Li/Cantarini, Murty-Vatwani) are already formal;
only Z counterparts of (F1)-(F4) are missing.

## 2. What Alpoge/GRH and OpenAI tensor geometry provide

(A) **Alpoge (2026)**:
    - GRH for all Dirichlet/Dedekind zeta functions (now theorem, with Lean
      formalization); theta-lift/Stepanov determinants with multiplicity
      bounds produce one-sided square-root bounds for SINGLE von Mangoldt
      sums twisted by characters.
    - It does NOT produce: averaged-over-moduli beyond-square-root bounds
      (EH_Lambda), or two-point correlations (Lambda x mu / mu x mu).
    - The theta-lift supplies *multiplicity from automorphic forms* (a
      substitute for an auxiliary determinant's vanishing order), not an
      algebraic derivation/Frobenius on Z.

(B) **OpenAI arithmetic tensor geometry (ERH proof)**:
    - Encodes a persistent weighted prime excess into an integral placed
      tensor T; compares archimedean H(T) with local functionals J/P at all
      primes using the adelic product formula, and drives a contradiction
      using Frobenius z^p=z mod p and Dwork splitting (§9).
    - It is one-sided (valuation/divisibility excess), for ONE fixed
      structure/modulus.  It has no bilinear/two-point functional.
    - Its uniformity is fixed-q; EH averages over q <= N^theta and needs
      uniformity over ~N^theta structures, which the tensor functional does
      not supply (PLAN_Z_TENSOR.md §§5-6).

## 3. Transformation attempts for (F1)-(F4)

### (F1) Frobenius translation line -> tensor/Frobenius residues
Over Z there is no derivation.  The closest OpenAI-tensor mechanism is the
Frobenius congruence a^p = a mod p used in the Dwork splitting and tag
certificates: at a prime p, p-th powers collapse modulo p, giving many
labels/columns with identical reduction modulo p.

Attempted translation: replace the FF line r+s^p by a tensor label family
whose columns are congruent modulo p, and use the local tensor functional P_p
to measure the resulting multiplicity.  This succeeds in producing p-adic
multiplicity (the ERH tensor proof's role), but not a smooth function of s
like mu(r+s^p): integer mu(n) is not a character of any congruence class
mod p, and the Fermi/Frobenius collapse only records divisibility by p, not
the parity of total prime factorization.  No quadratic/discriminant character
identity exists for integer mu.

### (F2) Derivative fibre -> p-adic digit / Witt-carries
The FF fibre bound comes from the kernel of d/dT on F_q[T] (p-th powers).
Over Z one could try to write n in base p or as a p-adic/Witt vector and use
the p-adic Frobenius/digit collapse.  But:
- evaluating a digit polynomial at T=p involves carries, so multiplication
  of integers is not multiplication of digit polynomials;
- the p-adic derivative on Z_p is zero (or the identity on Witt vectors up to
  Frobenius), and there is no global derivation on Z;
- a local mod-p fibre argument controls one prime at a time, while mu(n)
  depends on all prime factors of n simultaneously.
Thus no analogue of the uniform derivative fibre bound q^{-min(...)} arises.

### (F3) Short character sums -> theta-lift/Stepanov
Alpoge's theta-lift/Stepanov determinant DOES give square-root bounds for
short character sums / zero-free regions, i.e. a GRH-strength replacement
for individual (F3) estimates.  But (F3) is used averaged over many moduli
and for products of linear forms; GRH alone does not imply EH_Lambda beyond
1/2 nor any two-point mu correlation (already recorded in Z_ATTACK.md §4).
No automorphic period carrying two independent arithmetic insertions is
available in Alpoge's construction.

### (F4) EH and Cor. 6.1 -> tensor excess?
EH failure gives a weighted prime excess in one residue class of some q
(PLAN_Z_TENSOR.md §5): excess size ~N^{1-theta}/log^A.  GRH (now proved)
permits discrepancies of size sqrt(N) for single characters, and for
theta>1/2 the EH-failure excess is SMALLER than sqrt(N); so GRH/theta-lift
does not contradict EH failure.  The obstruction is not a zero off the line
(zeros are known to be on the line) but correlations among on-line zeros
(averaged pair correlation AC2), which tensor geometry does not model.

Moreover the OpenAI tensor inequality is for one fixed modulus q; averaging
over q<=N^theta requires a uniform tensor bound for a family of size
N^theta, which is not produced by the adelic product formula.

## 4. Result of the transformation attempt

Mapping FF -> Alpoge/OpenAI tools replaces:
- FF Frobenius/derivative (F1)-(F2) by p-adic/tensor Frobenius congruences,
  which capture divisibility multiplicity but NOT the parity/multiplicative
  character of integer mu;
- FF short character sums (F3) by GRH-quality single-sum bounds, which do
  not average beyond 1/2;
- FF linear-forms theorem (F4) by one-sided tensor excess, which does not
  control two-point correlations or average over moduli.

Consequently the transformation does not yield either Z input:
  EH_Lambda(>1/2) (AC2) or twisted EH_mu (growing modulus/shift).
The missing structures are exactly:
  (T1) an averaged-over-moduli pair-correlation / beyond-GRH theorem;
  (T2) a two-point Lambda x mu estimate uniform in growing modulus/shift.
Neither Alpoge's theta-lift nor OpenAI's tensor geometry supplies products
of two arithmetic functions with varying parameters.

Viable next use of the tools: keep Alpoge/GRH for single-character bounds
and use them only to reduce the EH_Lambda target to AC2 (already done), while
attacking AC2 or twisted EH_mu by new analytic methods rather than further
tensor transformations.
