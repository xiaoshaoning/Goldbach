# Plan: attacking the Z-side inputs with arithmetic tensor geometry

Created 2026-12-15.  Status: executed and closed; the tensor route does not reach
either Z-side input (see Phase 1 / Phase 2 results below and
`BIG_THEOREM_TENSOR.md`, `scripts/big_steps.py`).

## 0. Targets and accept criteria

Z-side missing inputs (see `Z_ATTACK.md`):

 T1  EH_Λ(θ) for some θ > 1/2:
     Σ_{q≤N^θ} max_y max_{(a,q)=1} |Σ_{n≤y, n≡a(q)}Λ(n) − y/φ(q)| ≪ N (log N)^{-A}.
 T2  linear-forms-in-μ over Z (analogue of SS Thm 4.5 / Cor 6.1):
     Σ_{g≤X} Π_i μ(a_i + g M_i) ≪ X^{1−c}   (c>0), and the Λ × μ version.
 T3  twisted EH_μ (diagonal; Huang–Li/Cantarini) or EH_μ^h (Murty–Vatwani):
     from T1 + T2 by our summation arguments over Z.

Payoffs:  T1 + T3(Goldbach version) => Goldbach for all large even N;
           T1 + T3(twin version)     => twin primes for a fixed h.
Single sufficient aims: prove T1 alone (then with the corresponding T3 derived
from T2-like linear-forms bound); or prove T2 (then T3 follows from T1=T1/2+BV? no:
needs either T1>1/2 or combine).

## 1. Source material (local)

- OpenAI ERH paper (145 pp, Dec 12 2026): text was on the old PC at
  `C:/Users/xiaos/Downloads/openai_math_2026-12-12/extended-Riemann-hypothesis-for-Dedekind-zeta-functions.txt`
  (not present on this machine; see `ERH_READING.md`).
  Structure: Part I §3-5 (excess of primes -> tensor functionals -> two bounds);
  Part II §6-8 (geometric tensor functionals H, J); Part III §9-12 (multiplicity via
  Frobenius/pressure, "excess -> copies"); Part IV §13-14 (independent digits);
  Part V §15-18; Part VI §19-20.
  Key statements to read first: §2.4 (rank -> tensor functionals), §2.5 (adelic
  comparison), §2.6-2.7 (upper/lower bounds on excess per output), §4 (functionals H,
  P, placed tensors), Theorem 4.2 (adelic comparison), §9 (Frobenius and pressure,
  Dwork splitting function).
- Reading notes from the BSD project (old-PC paths `D:/Projects/codes/BSD/`,
  `no_go_tensor_bsd.md`, `TENSOR_GEOMETRY.md`, `gaps_to_openai.md`,
  `lessons_tensor_geometry.md`, `tensor_bsd_dictionary.md`; not present here) and
  `C:/Users/xiaos/Downloads/openai_math_2026-12-12/tensor-geometry/` (the earlier
  papers: Euclidean geometry in the asymptotic spectrum of tensors; Arithmetic tensor
  geometry; Adelic comparison for tensors and Hodge filtrations).

## 2. Work plan

### Phase 0 (reading, 0.5 day)
 0.1 Read ERH paper §2 entirely and §3.1-3.2 (the "persistent excess of primes"
     criterion; how a zero off the line gives a union of intervals with weighted
     prime excess, persistence under dilation).
 0.2 Read §4 (placed tensors, H, J, P; adelic comparison Thm 4.2) and §9-12 (how
     Frobenius/Dwork splitting gives multiplicity and how "prime excess -> exact
     copies").
 0.3 Extract the exact quantitative dependencies (what must be large vs small:
     excess δ, multiplicity m, height H, number of outputs).

### Phase 1: attempt T1 = EH_Λ(θ>1/2) (main line)
 1.1 Write the EH-failure hypothesis in "excess" form:
     ∃ q ≤ N^θ, a mod q with |ψ(y;q,a) − y/φ(q)| > N log^{-A} N.
     Translate to a weighted excess over primes p ≡ a (mod q) in a scale window
     (Sections 1.2.2/2.3 of ERH are phrased for intervals; substitute residue class).
 1.2 Identify the substitute for "Frobenius makes columns t and t^p agree mod p":
     in the ERH determinant, vanishing at p uses a^p ≡ a (mod p).  Restricting to
     p ≡ a mod q needs an extra mechanism to force which p enters.  Candidates:
       (i) replace integers y_i by y_i = c + q k_i and use (c+qk)^p−…;
       (ii) use primes divisors of values of a fixed polynomial with roots mod q;
       (iii) apply the tensor construction over Z[q^{-1}] with a local condition at
            primes dividing q, and sum over q.
     Check which (if any) is compatible with "the same tensor U and single functional
     H at all primes" (§2.5).
 1.3 Quantify uniformity over the modulus family q≤N^θ: the tensor construction fixes
     the "prime variable"/window length; check its dependence on q (number of outputs,
     height bound) — this is exactly what EH needs and what the ERH proof does not
     provide (one fixed structure).
 1.4 If 1.2-1.3 can be made: write the "EH-excess -> contradiction" gadget and
     estimate thresholds (against N^θ, A).

### Phase 2: attempt T2 = linear forms in μ (secondary; harder)
 2.1 Unlike ERH (one-sided weighted prime counts), T2 is a two-point correlation;
     the tensor functionals are valuations/prices (one-sided, on a single tensor).
 2.2 Check `Arithmetic-tensor-geometry.txt` and ERH §2.4-2.5 for any "bilinear" or
     "two presentations" construction that could compare two correlations (positive
     and negative parts); note the TENSOR_GEOMETRY.md §6 caveat: "says nothing about
     counting problems".
 2.3 If a one-sided version is found: weak forms like bounds on
     |Σ_{n≤X} μ(n)μ(n+h)| from above do not follow from signed tensor bounds unless
     the sign is controlled (would need positivity / twisting).
 2.4 Fallback: state which weaker consequence is reachable (e.g. averaged forms).

### Phase 3: assembly and exclusions
 3.1 If T1 (and T2-like bound) obtained: plug into the Z-transfer skeletons
     (Huang–Li/Cantarini for Goldbach; Murty–Vatwani for twin) — the transfer
     part is already known.
 3.2 Record clearly which of the three Z inputs was proved, conditional on what.

## 3. TODO checklist (executed; kept as a record)

- [x] Phase 0.1: notes on ERH §2 (definitions, the 1.10 chain, table 1.1)
- [x] Phase 0.2: notes on §4 (H,J,P, Thm 4.2) and §9-12 (Dwork splitting,
      multiplicity)
- [x] Phase 0.3: dependency table (excess δ, multiplicity m, height H, outputs)
- [x] Phase 1.1: write EH-failure as weighted prime excess over a residue class
- [x] Phase 1.2: choose a replacement for the Fermat/Frobenius step in the AP setting
- [x] Phase 1.3: uniformity over q ≤ N^θ (the main risk)
- [x] Phase 1.4: draft contradiction gadget + thresholds
- [x] Phase 2.1-2.4: scan for bilinear/two-presentation mechanisms; try a
      one-sided analogue for μ
- [x] Phase 3: assemble, write which target was reached (none: see §§5-6)

## 4. Risks / what is not expected to work

- The ERH tensor construction is for a *single* weighted prime sum at a fixed q;
  EH averaging over ~N^θ moduli would need uniformity of the tensor bounds in q,
  which is the crux and may fail.
- The "Frobenius congruence mod p" has no obvious version restricted to p ≡ a (mod q);
  without it the prime-excess must be detected by another structure (character/
  congruence).
- For T2 (correlations) the tensor toolkit has no two-point or signed mechanism:
  this is probably not reachable in the same way.
- Alternatives if stuck: keep exploring the analytic route (level of distribution,
  large sieve with our diagonal machinery), which is independent of tensor geometry.


## 5. Phase 1 result (executed)

### 1.1 EH-failure in excess form
Failure of EH_Λ(theta) (theta>1/2) at a scale N means
   sum_{q<=N^theta} max_{y<=N} max_{(a,q)=1} |psi(y;q,a) - y/phi(q)| > N / (log N)^A.
The sum has ~N^theta terms, so some q<=N^theta and a class a satisfy
   |psi(y;q,a) - y/phi(q)| > N^{1-theta} / (log N)^A          (at some y<=N).
Via odd characters this is a combination (1/phi(q)) sum_chi chi-bar(a) S(y,chi) of
individual character-twisted prime sums S(y,chi) = -sum_rho y^rho/rho + ...
So EH-failure gives an individual twisted sum of size >= N^{1-theta}/log^A.

### 1.2 Can the ERH tensor machinery contradict this?
The ERH/GRH-quality bound for an individual S(y,chi) is
   |S(y,chi)| <= C y^{1/2} (log y)^2      (= O(N^{1/2})   for all chi  mod q).
Compare: for theta > 1/2,  N^{1-theta}  <  N^{1/2}.
So the excess implied by EH-failure is *smaller* than the square-root upper bound:
NO contradiction.  (Equivalently: GRH-type inputs, including the ERH proof and
Alpoege's GRH proof, bound each character individually; EH is a statement about
the AVERAGE over the moduli q <= N^theta, i.e. about how many individual bounds
add up; individual bounds cannot give it.)

This is the exact analytic content of the counterexample-free gap: the step
"excess -> contradiction" in the ERH proof needs a bound per single tensor/character
of size y^{1/2}; EH-failure produces a 'large' excess only relative to the expected
N^{1-theta}... which is below sqrt(N).

### 1.3 Uniformity in q
The ERH tensor construction is for one fixed prime structure (one q, one family);
there is no quantifier "for all q <= N^theta" anywhere in the argument.  Averaging
over ~N^theta moduli would need a tensor bound uniform over that family, which the
method does not produce.  (Same obstruction as in ERH_READING.md note (2)-(3).)

### Conclusion of Phase 1
The tensor-geometry ERH method cannot yield EH_Λ(theta>1/2): its output is
square-root (GRH-quality) per-character information, while EH needs an averaged
cancellation beyond square root.  Target T1 (and hence T3 via the Z transfers)
remains open.  Target T2 (correlations) is not addressed by the tensor functionals
(one-sided valuations only).


## 6. Phase 2 result: scan for a bilinear / two-point mechanism

Searched the ATG and ERH texts for two-point/correlation/bilinear devices.

- `Arithmetic-tensor-geometry.txt`: "correlation" appears only as tensor correlation
  (Theorem 8.3, "Correlation with shared labels": an inner-product/cosine bound
  |<X,Y>|/(|X||Y|) for a tensor X against a target tensor Y; and §8.3 "simultaneous
  tests" for labels shared among >=2 points).  "bilinear" appears only in the
  matrix-multiplication / Strassen background.  Neither is a two-point arithmetic
  correlation.
- ERH paper: no occurrence of Mobius / two-point correlation; the excess machinery
  concerns one-sided weighted prime counts at one fixed structure (one q, one
  family), through a single tensor T and a single functional H (Thm 5.5/5.6).

What a two-point / linear-forms-in-mu argument would need beyond the toolkit:
 (a) a tensor construction whose "vanishing/excess" reads a PRODUCT of two
     arithmetic values (mu(a_i+gM_i) across i, or Lambda*mu), not a sum of weights;
 (b) a sign control (correlations are signed; tensor valuations are one-sided and
     monotone);
 (c) both are absent: no mechanism found in the two OpenAI texts.

Verdict: Phase 2 finds no route; T2 (linear-forms-in-mu over Z) and hence the
twisted EH_mu remain open by the tensor-geometry approach.
