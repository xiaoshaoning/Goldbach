# Goldbach and twin primes in other number fields: statements and evidence

Question: can the Goldbach/twin-prime statements be extended to other
algebraic number fields K, and what evidence (theoretical or computational)
exists?

## 1. How to formulate the statements in a number field

There is no single canonical formulation because O_K may not be a UFD and has
units and several archimedean places.  Natural choices are:

(G-K) Select prime elements (generators of principal prime ideals) or, more
generally, irreducible elements of O_K.  Say an element alpha in O_K is
Goldbach-admissible if for every prime ideal P of O_K the residue alpha mod P
is a sum of two nonzero residues in O_K/P; then conjecture that every
sufficiently large admissible alpha is a sum of two prime (or irreducible)
elements.

(T-K) For fixed nonzero delta in O_K, conjecture that there are infinitely many
prime elements pi with pi and pi+delta both prime.

If the class group Cl(K) is nontrivial, nonprincipal prime ideals have no
generating element, so "prime element" counts only principal primes; if one
uses irreducible elements instead, unique factorization fails and the Euler
product/von Mangoldt normalisation is different.  Totally real fields have
infinite unit groups, so one must count modulo units (or fix a fundamental
domain); complex embeddings give higher-dimensional archimedean geometry.

## 2. Local obstructions

### 2.1 Goldbach local condition at primes of norm 2

For a prime ideal P with residue field size q=N(P), alpha mod P must be a sum
of two nonzero residues (for primes different from a generator of P):
- q=2: nonzero residues = {1}; sums of two nonzero = {0}.  Thus only
  alpha == 0 (mod P) is Goldbach-admissible; alpha == 1 (mod P) can only be
  represented as (prime above P) + another prime, with the first term fixed up
  to finitely many associates, so it is not supported with positive asymptotic
  singular series.
- q=3: nonzero residues {1,2}; sums cover 1=2+2, 2=1+1, 0=1+2, so every
  residue is admissible.
- q>=3 in general: every residue is a sum of two nonzero residues.

Thus over Z, P=(2) gives the usual evenness condition.  Over Z[i], the unique
prime ideal above 2 is (1+i), norm 2: admissible alpha must satisfy
alpha == 0 mod (1+i), i.e. a+b even for alpha=a+bi.  Over Z[omega]
(Q(sqrt{-3})), 2 is inert of norm 4 (no prime ideal of norm 2), so there is no
Goldbach local obstruction of this type.

### 2.2 Twin-prime local condition at primes of norm 2

For fixed delta != 0, the local number of residues a in O_K/P with both a and
a+delta nonzero is:
- N(P)-2 if delta not in P;
- N(P)-1 if delta in P.
At N(P)=2 and delta not in P this is 0: in F_2, one of a and a+delta is always
zero.  Therefore:
(T-adm)  every prime ideal P of norm 2 must divide delta.
If some norm-2 P does not divide delta, every prime pair (pi, pi+delta) has one
term divisible by P; if P is principal, that term is an associate of the
generator of P (only finitely many possibilities), so only finitely many pairs
can exist.  If P is nonprincipal, no prime element is divisible by P, so there
are no pairs at all.
Over Z this is delta even.  Over Z[i] it is (1+i)|delta, equivalently a+b even
for delta=a+bi.  Over Z[omega] there is no norm-2 prime ideal, so no such
obstruction.

## 3. Finite computational evidence

`scripts/number_field_goldbach_probe.py` enumerates prime elements in coordinate
boxes for Z[i]=Z[t]/(t^2+1) and Z[omega]=Z[t]/(t^2+t+1), checks sums of two
primes and twin pairs, and separates local residue classes.  Finite diagnostic
only.

Results for box 8 (288 nonzero targets), primes from box 24:

- **Z[i]:** 528 Gaussian primes.
  - Allowing all primes: all 288 targets in the box are sums of two primes.
  - Excluding the norm-2 prime associates of 1+i: 144 failures, **all 144 are
    in the inadmissible residue a+b odd**; **0 admissible failures** (all
    a+b even targets are represented).
  - Thus the finite data exactly matches the local obstruction: with two
    primes away from 1+i, only residue 0 mod (1+i) is possible.
- **Z[omega]:** 700 Eisenstein primes.  Excluding the ramified norm-3 prime
  associates as well, all 288 targets remain sums of two primes; 0 failures.
  This matches the absence of a norm-2 prime ideal/any local obstruction.

Twin-pair scan in box 6:

- **Z[i]:**
  - admissible shifts divisible by (1+i), e.g. delta=2, 1+i, 2+2i:
    pairs with both norms >10 are 24, 26, 22 respectively (many large pairs);
  - inadmissible shifts not divisible by (1+i), e.g. delta=1, 2+i:
    pairs with both norms >10 are **0**; all observed pairs involve an
    associate of 1+i, exactly as the local obstruction predicts.
- **Z[omega]:** every tested delta in {1,2,1+omega,2+omega,1+2omega} has
  13--25 pairs with both norms >10; no local obstruction.

These are finite checks only; they do not prove Goldbach or twin primes in
Z[i] or Z[omega], and boxes are small.

## 4. What can be proved/expected theoretically

- The local singular series for (G-K) and (T-K) is positive precisely under the
  admissibility conditions above (and archimedean/unit compatibility).
- Analytic methods extend formally:
  - Dedekind zeta and Hecke L-functions replace Dirichlet L-functions;
  - prime ideal theorem/Chebotarev/GRH for Hecke L-functions replace PNT/GRH;
  - circle method over number fields has extra archimedean variables (degree
    of K embeddings) and unit-lattice factors; classical circle-method
    adaptations treat ternary/additive problems in number fields.
- The binary problems remain open in general.  The Z-side gaps of this project
  become:
  - averaged pair correlation / EH for Hecke L-functions over growing ideals
    or moduli (with class group characters), plus archimedean factors;
  - twisted Möbius/prime correlations in number fields with unit/class-group
    and growing modulus/shift;
  - the local admissibility restrictions (mod norm-2 ideals) and possible
    nonprincipal prime ideals.
- The function-field proof over F_q[t] exploits special features absent in
  number fields: F_q[t] is a Euclidean domain (class number 1), has finite
  constant field with canonical Frobenius, one place at infinity with finite
  residue field, and only finite constant units.  For function fields of
  higher genus/class number >1, class-group characters and multiple places
  would already add complications, though finite Frobenius/purity remains.

## 5. Verdict

Evidence exists in two senses:
1. **Local/structural evidence:** norm-2 prime ideals force precise parity
   restrictions for Goldbach and twin primes; finite computations in Z[i] and
   Z[omega] confirm these restrictions exactly.
2. **Positive finite evidence:** in admissible classes, small-box computations
   find sums of two primes and many large-norm twin pairs in both rings
   (with no local obstruction in Z[omega]); this is only diagnostic.

No unconditional binary Goldbach/twin theorem in a general number field is
available from this project or currently known in full generality; extending
the conditional Z programme to K requires Hecke L-function pair correlation,
twisted Möbius correlations, class-group/unit bookkeeping, and the local
admissibility conditions above.
