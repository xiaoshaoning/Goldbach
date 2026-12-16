# How tensor geometry proves ERH, and an imitation for EH_Λ(θ>1/2) and linear-forms-in-μ

Source: `extended-Riemann-hypothesis-for-Dedekind-zeta-functions.txt` (lines referenced below).
Purpose: extract the exact mechanism of the proof of ERH, then run the same template
on our two Z-side targets and record what happens at each step.

## Part A. The mechanism of the ERH proof

### A1. The Stepanov/Bombieri template (§1.2.1)
Curve over F_Q, rational point P, N other rational points. Find a nonzero f with
poles of total degree <= D and zero of order >= r at each point: rN <= D.
Characteristic-p trick (Bombieri): f = (sum_i u_i^r v_i)^{...}, Frobenius gives
f = (sum_i u_i v_i^r)^Q so f is an r-th power, while the vanishing on the diagonal
gives zeros. r = Q^{1/2} ... (1.3): r(N+1) <= rQ + (2g+1)Q.

### A2. The Z analogue: a single integer (§1.2.2, (1.4)-(1.5))
Stepanov size N <- sum_{p<=M} log p. Degree of poles D <- log|n|.
  If p^r | n for all p <= M:  r sum_{p<=M} log p <= log|n| <= D.     (1.4)
Vandermonde determinant n = det(y_i^j), 0<=i,j<=M, y_i in [0,H]:
  - n != 0 (product of pairwise differences);
  - for each p <= M: column t and column t^p agree mod p (Fermat y^p = y mod p)
    => p | n.  [This is the substitute for "restriction to the Frobenius graph".]
  - sharper local lower bounds: replacing t^{2p} by (t^p - t)^2, and in general
    the column for t^j gives at least j/p copies of p (after integral basis
    changes at p), so  sum_p (1/p)(sum_{j<=M} j) log p  on the left;
  - total degree d = (M+1)M/2 = sum_{j<=M} j; |n| <= H^d;
  (1.5):   sum_{p<=M} (1/d) sum_{j<=M} (j/p) log p <= (1/d) log|n| <= log H.
  Coefficient of log p is in [1/p - M/d, 1/p]; sum_p log p/p = log M + O(1).

### A3. Where the excess enters (§1.2.2, (1.6)-(1.10))
Fix large prime q (later: splits in K etc.), x -> infinity, M ~ q^x. Keep only
primes in (x, qx]:  PNT gives sum_{x<p<=qx} (log p)/p = log q + o(1).
If RH fails, a zero off the line produces a set E = union of intervals of total
log-length <= log q such that
   sum_{p in E} (log p)/p >= log q + delta   (excess delta > 0 persists under dilation).
Take integers in [0, H) with H = q^{m+A} so that log H = m log q + A log q.
If the multiplicity m could be obtained for every p in E while keeping the upper
bound (1.5), then
   m(log q + delta) <= m log q + A log q   =>   m delta <= A log q.    (1.10)
Since delta (normalised by the persistence, Lemma 3.3) can be arranged with
m delta -> infinity while A grows with A log q < m delta, contradiction.

### A4. How the multiplicity m is obtained: tensors (§1.2.2 "Creating multiplicity")
Raising the Vandermonde to the m-th power scales both sides and gives nothing.
Bombieri's two uses of Frobenius over Z split into two different primes:
  - at each counted p: a^p = a mod p (the "restriction to the Frobenius graph"),
    used to make the determinant divisible by p;
  - at the auxiliary prime q: if m is a power of q, a base-q digit b satisfies
    b^m = b mod q ("Frobenius at q" supplies the m-th power), while
      y = q^m (v - b^m) + q^m b^m,   w := q^m(v-b^m), z := (qb)^m,
    keeps all q choices of v open (rank gain q) and introduces an m-th power z.
The m factors of b^m are expanded; terms are selected by *positions of the indices
in a plane* (arithmetic tensor geometry): computing with the *placements* of tensor
legs instead of a single determinant retains the rank increase while giving
multiplicity m at each p in E.
- "rank increase" = nonvanishing in Bombieri (compare (1.11): the 2x2 matrix
  [[1,0],[1,0]] mod q^m vs [[1,0],[1,q^m]] at the integers: rank 1 vs 2).
- The local analysis is a tag test (Definition 5.3): at an unramified prime p
  with Frobenius h^{-1}, one asks for a "tag" of order m at p; the Dwork splitting
  function (as in Dwork's splitting function, §9) uses z^p = z mod p to correct
  an exponential generating series; the coefficient of degree j has a p-adic
  valuation that yields the tag.

### A5. The two bounds and the contradiction (Fig 2.2, Thm 5.5, Thm 5.6)
Regular data (Def 3.2): K/Q Galois of degree d, h in G=Gal(K/Q), prime q splitting
completely with principal prime (pi); bands L, H subset [m^{-beta}, m] (m = q^u <= X^a,
a = 1/2 - eps); L a fundamental domain for multiplication by q^Z, |L|_log = log q;
H has ~log m components.
Prime excess (Lemma 3.3 / (3.4)): for a zero off the line, regular data exist with
   sum_{p unram, s p/X in L, Frob_v = h^{-1}} [K_v:Q_p]/d * (log p)/d
        > log q + m^{-1+eps}.
Notice the excess over the "main term" log q is delta = m^{-1+eps}; multiplying by
the multiplicity m gives m^{eps} -> infinity, which is what beats A log q.
Then:
  - Thm 5.5 ("arithmetic upper bound"): given the prime excess (3.4), every
    admissible family T satisfies  e(T) <= o(1), where
    e(T) = ( J(T+) - H(T) - B_low ) / n   (excess per output; n = #outputs).
  - Thm 5.6 ("geometric construction"): using only lengths/gaps/covering of the
    bands, there is an admissible T with  e(T) >= c0 A - o(A).
Contradiction (A -> infinity).  RH / ERH follows.

## Part B. Imitation for EH_Λ(θ>1/2)

### B1. The hypothesis as an excess
EH_Λ(θ>1/2) fails iff for some A and infinitely many N,
  sum_{q<=N^theta} max_{y<=N} max_{(a,q)=1} |psi(y;q,a) - y/phi(q)| > N / log^A N.
There are ~N^theta moduli, so some q<=N^theta, a, y has discrepancy
  D := |psi(y;q,a) - y/phi(q)| >= N^{1-theta} / log^A N.
Passing to the log p/p-weighted count over the band [1,y] (partial summation):
  sum_{p<=y, p=a(q)} (log p)/p - (1/phi(q)) log y  ~  N^{-theta} / log^A N =: delta.

### B2. Run the template
Try Def 3.2 with q (same symbol, the modulus) and m <= N^{1/2-eps}; need
the arithmetic upper bound to accept the excess delta.  Theorem 5.5 receives the
excess through (3.4): the required normalisation is
   m * delta >= m^{eps'}   (or at least > A log q),   delta >= m^{-1+eps}.
But here  m * delta <= N^{1/2-eps} * N^{-theta}/log^A
             = N^{1/2 - theta - eps} / log^A -> 0   because theta > 1/2.
Equivalently: for theta>1/2 the EH-excess N^{-theta} is below the square-root
scale N^{-1/2}: the template can only detect an excess of size >= X^{-1/2+eps}
(a zero slightly off the line), not an excess of size X^{-theta}, theta>1/2.
=> NO contradiction from the ERH mechanism.

### B3. The structural defects (not just the exponent)
(i) The band construction is built for one fixed prime structure (fixed q, fixed
    Galois data). EH averages over ~N^theta moduli: need tensor bounds uniform
    over that family, absent in the method.
(ii) "Vanishing at p" = p | n comes from Fermat y^p = y mod p, which holds for
     EVERY p.  There is no version restricted to p = a (mod q)
     (no elementary identity forcing a fixed integer to vanish only at primes in
     a given residue class).  The only route to a class is character orthogonality
     (1/phi(q)) sum_chi conj(chi(a)) S(y,chi); that spreads an excess delta over
     phi(q) characters, another loss of size <= q <= N^theta, and each S(y,chi)
     is an individual (GRH-type) object that only gives |S| <= sqrt(N).
(iii) Uniformity requires q up to N^{1/2} at least just to reach the barrier
      m ~ X^{1/2}; even with q fixed, the degree bound log H = m log q + A log q
      forces A log q < m delta, and m delta -> 0 for theta>1/2.

## Part C. Imitation for linear-forms-in-μ (and Λ×μ)

The template uses three features that μ-correlations do not have:
 (a) divisibility: n != 0 has a product formula; p | n is detectable. For a product
     such as Q(g) = prod_i (a_i + g M_i), "detecting p" would mean p | Q(g);
     but there is no single auxiliary integer n with a degree/height bound, because
     the object would depend on g (number of outputs = N, height = ...), and the
     multiplicity construction (Dwork at q, tags) requires a fixed tensor whose
     entries are polynomials of bounded degree in the data.
 (b) monotone one-sided bounds: tensor valuations are one-sided; a μ-correlation
     is signed (needs cancellation, not an excess).
 (c) the "rank increase / nonvanishing" step has no analogue: μ takes values
     0, +/-1, not a function with high vanishing order.
A literal transcription would ask for:
   - a "band excess" statement for the set where the linear forms are squarefree,
     i.e. sum_{g in E} 1[p^2 || Q(g)] vs expected ~ |E|/p^2, with excess of size
     >= m^{-1+eps};
   - this is exactly an averaged level-of-distribution statement (the sought-after
     large sieve beyond level 1/2, via the second moment over p^2), so nothing is
     gained: the tensor machinery would have to solve the same problem first.
No viable imitation found.

## Summary
The tensor method is powerful exactly where a single fixed finite structure has an
excess of size >= X^{-1/2+eps} (zeros off the line, Deligne-type bounds). Our two
targets sit on the other side of the square-root barrier:
 EH_Λ(theta>1/2) needs averaged cancellation at scale N^{1-theta} < N^{1/2};
 linear-forms-in-μ needs signed two-point correlations.
Imitating the template reproduces the barrier quantitatively (m delta -> 0) and
structurally (no Frobenius for p = a mod q, no product formula for correlations).
