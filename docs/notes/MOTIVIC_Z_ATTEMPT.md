# Following Weil and Grothendieck: motivic attempt over Z

We revisit the Z-side using Grothendieck's motives / Weil cohomology as the
organizing principle, to see whether the function-field proof (pure weight
Frobenius traces -> square-root cancellation, linear forms in mu) can be
transformed to Z.

## 1. What the FF proof uses motivically

Over F_q[t], the key objects are explicit rank-one sheaves and trace functions:

- Stickelberger/Pellet: for squarefree f,
      mu(f) = (-1)^{deg f} chi(Disc(f)) = 1/S * chi(w+g)  (SS Lemma 3.2);
  this is the Frobenius trace of a **pure weight-0 rank-one quadratic
  character sheaf** on an affine line (translation parameter s in f=r+s^p M).
- The derivative kernel g -> g' (p-th powers) is the Frobenius graph; the
  smooth family over F_q is handled by Grothendieck-Lefschetz/Verdier duality.
- Short character sums over affine boxes are traces of Frobenius on
  cohomology of lisse sheaves; Deligne's purity gives the bound
      |sum_h chi(f+h)| << q^{(1-beta)t}  (SS Cor. 2.7)
  with Betti numbers polynomial in the conductor.
Thus the core engine is:
  explicit **pure-weight** sheaf -> cohomological trace bound -> square-root
  cancellation uniformly in boxes.
The SS linear-forms theorem and bagshaw's EH estimates are built by combining
this engine with the p-th-power derivative and character orthogonality.

## 2. The motivic object attached to integer mu and Lambda

In the Z-world, the Dirichlet series of mu is
    1/zeta(s) = prod_p (1 - p^{-s}).
Formally this is the Euler product of a **virtual motive**
    M_mu = H^0(Spec Z) - Tate(1),   (local eigenvalues 1 and p,
    weights 0 and 2).
Unlike the FF discriminant sheaf, M_mu is NOT pure of one weight: its local
Frobenius eigenvalues have weights 0 and 2, on opposite sides of weight 1.
An alternating sum of pure pieces is not a pure motive; Weil's RH/weight
bounds apply to the individual pure pieces, not to the coefficient function
mu(n) on intervals.

Similarly Lambda(n) is the coefficient function of -zeta'/zeta, which is
built from all powers of the Tate motive (or from all zeros of zeta via the
explicit formula); it is not a single finite-rank pure motive either.

Consequences:
- There is no Weil bound "|sum_{n<=N} mu(n) ...| <= C N^{1/2}" coming from
  a pure weight-1 cohomology class; cancellation in mu intervals is governed
  by the zero-free region/RH of zeta (for the single sum) and by zero
  correlations (for products).
- The product Lambda(n) mu(n+h) corresponds formally to a Rankin-Selberg /
  tensor object M_Lambda (x) M_mu. Its Euler factors are products of local
  factors, but:
    (i) M_mu is mixed (weights 0,2), not pure;
    (ii) the coefficients of the tensor L-function are correlations over
         divisors, not the pointwise product Lambda(n)mu(n+h);
    (iii) even GRH for the tensor L-function controls its zeros, not
         individual short-interval correlations at a fixed shift (Chowla
         remains a separate issue, as seen in Hughes/LWW).
So a naive Grothendieck purity argument cannot produce the FF
discriminant-character cancellation for integer mu.

## 3. Trying to build a pure motive for the product correlation

In the FF proof, the sheaf lives on a **one-dimensional parameter space**
(the variable s in g=r+s^p, or g itself), and cohomology of that parameter
space gives square-root cancellation when summed over all g in a box.

Over Z, one could try to build a motive X over Z whose F_p-points (for
varying primes p) encode the integer pairs (n,n+h) with mu(n)mu(n+h) or
Lambda(n)mu(n+h).  For this one needs an algebraic family over Z whose
local Frobenius traces equal arithmetic values of mu at integers n up to N.
No such finite-type variety is known:
- Reduction mod p only sees n mod p and the factorization of polynomials in
  n mod p, not the parity of the total number of integer prime factors of n;
- mu(n) depends on primes up to n (all p<=n), so a single mod-p reduction
  cannot distinguish n prime from n a product of two large primes (parity
  barrier);
- encoding all p<=n would require an infinite-dimensional/absolute site,
  i.e. a cohomology theory for Spec Z with a Frobenius-like operator whose
  traces are factorization functions.  Grothendieck's motives over Q
  (with local Frobenii at each p but no global Frobenius) do not provide
  such an operator.

## 4. Standard conjectures / pure motives and pair correlation (AC2)

Weil's work and Grothendieck's standard conjectures concern positivity of
correspondences and the existence/behavior of pure motives.  They would
imply weight bounds for each Frobenius trace of a fixed motive at a prime p.
They do NOT imply:
- averaged-over-p bounds beyond GRH (EH_Lambda beyond 1/2): this requires
  controlling Frobenius traces **uniformly over a family of ~N^{theta}
  surfaces/moduli** and their pair correlations;
- pair correlation of zeros of Dirichlet L-functions (AC2): this concerns
  the distribution of zero ordinates of the same L-function, i.e. two-point
  statistics of Frobenius eigenvalues, not the weight bound/positivity of
  one motive.  Even knowing every eigenvalue has modulus sqrt(q) (Deligne/
  RH) does not control its argument/phase correlations.
- deterministic phase cancellation for a fixed q: standard conjectures give
  Betti numbers/weights, not cancellation between individual Frobenius
  eigenvalues at one prime.

Thus the Grothendieck/Weil framework predicts the **form** of the desired
bounds (square-root cancellation on the cohomological pieces) but does not
provide the missing averaged family or phase-cancellation theorem.

## 5. What a genuine motivic transformation would require

To transfer the FF theory to Z via motives, one would need a new structure
with all of:
(M1) an absolute Weil cohomology (or arithmetic cohomology) for Spec Z /
     integers whose Frobenius traces encode mu(n) on intervals (not just
     mod p residue classes);
(M2) a purity/weight theorem for the tensor object controlling
     Lambda(n)mu(n+h), giving square-root cancellation uniformly in
     arithmetic progressions of growing modulus;
(M3) a family/lefschetz theorem averaging over moduli to give the averaged
     EH/AC2 bounds.
None of (M1)-(M3) exists in current mathematics:
- etale/Weil cohomology over F_p yields (M1) only after reduction mod p,
  losing the global integer n;
- Hodge/crystalline/prismatic/rigid cohomologies give the same finite-field
  traces, not integer factorization;
- Grothendieck motives over Q give local Frobenii but mixed weights for
  zeta^{-1}; standard conjectures remain unproved and would not supply
  (M2)-(M3);
- Alpoge's theta-lift/OpenAI tensor geometry prove RH-level purity of
  individual L-functions but do not construct the absolute cohomology or
  the pair-correlation/family averaging required for (M1)-(M3).

## 6. Status

This motivic attempt explains structurally why the FF proof does not
transfer: the FF discriminant-character sheaf is pure and lives over a
one-dimensional affine parameter space; integer mu is the coefficient
function of a mixed virtual Tate motive (1/zeta) with no finite-type
parameter space whose Frobenius traces recover it uniformly in n.  Following
Weil/Grothendieck therefore points to the same two open Z inputs:
  (1) averaged moduli pair correlation AC2 (EH_Lambda), and
  (2) a two-point Lambda x mu estimate in growing modulus/shift,
with no new cohomological construction currently available.
