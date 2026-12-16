# Can Galois action improve the function-field results?

Short answer: Galois/Frobenius action is already the engine of the
function-field proof (Stickelberger discriminant character, Deligne purity,
vanishing cycles, trace formula). There are a few concrete places where a
sharper Galois/cohomological bound could improve constants or exponents, but
none is currently proved; the main remaining FF gaps are not simply missing
Galois input.

## 1. Where Galois action is already used

Over F_q:
- mu(f) for squarefree f is the sign of the Frobenius permutation of roots,
  equivalently the quadratic character of Disc(f);
- the substitution f=r+s^p makes the derivative independent of s, reducing
  Frobenius action to a Dirichlet character in s (SS22 Lemma 3.2);
- Deligne/Weil purity on the corresponding sheaf on A^1 gives square-root
  cancellation q^{D/2} in SS22 Prop. 4.3 / Thm 4.5 / Cor. 6.1;
- Bagshaw's bilinear Kloosterman sums use the same Frobenius/Weil bounds.

Any further Galois action in the same direction means: improve the bounds on
cohomology dimensions/Betti numbers, reduce common discriminant factors, or
find cancellation in multi-variable discriminant sums. The trace formalism
itself is already applied at full strength.

## 2. Possible improvement A: exact cohomology/Betti in SS22 Prop. 4.3

The exact-degree route replaced SS22's crude degree bound by
    deg E_i <= max{d_v-1+2m_i, k_i+m_i-1}
for the discriminant radical E_i, and gave R_actual=112 (=4(1+theta')/(1-2theta')
at theta'=9/19). Jointly with Bagshaw's q-condition this gives p>127276 and
4515 residual fields, short of q>75353 p^2.

A Galois/cohomological improvement could be:
1. bound deg gcd(E_1,E_2) away from the sum deg E_1+deg E_2; the product sheaf
   only sees the union of ramification divisors, so common branch points are
   double-counted by the degree sum;
2. use exact Betti numbers of the rank-one discriminant/Kummer sheaves instead
   of the degree bound deg E;
3. use geometric monodromy of the pair of forms to show the tensor product
   sheaf has smaller H_c^1 than the sum bound.

What is needed numerically: at the joint optimum one needs both the SS22
degree factor and the Bagshaw factor below sqrt(75353)/e ~ 101. The current
exact-degree factor is 112 and Bagshaw's is ~131. An overlap/Betti saving of
about 10% in R_actual, or an independent gcd bound, could lower the E=3
residual threshold substantially. However:
- worst-case gcd(E1,E2) can be as large as O(n) because the derivative
  discriminants satisfy a relation D2 = d^2 D1 + (lower-order combination),
  so a uniform pointwise gcd bound of size o(n) is not automatic;
- an averaged gcd bound over F,k,d,c0 would require an additional
  two-variable character-sum/counting theorem (a Frobenius trace on an
  auxiliary variety) and has not been proved;
- exact Betti numbers for a growing-degree discriminant complement may grow
  rapidly (configuration-space cohomology), so replacing degree by Betti rank
  is not guaranteed to improve the q-condition.

Status: concrete, but open; likely gives constants rather than removing the
need for a new averaged energy/overlap estimate.

## 3. Possible improvement B: Bagshaw's 9/10 averaged inversion energy

Bagshaw's bottleneck is the averaged energy
    sum_{deg F=r} E_{F,k}^{inv}(m)
for k=2, bounded by q^{r+m(2+eps)} + q^{m(4+eps)}.
The second term is the expected count of tuples (x1,...,x4) with a nonzero
polynomial P(x) divisible by F; it is sharp for an unweighted tuple count.

Could Galois/Frobenius cancellation in the Möbius weights improve it?
Expanding E_{F,k}^{inv} as a character sum over F and using mu as a
discriminant character gives a Frobenius trace on a product of discriminant
sheaves in several polynomial variables. Deligne purity would give a
square-root bound in the total number of variables, but:
- the ambient polynomial space has dimension proportional to m, and the
  discriminant hypersurface complement has Betti numbers growing with m;
- the desired improvement is an exponent change from 0.9 to <0.8898 in a
  sum where the unweighted main term is already q^{0.9n+o(n)};
- SS22's uniform linear-forms theorem avoids full discriminant cohomology
  precisely via the derivative/translation trick; applying full Galois trace
  bounds here would require uniform Betti estimates that are not available.

Our earlier minimax check (`SHARPER_ENERGY_ATTEMPT.md`) showed k=1 exact
energy does not lower the 9/10 minimax; small-j improvement reduces to
two-point Möbius correlation in AP. Galois purity does not bypass those
reductions.

Status: no improvement currently; a new averaged bilinear Kloosterman/energy
theorem or a uniform high-dimensional discriminant Betti bound is needed.

## 4. Possible improvement C: twin-prime constant 211540 -> 75353?

The twin threshold loss comes from the restriction
    tilde_epsilon, tilde_delta < 1/alpha_0 = (1-theta')/theta'
in SS22 Thm 4.5 for two forms of the same modulus degree e. This is a
hypothesis on the range d>=epsilon m_i in the linear-forms theorem, not a
weakness of the Frobenius/Weil bound itself. Improving it would require a
uniform short-character/linear-forms estimate without that modulus-degree
loss (or a different slicing of the two-form product). Galois action in the
same cohomological framework can at best sharpen Betti/error constants; it
does not remove a range restriction unless the underlying uniform estimate is
strengthened.

Status: open; not directly a Galois-action problem.

## 5. Possible improvement D: Lemma BC / coprime-restricted boundary

The remaining Goldbach exact-threshold gap is the coprime condition
(k,z)=1 in mu(kz)=mu(k)mu(z). In the Galois picture, (k,z)>1 means a prime P
where both the modulus polynomial k and the shifted factor z vanish; in the
discriminant-character model this is a collision of the modulus root and a
root of z. Inclusion-exclusion over P|k introduces higher-degree moduli kd
and loses the SS22 range condition, as recorded in earlier notes.

A Galois/cohomological attack would need a uniform trace bound for the
product sheaf with growing conductor (including the diagonal collision
locus). That is essentially the UABS/S2 second-moment target:
    S_2(F,e)=D(F,e)+Off(F,e),  Off(F,e)<<q^{n+o(n)}.
The diagonal D is unconditionally q^{n+o(n)}; the off-diagonal is a
two-point discriminant-character correlation in a constrained affine box.
Deligne purity on a single sheaf does not control this product because the
cohomology rank/Frobenius weights are not uniformly bounded in the growing
modulus degree. This matches the Z-side obstruction (no finite-conductor
pure sheaf for the product).

Status: open; the missing ingredient is a uniform product-sheaf/cohomology
bound, not merely applying Frobenius purity.

## 6. Possible improvement E: fixed-q residual fields via Galois?

For each residual field F_q below the threshold (E=3, 75353<p<127277, etc.),
q is fixed but huge. Could one exploit the actual Galois/Frobenius action of
that fixed finite field (e.g. exact Frobenius eigenvalues of the sheaves) to
prove the needed asymptotic in n? In principle a fixed-q proof may allow
constants depending on q; the obstruction in SS22's q-condition is only a
sufficient condition, and for fixed q one could attempt a sharper effective
Weil bound with exact Betti numbers or a direct L-function/pole analysis.
However:
- the q-condition's constants depend on characteristic p and the number of
  forms; exact Frobenius eigenvalues of high-genus curves over F_q are not
  known explicitly for these families;
- one would need uniformity in degree n and all F, so finitely many
  computational field checks do not suffice;
- the exact-degree + Bagshaw residual reduction already saturates the current
  uniform degree bound.

Status: not available by current Galois methods; would require a genuinely
sharper fixed-characteristic cohomological estimate.

## 7. Verdict

- Galois action is already fully exploited in the FF proof; it supplies the
  square-root cancellation that makes the asymptotic theorem work.
- The remaining FF gaps (exact constant 75353, twin constant 211540,
  residual 4515 fields) are constant/range/averaging gaps at the limits of the
  current uniform cohomological estimates, not a failure to use Frobenius.
- The most concrete Galois/cohomology project is to bound the overlap
  gcd(E1,E2) or exact Betti ranks in SS22 Prop. 4.3, aiming to lower the
  degree factor R_actual=112 toward <=101. That is a well-defined algebraic
  geometry calculation, but no proof is currently available; it would improve
  the exact-threshold residual only if combined with Bagshaw's q-factor or a
  separate fixed-q/asymptotic argument.
- Improving Bagshaw's exponent or the twin modulus-degree range requires new
  averaged bilinear/character-sum estimates; Galois purity alone does not
  provide them.
