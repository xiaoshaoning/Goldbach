# Can the exact threshold q>75353 p^2 be recovered via SS22?

We checked whether parameter optimization, the existing Sawin--Shusterman
Goldbach theorem, or finite-exception handling can recover the paper's exact
threshold from the asymptotic proof (`FF_SS22_ASYMPTOTIC_PROOF.md`).

## 1. Parameter obstruction from SS22 Theorem 4.5 (`n_forms=2`)

Let theta' in (0,1/2).  For the middle-range-empty argument one needs
    delta <= (1-2 theta')/2,
    eps   <= delta/(2 theta' + delta)   (from 2delta >= 4 eps theta'/(1-eps)),
and SS22 Theorem 4.5 has the q-condition
    q > (p * n_forms * e / m0)^{2/(1-2 beta)},   (e=exp(1))
    m0 = min{eps/(eps+2), eps*delta/(eps+delta)},
with n_forms=2 for the long-divisor two-mu forms (and 1 for short).

Maximising m0 under the coverage constraints gives:
- m0 increases as theta' decreases, but Bagshaw's FF-EH theorem requires
  theta = 1-theta' < 1/2 + 1/38, i.e. theta' >= theta'_min := 1/2 - 1/38
  = 0.473684...;
- at theta'=theta'_min, delta_max=(1-2theta')/2=0.026315..., eps_max=
  delta_max/(2theta'+delta_max)=0.027027..., and m0_max=0.013333....

For E=3, the n_forms=2 q-condition becomes
    p^3 > (p * 2 * e / m0)^2  =>  p > (2e/m0)^2.
At the absolute maximum m0=0.013333, this requires p > 166254.
But the main threshold q>75353p^2 allows every prime p>75353 at E=3.
Hence for primes p in (75353,202500), the SS22 Theorem 4.5 proof cannot
work for any admissible theta',eps,delta.  This is a structural parameter
shortfall (factor ~(202500/75353)^{1/2} ~1.64 in the required min),
not fixed by small optimization.

The existing Sawin--Shusterman Goldbach/twin theorem (Ann. Math. 2022,
Thm 1.1/Remark 1.2) covers q>685090p^2, corresponding at E=3 to
p>685090.  Thus the interval 75353<p<166254 (and even 166254<p<685090
where our proof succeeds but SS22's own main theorem does not) is not
covered by either result at E=3.  (Our proof with optimized m0 covers
p>166254; SS22 main theorem covers p>685090; union leaves
p<166254 only, but that is still a large finite set.)

Similar residual gaps occur at other small E:
- E=4: our proof needs p>~600; main threshold allows p>275; SS22 main
  theorem needs p>827; residual primes p in (275,600);
- E=5: our proof p>~83; SS22 main p>~88; main allows p>43; residual
  small primes 43..83;
- E=13,14 with p=3: our q-condition fails
  (3^{11}=177147 and 3^{12}=531441 versus (26/m0)^2~3.8e6 and
  (28/m0)^2~4.4e6), and SS22 main threshold q>685090p^2 fails
  (177147,531441 <685090); these two fixed fields are not covered by
  either proof.  (E>=15,p=3 exceeds 685090p^2 and is covered by SS22's
  own theorem; E<=12 cases have larger p thresholds and are finite.)

## 2. What would recover the exact threshold?

1. **Sharper SS22 Prop. 4.3/Thm 4.5 constants.**  Removing or reducing the
   factor n_forms=2 (or improving the threshold (2E/m0)^2) below
   ~(3/m0_max)^2 would make the E=3 window disappear; even factor 1
   plus theta'=0.4737 gives requirement p>(3/0.01333)^2~50625<75353,
   covering E=3.  The SS22 q-condition factor n_forms appears in their
   proof bookkeeping; a sharpened multi-linear-forms constant could
   close the gap, but is not available in the published theorem.
2. **Handle the finite residual fields separately.**  The residual set is
   finite but includes tens of thousands of primes at E=3 (and several
   thousands at E=4), plus fixed fields (3^{13},3^{14}) etc.  A separate
   asymptotic in n at each fixed q is needed; finite computation for
   bounded n cannot settle it.
3. **Use another product/multi-mu linear-forms theorem** with weaker q
   threshold, or a different divisor split (e.g. multi-variable version
   of SS22 Thm 4.5) that avoids n_forms=2 at the boundary.

## Conclusion

The asymptotic theorem (all sufficiently large q, E>=3) is proved, but the
exact uniform threshold q>75353p^2 cannot be recovered by optimizing
epsilon,delta,theta' inside SS22 Theorem 4.5, nor by invoking the published
SS22 main theorem q>685090p^2: explicit finite residual ranges of (p,E)
remain.  Closing them requires sharper multi-linear-forms constants or a
new finite-exception argument.

## 3. Where the `n_forms` factor really comes from in SS22

In the proof of SS22 Proposition 4.3, the factor `n_forms` enters through
Eq.~(4.24): the degree of the discriminant/resultant polynomial
`E_r = prod_i E_r^{(i)}` for the product of `n` linear forms is bounded by
    d(E_r) <= n * max_i( ... )  <= n * max{d+2d/epsilon, d/delta+d/epsilon},
and therefore
    eta = t/d(E_r) >= min{epsilon/(epsilon+2), epsilon delta/(epsilon+delta)}
                       / (p * n_forms).
The final condition `q > (p n_forms E/min)^{2/(1-2beta)}` is obtained by
solving this inequality with `t=beta d`.

For `n_forms=2` this factor 2 is not an artifact of a union bound in the
statement; it reflects the degree of the product of two discriminants.
Removing it would require either:
1. a special degree bound `d(E_r^{(1)})+d(E_r^{(2)}) <= 1.22 max` for our
   paired forms (needed at `theta'=theta'_min` to make
   `p_min=(n_eff*3/m0)^2 < 75353`); but both discriminants are nonconstant
   and generically their degrees are comparable, so `n_eff` is near 2, not
   <=1.22;
2. a different decomposition of the long-divisor term into
   **single-mu** linear forms (so `n_forms=1`), which is not available for
   `mu(c)mu(F-dc)`;
3. a new multi-linear-forms theorem whose threshold depends on some other
   measure of the pair than the sum of discriminant degrees.

Thus merely "removing the factor 2" in the stated q-condition is not a
valid sharpening without proving a new resultant-degree / multi-form
estimate; the factor is intrinsic to the product-of-discriminants step.
For the `E=3` window `75353<p<166254`, no optimization of
`theta',epsilon,delta` inside SS22 Thm 4.5 can avoid this factor.

