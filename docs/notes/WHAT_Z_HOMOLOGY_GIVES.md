# What the Z homology machinery currently gives

Summary of concrete output from the integer Mobius incidence / exterior
homology and its Alpoge-D/Cartier enhancement.

## Exact results / verified identities

1. **Divisor order complex = mu.**
   For n>=2, let P_n={d:1<d<n, d|n} and Delta(P_n) its order complex.
   Then
      reduced Euler characteristic Delta(P_n) = mu(n).
   Verified for n=2..500 in scripts/z_homology_probe.py (0 mismatches).
   For squarefree n=p1...pr (r>=2), Delta(P_n) ~ S^{r-2}, so reduced
   homology is one-dimensional in degree r-2; nonsquarefree n give zero
   reduced Euler characteristic (and contractible complexes in the tests).

2. **Exterior algebra identification.**
   Associating [n]=e_{p1} wedge ... wedge e_{pr} to squarefree n (r=omega(n)),
      H_{r-2}(Delta(P_n);Q) ~= Q*[n]
   and the global Mobius class is
      prod_p (1-e_p) = sum_{squarefree m} mu(m)[m].
   The interval sum sum_{m in I} mu(m) is the alternating parity trace of
   the truncated sum V_I=sum_{m in I,sqfree} mu(m)[m].

3. **Prime suspension T_p.**
   T_p([m])=e_p wedge [m]=[pm] for p not| m;
   for p| m, T_p=0.  It raises degree by one and gives
      mu(pm)=-mu(m) (p not| m),  mu(pm)=0 (p|m).
   Verified for 252 squarefree/prime pairs in z_homology_probe (0 mismatches).

4. **Log operator L and Dirichlet generating class.**
   Define L(e_p)=(log p)e_p; then L([m])=(log m)[m] and
      exp(sL)([m])=m^s[m].
   The Euler product expansion with weights is
      prod_p (1-p^{-s} e_p) -> sum_{squarefree m} mu(m)m^{-s} = 1/zeta(s).
   Under T_p: L T_p = T_p(L+log p).

5. **Alpoge D / Cartier on q-graded homology.**
   Embed [m] |-> [m]q^m and let D=q d/dq.  Then
      D([m]q^m)=m[m]q^m,    D T_p = p T_p D.
   D commutes with incidence boundary (fiberwise m).  Mod p:
      D_p(q^{pm})=0,   Cartier C(q^{pm})=q^m,
   giving the characteristic-p pth-power kernel/Cartier structure on the
   integer homology from Alpoge's derivative.

6. **Exact divisor-switching / hyperbola identities.**
   Integer Mertens/box sums satisfy exact recurrence identities from
   Mobius inversion and complementary divisors (integer analogue of the FF
   degree-cutoff/affine-fibration recursion).  These are exact but give no
   square-root cancellation by separate bounds.

## What this machinery does NOT give

- No analytic bound on interval sums: the homology rank is large
  (~#squarefree integers), and mu is an alternating Euler characteristic,
  not a small-dimensional trace.  No small-model/Morse compression is known.
- No upper bound on the HS/second moment or pair-correlation quadratic form:
  prime suspension T_p and D/Cartier are injective/diagonal; they do not
  couple m in an additive interval (n+m=N) or cancel classes across m.
- No finite-dimensional pure cohomology with uniform Betti bounds (obstacle 1);
  the exterior algebra is infinite/large rank and no weight/purity bound applies.
- No direct proof of AC2/EH_Lambda or twisted EH_mu.

## Useful interpretations

- The homology gives a canonical algebraic model of 1/zeta(s), mu parity,
  and prime suspension on integers, matching the FF incidence complex.
- It provides a clean place to test spectral/rank-trace/group actions and
  finite probes, and explains structurally why the missing input is a
  small-model/cancellation theorem rather than an algebraic identity.
