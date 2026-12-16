# From UABS to a Mobius incidence homology: mapping and limit

We proposed extending UABS via a Mobius incidence/order-complex homology.
This note records the exact construction, the natural mapping to standard
cohomology, and finite tests.

## Construction

For monic `f`, let `P_f = {g monic : 1 < g < f, g | f}` be the open divisor
interval and `Δ(P_f)` its order complex (chains `g_1|...|g_k`).  Classical
Mobius theory gives
    mu(f) = \tilde\chi(Δ(P_f)).
For a family `f=Q-h`, `h in M_D`, define
    C_j(Q) = ⊕_{h in M_D} \tilde C_j(Δ(P_{Q-h})).
Then
    \tilde\chi(C_•(Q)) = sum_{h in M_D} mu(Q-h) = S(Q).

This is a legitimate finite chain complex; its Euler characteristic equals
the affine-box Mobius sum.

## Natural mapping to standard cohomology (Stickelberger/crosscut)

- Stickelberger's theorem gives
      mu(f) = (-1)^{deg f} chi(Disc(f)),
  i.e. the reduced Euler characteristic of the divisor-interval order
  complex equals the trace of the rank-one quadratic/Kummer local system on
  the discriminant double cover.
- Concretely, for squarefree `f` with `r=omega(f)` prime factors, `Δ(P_f)`
  is homotopy equivalent to a sphere `S^{r-2}` (rank-one reduced homology);
  the parity `(-1)^r` is the sign character of the discriminant double
  cover.  Thus the natural map sends the incidence homology to the
  cohomology `H_c^*(U,ℒ)` of the discriminant complement `U=A^D\{Disc=0}`.
- Under this mapping the huge direct sum `C_•(Q)` is a chain model for the
  rank-one discriminant sheaf (with Frobenius trace `S(Q)`); its homology
  ranks are governed by the same Betti numbers `b_i(U,ℒ)` that Deligne/
  Pan--Zhang--Zhang/Hu--Teyssier bound by `O(d^D)`.

## Why the mapping does not produce UABS

1. **Naive homology rank is large.** For squarefree `f`, each fiber
   contributes one homology class in degree `omega(f)-2`; over the box the
   total homology rank is the number of squarefree `Q-h` (plus non-squarefree
   cancellation).  This is typically `~q^D`, not constant.
2. **Cancellation is Euler-characteristic, not homological.** The small
   value `S(Q)` arises from alternating signs across chain degrees/pairs
   `(h,f)`, while the actual homology classes at each degree do not cancel;
   `sum_h mu(Q-h)` is an Euler characteristic, and converting an Euler
   characteristic into a `q^{D/2}` bound needs the same Frobenius-phase
   cancellation as before.
3. **Small-model theorem missing.** A useful new homology would need a
   uniform discrete-Morse matching/compression reducing `C_•(Q)` to a complex
   of rank `poly(d)` with the same Frobenius trace.  No such matching is
   known; the explicit `S_d`-invariant/full coefficient-space Morse matchings
   do not respect the fixed-high-coefficient slice.
4. **Weil-axiom comparison.** If the incidence complex is realized by an
   actual variety/sheaf over F_q satisfying the Weil axioms, its zeta
   function must agree with the standard one; its Betti denominator cannot
   be smaller than the true Betti number `~d^D` for generic degree-`d`
   discriminant hypersurfaces (sharp Betti bounds of Pan--Zhang--Zhang).

## Finite probe (`homology_incidence_probe.py`)

Verified the order-complex Euler identity on all monic `f` with `p=3,d<=5`
(363 polys) and `p=5,d<=3` (155 polys): **0 mismatches** between reduced
Euler characteristic of `Δ(P_f)` and `mu(f)`.  For small boxes:
- `p=3,d=4,D=2`: 9 fibers, `sum mu=3`, naive total Betti rank `13`;
- `p=3,d=5,D=2`: 9 fibers, `sum mu=3`, naive total Betti rank `15`.
This illustrates the large alternating cancellation (Betti rank `13/15`
vs Euler char `3`).

## Conclusion

The incidence homology is a correct chain model whose Euler characteristic
is the desired Mobius sum, and it maps naturally via Stickelberger/crosscut
to the rank-one discriminant sheaf.  It does not itself yield a smaller
Betti/Frobenius representation; any proof via this route still needs a new
uniform small-model/vanshing/cancellation theorem (equivalent to UABS).

## Order-complex-to-divisor-switching transformation

Swapping the chain sum over the open divisor interval with the sum over `h`
gives an exact **degree-cutoff divisor identity**.  Using
`mu(f) = -1 - sum_{1<deg g<deg f, g|f} mu(g)` and the total μ-sum identities
over monic polynomials,
- `sum_{deg g=1} mu(g) = -q`;
- `sum_{deg g=r} mu(g) = 0` for `r>=2`,

the `r<=D` terms cancel the constant `-q^D` term exactly, leaving
    S(Q) = - sum_{h in M_D} sum_{g | Q-h, D < deg g < d} mu(g)
         = - sum_{D < deg g < d} mu(g) N_Q(g),
where `N_Q(g)=#{h in M_D : g | Q-h}` equals `q^{D-r}` for `r<=D` and is
`0 or 1` for `r>D` (exactly the unique remainder if it is monic degree D).

Check: `p=3,d=5,D=2,Q=t^5`: direct S=3 and RHS=3.

Interpretation:
- This is the homological/divisor-switching counterpart of the order-complex
  chain sum: only high-degree divisors `deg g>D` survive.
- Complementary divisors `e=(Q-h)/g` have degree `< d-D`; for `D>d/2`
  this turns the sum into a short-divisor sum, while at the boundary
  `D~d/2` both sides have degree ~d/2 and the same difficulty persists.
- It gives no uniform bound by itself; it is a new exact transformation of
  the UABS slice into a degree-cutoff divisor sum, and can be used to
  switch between low- and high-degree divisor formulations depending on D.

## Affine-fibration transformation when D >= d/2

For the high-degree divisor cutoff `r=deg g>D`, put `s=d-r` (complement
degree), so `1<=s<=d-D-1`.  If `D>=d/2`, then `s<=D` for all these terms.

For fixed monic `w` of degree `s`, the condition `Q-h=g w` with `h` monic
degree `D` imposes `d-D` linear conditions on the `r=d-s` lower
coefficients of monic `g` (match coefficients of degrees `D,...,d-1` of
`g w` to those of `Q-h`, with degree-`D` coefficient shifted by `1`).
Solving recursively from degree `d-1` downward gives a unique
particular `g_0(w)` plus `D-s` free low coefficients `u` (`deg u<D-s`).
The incidence variety is an affine space/bundle of dimension `D` over the
`q^s` choices of monic `w`, and we get the exact recursion
    S(Q) = - sum_{s=1}^{d-D-1} sum_{w in M_s}
             sum_{deg u<D-s} mu(g_0(w)+u).
Verified exhaustively for `p=3, d<=6` (2862 checks) and `p=5,d<=4`
(1375 checks), 0 mismatches (`affine_divisor_probe.py`).

This is a genuine affine-fibration map from the Möbius incidence homology:
each high-degree divisor stratum is an affine bundle, and the weight
reduces to a smaller `mu`-box of ambient degree `d-s`, free dimension
`D-s` (same codimension `d-D`).

**Why it still does not bound S(Q):** applying a uniform box bound
`M(d-s,D-s) <= C q^{(D-s)/2}` gives
    |S(Q)| <= C sum_{s=1}^{d-D-1} q^s q^{(D-s)/2}
             = C q^{D/2} sum_s q^{s/2},
which is dominated at `s=d-D-1` by `q^{(d-1)/2}`, losing `q^{(d-D)/2}`
(the codimension factor).  The signs across `s` are all the same in the
cutoff identity, so no cancellation occurs; canceling the `q^s` sum of
boxes would itself be the missing phased/affine-box estimate.  At
`D~d/2`, the sub-boxes are `D-s~1` and the ambient degree `d-s~D~d/2`,
so recursion ends at small boxes but with exponentially many `w` terms;
no uniform saving follows.

