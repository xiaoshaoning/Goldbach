# Parallel Mobius incidence cohomology on Z and the D/Cartier operator

This continues the idea of building a Z-side (co)homology parallel to our
invented function-field Mobius incidence homology (MOBIUS_HOMOLOGY_MAP.md),
now allowing Alpoge's derivative D to act on the integer side.

## 1. The integer incidence complex (exact parallel)

For an integer n>=2 let
    P_n = {d : 1 < d < n, d | n}
be the open proper-divisor poset and Δ(P_n) its order complex (chains
d_1 | d_2 | ... | d_k).  Mobius theory gives
    mu(n) = reduced Euler characteristic Delta(P_n).
For an interval/box of integers m in I (e.g. m=N-n, 1<=n<=N-...), define
    C_j(I) = direct sum_{m in I} reduced C_j(Delta(P_m)).
Then
    reduced Euler characteristic C_•(I) = sum_{m in I} mu(m).
This is the exact integer parallel of C_•(Q) over F_q[t]; no characteristic
p is needed for the incidence complex.

Finite check: `scripts/z_homology_probe.py` verifies
    reduced chi(Delta(P_n)) = mu(n),  n=2..500,
with 0 mismatches (max 976 chains at n=420 etc.); for squarefree n with
r=omega(n)>=2, Δ(P_n) is homotopy equivalent to a sphere S^{r-2}, whose
reduced homology is rank one in degree r-2, so mu(n)=(-1)^r is the parity of
the sphere dimension.

The FF Stickelberger/crosscut map sends this complex to the rank-one
discriminant sheaf over F_q.  Over Z there is no discriminant character
identity, but two structures are available:

### (a) Alpoge derivative D and additive grading
Attach the q-expansion differential algebra A=Z[[q]] with
    D = q d/dq,      D(q^m) = m q^m.
Put the box complex in bidegree by m:
    C_j(I;q) = direct sum_{m in I} C_j(Delta(P_m)) . q^m.
The incidence differential face maps preserve m, so D acts fiberwise by
multiplication by m and commutes with the incidence boundary:
    D d_inc = d_inc D.
Thus C_•(I;q) is a differential complex of D-modules.  Modulo p,
    D_p(q^{pm}) = 0,
so D_p kills p-divisible q-degrees and has the Cartier inverse
    C(q^{pm}) = q^m
on the p-th-power subcomplex.  This is the characteristic-p Frobenius-style
kernel/Cartier structure obtained from Alpoge's D on the Z side, parallel
to the Frobenius graph in F_q[T].

### (b) Prime-suspension operators
For a prime p not dividing a squarefree n, multiplication n -> pn raises
omega by one, hence
    Delta(P_{pn}) ~ suspension Delta(P_n)   (homology dimension +1),
and consistently mu(pn) = -mu(n) (the reduced Euler characteristic changes
sign).  Thus multiplication by a new prime acts as a degree-1 suspension
operator T_p on the integer incidence homology, with an exact sign/local
multiplicativity matching the FF Frobenius action on the discriminant
sheaf.  For non-squarefree/divisible p cases, Delta(P_n) is contractible
and T_p=0, matching mu=0.

## 2. What the parallel complex gives and what it does not

Gained:
- A genuine integer chain complex whose reduced Euler characteristic is the
  integer Mobius function / interval sums, exactly parallel to the FF
  object.
- A commuting Alpoge D/Cartier operator on its q-graded version, with
  mod-p p-th-power kernel and Cartier inverse.
- Prime-suspension operators T_p with sign/local multiplicativity matching
  mu(pn)=-mu(n) and sphere suspension.

Obstruction (same shape as FF):
- The incidence homology rank is large: each squarefree m contributes one
  homology class in degree omega(m)-2; the value mu(m) is an Euler
  characteristic with alternating signs, not a small homology rank.
- No small-model/compression theorem reduces C_•(I) to rank poly(log N)
  with the same Euler/Frobenius trace.
- The D/Cartier operator is diagonal in m (eigenvalue m) and commutes with
  incidence; it does not mix different m fibers in a way that creates
  cancellation across the interval I.  The Cartier map m -> m/p shifts
  q-degree to a different integer, but an interval is not preserved; to
  get a cohomological cancellation theorem one would need a family map
  between intervals and a uniform weight bound.
- The prime-suspension T_p relates n and pn multiplicatively; our interval
  sums involve m=N-n and n varying additively, so T_p moves out of the
  interval and does not directly average the correlation Lambda(n)mu(N-n).

## 3. Parallel to FF affine fibration

FF: for D>=d/2 the high-divisor strata form affine bundles over w of
degree s, giving exact recursion
    S(Q) = -sum_s sum_w sum_u mu(g_0(w)+u).
Z parallel: divisor switching/hyperbola decomposition writes a barred
Mobius interval sum as a sum over divisors d>threshold of floor counts;
exact identities hold, but separate bounds lose the same square-root
cancellation (equivalent to the common blocker Z1/Z2/Z3).
The D/Cartier grading gives no new cancellation across divisor strata;
it only gives a p-adic/Frobenius filtration on each m fiber.

## 4. Status

The integer Mobius incidence complex and its D/Cartier enhancement are
constructed and verified (finite Euler check).  They provide the requested
Z parallel of our invented FF cohomology and a concrete place for Alpoge's
derivative D to act.  They still require the same missing analytic input:
a uniform small-model/joint cancellation theorem controlling the
Frobenius/Cartier trace across growing intervals/moduli (AC2 / twisted
EH_mu).
