# Exterior-algebra model of the integer Mobius incidence homology

We develop the parallel cohomology further.  For squarefree n=p_1...p_r,
the open divisor order complex Delta(P_n) is homotopy equivalent to the
sphere S^{r-2} (for r>=2; r=1 gives the empty complex), so its reduced
homology is one-dimensional in degree r-2, with Euler sign (-1)^{r-2}
matching mu(n)=(-1)^r.

Let e_p be a degree-1 symbol for each prime p.  Associating the sphere class
of n=p_1...p_r (r>=2) to the exterior product
    [n] = e_{p_1} wedge ... wedge e_{p_r}   (degree r, shifted by 2),
we obtain an isomorphism between the reduced incidence homology of the
divisor complex (with the 2-shift absorbed) and the squarefree part of the
exterior algebra Lambda^*(V), V spanned by primes:
    H_{r-2}(Delta(P_n))  ~=  Q * (e_{p_1} wedge ... wedge e_{p_r})
for n squarefree with r prime factors, and 0 for non-squarefree n
(Delta(P_n) contractible).  The Mobius function is the parity weight:
with |n|_ext = omega(n), mu(n)=(-1)^{|n|_ext}.

The global Mobius class over all squarefree integers is the exterior product
    V = prod_{p prime} (1 - e_p)
      = sum_{m squarefree} mu(m) e_p1 wedge ... wedge e_pr
      = sum_{m squarefree} mu(m) [m].
This is the integer analogue of our FF chain model for mu(f); truncating
to integers in an interval I,
    V_I = sum_{m in I, squarefree} mu(m) [m],
whose augmentation (degree-0 trace) is sum_{m in I} mu(m).

## Operators

- **Prime suspension / Frobenius-like action:** wedge by e_p,
      T_p([m]) = e_p wedge [m] = [pm]   (p not dividing m),
  raises homological degree by 1 and gives mu(pm)=-mu(m).  For p|m,
  T_p=0 (wedge of repeated symbol) and mu(pm)=0, matching non-squarefree
  vanishing.  This is a genuine degree-raising operator on the incidence
  homology, parallel to Frobenius on the FF discriminant sheaf.
- **Alpoge D / Cartier grading:** on the q-series embedding
      [m] |-> [m] q^m,
  D=q d/dq multiplies by m.  Since T_p maps m->pm, on Fourier coefficients
      D T_p = p T_p D  (where defined),
  i.e. D has eigenvalue scaling by p under prime suspension.  Mod p,
  D_p([m]q^m) = m [m]q^m vanishes for p|m and Cartier selects p|m;
  on squarefree m=p s (p not|s), Wedge T_p gives [s]->[ps].
  Thus D/T_p together satisfy the Frobenius/Cartier relation on the
  squarefree homology (a multiplicative Frobenius action).

## Why this does not yet give a small model / cancellation

The exterior algebra is infinite-dimensional and the interval-truncated
vector V_I has support on ~c |I| squarefree integers with independent
basis classes [m].  The sum mu(I) is only the alternating degree parity of
V_I, not a small-dimensional cohomology class:
- no differential on Lambda^*(V) has been constructed whose homology of
  V_I is concentrated in poly(log N) dimensions and preserves the parity
  trace;
- the natural contraction differential iota_f with f(e_p)=1 is exact on
  the full exterior algebra (homology zero), while the interval cutoff
  breaks its exactness by boundary terms that reproduce the Mobius sum
  itself (no gain);
- T_p is a wedge/injective multiplication, so it does not cancel classes
  across m; repeated application generates powers/products of primes, while
  interval sums vary m additively.

## Connection to D and tensor geometry

The exterior algebra representation explains structurally:
- mu is the parity grading of an exterior/Koszul complex (parallel to the
  FF order-complex homology),
- prime suspension T_p is the multiplicative Frobenius-like operator,
- D from Alpoge gives the additive grading m and satisfies
  D T_p = p T_p D (a Frobenius/Cartier relation).

A cohomological proof of cancellation would require a small-model theorem
(compression of V_I to bounded dimension) or a differential whose boundary
terms cancel in the interval; neither is known.  This is the same missing
input (AC2 / twisted EH_mu) in exterior-homology language.
