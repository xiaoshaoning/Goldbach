# Strengthening the Z cohomology: from divisor incidence to matrix/Farey complex

We ask whether the integer cohomology model for the Twin Type II term can be
strengthened so that a determinant-preserving differential exists.

## 1. Failure of divisor incidence (recap)

For tuples
    k*m - d*ell = h  (matrix [[k,d],[ell,m]] of determinant h),
the parity class [d] tensor [m] reproduces mu(d)mu(m), and the alternating
trace equals T3W (verified finite mismatch 0).  But removing a prime from
d or m changes the determinant (finite probe: 0/512 boundary checks
preserve km-d*ell=h).  Hence no natural divisor-incidence differential.

## 2. Candidate strengthening: determinant-preserving SL2/ Euclid complex

The determinant equation is invariant under row/column operations in
SL_2(Z):
  left/right multiplication of [[k,d],[ell,m]] by matrices in SL_2(Z)
  preserves det = h.
Equivalently, pairs of primitive/positive vectors with det=h are related
by the modular group; their geometry is the Farey graph / modular symbols
complex.

One can try to define a chain complex whose vertices are integer 2x2
matrices of determinant h in the allowed region (k<=K, d>U, ell>V,
roughness, positivity/weights), and whose edges/2-cells are elementary
unimodular moves:
    (k,d,ell,m) -> (k, d +/- k, ell, m +/- ell)  (row/column additions),
    or the codimension-1 Farey flips preserving determinant.
These moves preserve the determinant exactly, unlike prime removal.

What would be gained if this worked:
- The huge set of determinant tuples would be organized by SL_2(Z) orbits
  (Bass-Serre/Farey tree and modular curve quotients).
- The cohomology of the quotient (or relative cohomology of the truncated
  region) could be finite-dimensional/low-rank (modular symbols / Eisenstein
  classes), providing the missing small model/compression.
- LWW's primitive-vector operators (Props. 4.3-4.6) are the analytic
  shadow of this SL_2/Farey structure; a cohomological compression could
  explain and maybe strengthen their moment bounds.

## 3. Obstacles

1. **Weights break SL2 invariance.**
   The weights depend on arithmetic factorizations mu(m)mu(d) c_V(ell)
   W(k*m-h), on the cutoff k<=K and roughness d,ell>Z.  These are not
   invariant under row/column additions (which mix k,d and ell,m).
   On the quotient, they become non-constant coefficient systems/functions
   whose Fourier/automomorphic expansion must be controlled; this is
   essentially the spectral/shifted-convolution problem again.
2. **Truncation breaks the full modular group geometry.**
   The allowed region k<=K, d>U, ell>V is a box cut out of the positive
   cone, not SL2-invariant; relative cohomology has boundary terms that may
   dominate (the finite probe shows the weights concentrate on sparse
   determinant tuples).
3. **Möbius weights are not smooth.**
   Expanding mu(m)mu(d) in modular-symbol/Fourier basis loses; the parity
   exterior signs do not obviously correspond to a finite-dimensional
   SL2-representation.
4. **Orbit count.** For fixed det h there are finitely many SL2(Z)-orbits
   (Smith normal form), but the positivity/range constraints intersect
   reduction regions with many boundary cusps; the quotient complex can
   still have large Betti/relative dimension depending on K,U,V.

## 4. Finite tests one could code

- Enumerate small determinant-h tuples in a box; build the graph under
  elementary row/column additions preserving positivity (or Euclidean
  reduction moves); compute components/cycles and see whether it is a
  tree/low-dimensional complex.
- Attach the weights mu(d)mu(m)cV(ell) and check whether the weighted
  trace decomposes into boundary terms plus a small residual; this would
  indicate a useful Morse/compression.
- Check whether the SL2 orbit decomposition of det=h (Smith normal forms,
  finitely many for fixed h) yields a genuinely small parameterization of
  the determinant tuples after imposing the cutoffs; likely boundary
  contributes polynomial K.

## 5. Preliminary assessment

The SL2/Farey complex is the natural determinant-preserving strengthening
of the incidence homology.  It directly connects to LWW's primitive-vector
operators, but the arithmetic weights/cutoffs are non-invariant and the
truncated region has a large boundary; whether it yields a bounded model
with the same signed trace is open.  At minimum, it provides a concrete
new cohomological framework and finite graph computations to test,
distinct from the failed divisor-incidence differential.


## 6. Finite determinant graph computation

scripts/sl2_determinant_graph_probe.py enumerated positive matrices
[[k,d],[ell,m]] with k*m-d*ell=2 in box 1..12 and edges under elementary
unimodular row/column additions/subtractions preserving positivity/box.
Results:
- vertices=226, edges=368, components=1, cycle rank E-V+C=143;
- boundary vertices (any entry 1 or 12) =98/226 =43.4%;
- boundary-touching edges=216/368=58.7%;
- parity sign on (d,m): even=128, odd=98.
Thus the finite determinant-preserving SL2 graph is connected with many
cycles (betti1=143), and nearly 44% of vertices/59% of edges lie on the
truncation boundary.  This supports the concern that (i) the truncated
quotient is not low-rank (cycle rank grows), and (ii) boundary terms are
large, though finite B=12 cannot prove asymptotic scaling.  The graph
provides a concrete finite complex for testing candidate Morse matchings/
weighted homology.

## 7. Constrained weighted determinant graph probe

scripts/sl2_weighted_graph_probe.py restricts to the actual-style
constraints: h=2, K=15, box entries<=40, U=V=5, Z=3 (d>5, ell>5,
P^-(d),P^-(ell)>3), and attaches weights mu(d)mu(m)log m c_V(ell).
Results:
- allowed determinant vertices=31;
- edges under elementary SL2 moves staying inside allowed set = 0;
- components=31, cycle rank=0;
- boundary vertices=8/31 (~26%);
- weighted signed trace=29.9708, absolute=163.7199, ratio=0.1831.
Observations:
- Once roughness and cutoffs are imposed, determinant-preserving
  elementary moves almost never keep a tuple in the allowed set; the
  constrained complex is completely disconnected (31 isolated vertices,
  no cycles).  The large-cycle graph of the unconstrained B=12 box does
  not survive the arithmetic/truncation restrictions.
- The weighted signed/abs ratio is ~0.18 even on this tiny set, showing
  some μ-sign cancellation but no cohomological cycle mechanism.
- This reinforces that a cohomological small-model/compression of the
  constrained determinant tuples is not available from SL2 elementary
  moves; one would need to allow moves that leave/re-enter the region
  (boundary paths) or an analytic/spectral operator estimate.
Finite diagnostic only.
