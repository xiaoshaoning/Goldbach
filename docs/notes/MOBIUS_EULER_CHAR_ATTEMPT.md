# Attempt to bound T3W using Möbius as Euler characteristic

We try to turn the exact parity/Euler characteristic model of μ into an
analytic bound for
    T3W = sum_{km-d*ell=h, k<=K} mu(m)log m * mu(d)c_V(ell)W(d*ell)
by constructing a global complex whose Euler characteristic is T3W and
seeking Betti/compression bounds.

## 1. Exact Euler-characteristic representations

- For an integer n>=2, mu(n)=reduced Euler characteristic of the open
  divisor order complex Delta(P_n); for squarefree n with r prime factors,
  Delta(P_n) ~ S^{r-2}, one class in degree r-2.
- Tensor product: [d] tensor [m] carries parity
  (-1)^{omega(d)+omega(m)}=mu(d)mu(m).
- Weight log m and c_V(ell) can be realized as coefficients/weights on
  cells (derivatives of weighted Euler characteristic, or weights assigned
  to cells).
Thus T3W is the weighted Euler characteristic of the finite cell complex
    X(h,K) = disjoint union over valid tuples (k,m,d,ell) with det=h
             of the product cell [d] tensor [m] (with coefficient labels).
Finite verification (twin_typeii_homology_probe.py) confirms weighted
parity trace = T3W exactly (mismatch 0).

## 2. Attempts to get a bound from Euler characteristic

(a) **Use |χ(X)| <= sum Betti_i(X)**.
- The complex as defined has no nonzero differential; all cells are
  independent, so Betti_i = chain rank and sum Betti = total cells (weighted).
- Weighted bound is at best sum |mu(m)logm mu(d)c_V(ell)W| ~ N K log^O,
  positive-log/polynomial, not N/L^A.
(b) **Find a natural differential preserving det=h.**
- Divisor incidence removing a prime from d or m changes det (finite
  probe: 0/512 boundary checks preserve km-d*ell=h).
- SL2 unimodular moves preserve det, but constrained rough/cutoff graph
  has 31 isolated vertices, zero edges (sl2_weighted_graph_probe.py);
  unconstrained box graph has cycle rank 143 and 43% boundary vertices.
- Thus no small complex with controlled Betti is obtained.
(c) **Total space over all h.**
- If one allows boundary to change h, the total complex over all h has
  Euler char equal to sum_{all tuples} ..., i.e. the full Lambda x Lambda
  twin correlation (parity barrier); no pointwise h=2 bound follows.
- A spectral sequence over h would need control of differentials/homology
  mapping h to h', which is the analytic problem itself.
(d) **Sheaf/constructible Euler integration.**
- T3W can be written as Euler integral of a constructible function on the
  determinant surface det=h (Borel-Moore / Grothendieck Euler
  characteristic). This is exact, but no purity/weight bound or Betti
  compression exists over Z; the surface has large Betti ~O(N) in the
  truncated box.
- Geometric Euler-characteristic inequalities (e.g. vanishing cycles)
  require a proper smooth family/Frobenius; the arithmetic weights and
  rough cutoffs are not algebraic/constructible in a finite-conductor
  sheaf.

## 3. Finite evidence on Betti/cancellation

- unconstrained SL2 determinant graph (B=12,h=2): V=226, E=368,
  C=1, b1=143, boundary vertices 43.4%, boundary edges 58.7%;
- constrained rough/cutoff graph (K=15,B=40,U=V=5,Z=3): V=31,E=0,
  components=31, b1=0; weighted signed/abs=0.183.
- Direct signed T3W probes show strong analytic μ cancellation
  (Signed/Abs down to ~5e-5 at N=8000), but this cancellation is across
  independent cells, not Euler-characteristic cancellation within a
  small complex.

## 4. Conclusion

Möbius as Euler characteristic gives an exact cell model for T3W and
correct parity weights, but:
- no determinant-preserving differential survives the arithmetic/truncation
  constraints;
- no small-model/Morse compression with bounded Betti is known;
- every Betti bound from the full complex is trivial (chain rank) and
  Euler-characteristic inequalities need a purity/weight or small-model
  theorem that is absent over Z.

Therefore Euler-characteristic methods alone do not bound T3W by N/L^A;
the analytic sign cancellation must come from spectral/operator methods
(LWW QY or shifted-convolution Kloosterman). Finite diagnostics only;
no proof obtained.
