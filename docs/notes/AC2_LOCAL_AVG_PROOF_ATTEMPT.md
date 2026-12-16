# Attempt to prove local shell averages from frequency equidistribution

For fixed characters (i,j) and dyadic shell d=gamma-delta in (a,b],
\[
 K_{i,j}^{\rm shell}(L)
  =\sum_p w_p e^{iLd_p},\qquad |d_p|\le b.
\]
The local L2 average over a window of width ~1/b is
\[
 A_{i,j}(L_0)=\frac1W\int_{L_0-W/2}^{L_0+W/2}|K_{i,j}^{\rm shell}(u)|^2du
\]
which expands as
\[
 A_{i,j}(L_0)
 =D_{\rm diag,ij}
  +\sum_{p\ne q}w_pw_q
    e^{iL_0(d_p-d_q)}
    \operatorname{sinc}\!\left(\frac{(d_p-d_q)}{2b}\right).
\]
Exact frequency coincidences add a small positive term (measured
`Dlong/Ddiag≈1.024` for q=43,T=100; multiplicity <=2 ~1% of terms).

The remaining oscillatory sum is a two-frequency correlation over zero-pair
gaps.  Naive absolute bounding gives the additive energy
\[
\sum_{p\ne q}w_pw_q\left|\operatorname{sinc}
  \left(\frac{d_p-d_q}{2b}\right)\right|,
\]
which is much larger than Ddiag because the zero-pair gaps are dense
(adjacent spacing ~1e-5 in tested shells).

A sampling/large-sieve approach on a long L interval:
- sample spacing ~1/b gives M~b*Lrange points;
- a standard large-sieve-type bound can give
  `(1/M) sum_j |K(L_j)|^2 <= (1+C b^2/M) Dlong`,
  so the global average over a long interval is ~Ddiag;
- however this controls only the **average**, not the maximum.  For a
  trigonometric polynomial with frequencies in a band of width b, the
  maximum can exceed the average by a factor comparable to the number of
  near-commensurate terms; deterministic zero-counting gives no control
  of such rare phase alignments.
- Local Bernstein turns pointwise values into local averages with constant
  ~1.03 in finite tests, but one still needs a **maximal/local** exponential
  sum estimate for the dense frequency set {d_p}.

Thus the Bernoulli/local-equidistribution architecture is numerically
consistent, but the missing analytic input is a maximal large-sieve or
arithmetic spacing/equidistribution theorem for zero-pair difference
frequencies.  No such theorem is currently available from GRH, zero counts,
or generic CUE statistics.
