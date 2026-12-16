# Is the AC2 gap just RH/GRH or tensor geometry?

## 1. RH/GRH is not sufficient

In the current project notes GRH/ERH is available as a theorem
(Alpöge 2026; OpenAI ERH Dec 2026).  This places Dirichlet L-function
zeros on the critical line and validates the spectral interpretation of
`gamma`, but GRH gives **no bound on zero spacing/pair correlation** or on
the Lorentzian zero-pair energy:
\[
  \|K_{\rm off}(q,T,L)\|_F^2\ll T^2\log^C(qT)
\]
uniformly in `q<=x^{1-eps}` and `max_a`.

- Montgomery/Özlük/Hejhal pair correlation is a separate theorem under
  RH/GRH and covers only compactly supported Fourier test kernels; our
  Lorentzian kernel has Fourier transform `e^{-2|xi|}` with noncompact
  support and requires uniform `K~log T` truncation.
- GRH controls individual zero locations, not microscopic zero repulsion,
  `max_a`, or the four-prime product-congruence energy.
- Therefore the AC2 obstruction remains even after GRH; it is an on-line
  pair-correlation/uniform-level-aspect problem.

## 2. Tensor geometry as currently built cannot close AC2

The ERH/tensor architecture (OpenAI/Alpöge, `H,P,J` tensor functionals)
is designed to turn an **off-line zero** into a first-order persistent
prime excess over a band, at scale `>=X^{-1/2+eps}`, with multiplicity
budget `m^2<=X`.

AC2 is structurally different:
1. **Second-order/Hermitian:** AC2 is a Hilbert--Schmidt pairing of two
   zero sums (`K_off`), not a first-order positive prime excess.
2. **On-line pair correlation:** GRH already puts zeros on the critical
   line; the remaining problem is spacing/pair correlation, not an
   off-line excess.
3. **Uniform over all moduli:** AC2 requires `q<=Q<=x^{1-eps}` and
   `max_a`; tensor geometry is built for one fixed Galois structure/
   Frobenius class.  Packing all `q` needs
   `K=Q(zeta_M)`, `M=lcm_{q<=N^theta}q`, degree `>=exp(cN^theta)`,
   which destroys the regularity/threshold dependence.
4. **Threshold shortfall:** failure of EH_Lambda(theta>1/2) yields excess
   `delta ~ N^{-theta}/log^A N`; with `m<=N^{1/2-eps}`,
   `m*delta -> 0`, so the tensor machine cannot detect it.
5. **No signed/two-point functional:** `H,P,J` are one-sided
   valuation/convex tensor functionals; AC2 requires signed additive
   convolution and Hermitian pairing, absent from the tensor construction.

Documented in `TENSOR_GEOMETRY_TWO_TARGETS.md`: tensor geometry proves
ERH/off-line-zero contradiction, not AC2/EH_Lambda or twisted EH_mu.

## 3. What modifications would be needed

To use tensor geometry for AC2 one would need:
- a genuine **two-point/Hermitian signed tensor functional** replacing
  `H,P,J`;
- a **family-uniform** version over all moduli `q<=x^{1-eps}` without
  compositum degree `exp(cN^theta)`;
- a larger multiplicity budget reaching `m~N^theta` (or another excess
  amplification mechanism);
- control of `max_a`/individual Frobenius classes rather than a single
  conjugacy average.

None of these is available in the current tensor geometry.

## Verdict

- RH/GRH alone: **not sufficient**—it removes off-line zeros but leaves
  on-line pair correlation, zero repulsion, `max_a`, and the uniform
  product-congruence fourth moment open.
- Current tensor geometry: **not sufficient**—it targets first-order
  off-line-zero prime excess, not second-order on-line zero-pair energy or
  the uniform `q<=x^{1-eps}` family.
- The AC2 gap is therefore a distinct on-line pair-correlation/
  level-aspect arithmetic problem, not simply RH/GRH or the existing
  tensor-geometry theorem.
