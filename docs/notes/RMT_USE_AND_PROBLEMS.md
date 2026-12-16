# Using RMT for AC2 normalization and identified problems

We used a CUE random-matrix spectral surrogate to predict the normalized
off-diagonal zero-pair energy
\[
  \frac{\|K_{\rm off}(q,T,L)\|_F^2}{T^2\log^2(qT)}.
\]
`rmt_cue_kernel_probe.py` draws `q-1=10` independent CUE spectra with
`27` eigenvalues each, maps eigenangles to `[-T,T]`, `T=30`, and
computes the same Lorentzian kernel `K_{ij}` for `logx=10,100`.

Results (20 trials):
- `logx=10`: CUE mean `0.1193`, range `(0.0770,0.2054)`;
- `logx=100`: CUE mean `0.1169`, range `(0.0909,0.1560)`;
- actual Dirichlet-zero q=11, T=30: `0.1620` (logx=10), `0.0990`
  (logx=100).
The actual values lie inside the CUE range; the CUE mean ~`0.12` is a
reasonable normalization/scale prediction for the finite data.

## Problems identified

1. **Independence vs character correlations.**  CUE uses independent
   spectra for all `chi mod q`, whereas Dirichlet L-functions satisfy
   multiplicative relations `chi_i chi_j = chi_k` and share functional
   equation/root-number/Gamma structures.  Cross-character zero
   correlations are not independent CUE.
2. **Small-q / finite-N mismatch.**  For q=5,7 the actual ratios
   (`0.0107,0.0398` at T=30) are far below the large-N CUE scale ~0.12;
   the RMT limit corresponds to large conductor/effective N, not fixed
   q=5 or T=30.  Arithmetic factors and low-lying zeros dominate at
   small q.
3. **Ensemble average vs deterministic uniform bound.**  CUE predicts an
   average/variance over Haar ensembles; AC2 needs an upper bound
   uniformly in `q<=x^{1-eps}`, all `T<=x`, all `a`, and deterministic
   characters.  Rare matrices/fluctuations can exceed the average; no
   transfer theorem.
4. **Microscopic repulsion not proved for L-zeros.**  RMT gives exact
   eigenvalue repulsion/spectral form factor, but fixed-modulus Dirichlet
   zero pair correlation/repulsion at scale `1/log(qT)` remains
   conditional/unproved (Montgomery/Özlük/Hejhal under GRH).
5. **`Lambda`/parity/product congruence absent.**  RMT models zero
   positions statistically; it does not encode the arithmetic prime-power
   `Lambda` weights or the four-prime product congruence `mr==ns mod q`.
   The parity/sieve/BDHT obstruction is outside RMT.
6. **No determinantal kernel for actual zeros.**  CUE has exact
   Toeplitz/Christoffel--Darboux/Fredholm structure; Dirichlet zero sets
   are not a determinantal point process with a known kernel, so the
   exact RMT integrability cannot be transferred.
7. **Arithmetic factors.**  CFKRS/Keating--Snaith predict arithmetic
   factors depending on `q`; these must be computed/inserted and are
   conjectural for the short-window fourth moment.

## What RMT did help with

- It provided the correct order of magnitude/normalization
  (`~0.12` for q=11,T=30) and confirmed the finite actual ratios are
  compatible with a universal spectral-form-factor/repulsion scale.
- It suggests the connected fourth moment should be of order
  `T^2 log^2(qT)` (consistent with the target), and shows why `q=5,7`
  are pre-asymptotic.
- It identifies the natural model objects (determinantal kernel,
  Toeplitz/Fredholm, Selberg integral, GMC) to look for in an exact
  arithmetic model.

## Verdict

RMT is useful for normalization, scale prediction, and finite-data
sanity checks, but it cannot prove the deterministic AC2 bound.  The
chief problems are independence vs character relations, small-q
pre-asymptotics, ensemble average vs uniform bound, unproved microscopic
L-zero repulsion, absence of `Lambda`/product congruence, and lack of a
determinantal kernel for actual Dirichlet zeros.
