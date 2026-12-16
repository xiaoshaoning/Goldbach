# Positive-definite Gram structure of the AC2 kernel K

The Lorentzian pair kernel
\[
w(d)=\frac{4}{4+d^2}
\]
is positive definite on R (Fourier transform `2*pi*exp(-2|xi|) > 0`).
With zeros `gamma` of character `chi_i` (weights `e^{iL gamma}`),
\[
K_{i,j}
 =\sum_{\gamma\in Z_i,\delta\in Z_j} w(\gamma-\delta)e^{iL(\gamma-\delta)}
\]
is therefore a Hermitian positive-semidefinite Gram matrix
`K = V^* W V` on the merged zero grid.

`scripts/ac2_gram_psd_probe.py` verifies numerically for cached
q=43,47,53, T=100:

| logx | q | Herm error | min eig | max eig | trace/(phiT) | top5 frac | effective rank |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 25 | 43 | 8.95e-17 | 14.4 | 392 | 1.103 | 0.330 | 24.7/42 |
| 25 | 47 | 8.51e-17 | 11.2 | 368 | 1.122 | 0.308 | 27.0/46 |
| 25 | 53 | 9.88e-17 | 9.61 | 464 | 1.152 | 0.311 | 27.2/52 |
| 100 | 43 | 7.32e-17 | 11.1 | 381 | 1.106 | 0.331 | 24.8/42 |
| 100 | 47 | 1.06e-16 | 11.1 | 356 | 1.119 | 0.309 | 26.5/46 |
| 100 | 53 | 8.22e-17 | 10.1 | 371 | 1.098 | 0.286 | 28.9/52 |

Findings:
- K is Hermitian PSD to machine precision, as expected from positive-
  definiteness of the Lorentzian kernel.
- The spectrum is full; effective rank is ~55-60% of phi(q); top 5
  eigenvalues carry only ~30%, so no low-rank approximation is available.
- `trace K = sum_i K_ii = A0 ~ c*phi(q)T` with c~1.1 in the tested range.
- PSD gives `|K_ij| <= sqrt(K_ii K_jj)`, but summing over i gives only
  `|A_s| <= trace K ~ phi T`, losing a factor phi relative to the pointwise
  target `|A_s| << T log^C`; positivity alone is insufficient.
- In Fourier variables in xi (where W multiplies by `2*pi exp(-2|xi|)`),
  K_ij is an integral inner product of character zero-measure functions
  `A_i(xi)=sum_{gamma in Z_i} e^{i(L-xi)gamma}`.  This may be useful for a
  spectral/Fourier-side estimate, but the pointwise shift bound still needs
  cancellation across i.

Finite diagnostic only; no proof.
