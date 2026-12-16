# DFT structure of the ratio-Fourier coefficients A_s

For prime q, characters are indexed cyclically by s mod n=q-1 and
chi_s(a)=exp(2*pi*i*s*t_a/n), where t_a is the discrete log of a.  Hence
\[
F_{q,a}-A_0=\sum_{s\ne0}\chi_s(a)A_s
\]
is literally the discrete Fourier transform of the length-(n-1) sequence
A_s (up to the s=0/constant term).

`scripts/ac2_dft_structure_probe.py` examines cached q=43,47,53, T=100:

| logx | q | L1/L2 | max|R|/R0 | avg|R|/R0 | |meanPhase| | #>2RMS | #>3RMS |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 25 | 43 | 5.83 | 0.536 | 0.260 | 0.394 | 1 | 1 |
| 25 | 47 | 6.16 | 0.444 | 0.285 | 0.268 | 2 | 1 |
| 25 | 53 | 6.40 | 0.531 | 0.381 | 0.538 | 2 | 1 |
| 100 | 43 | 5.98 | 0.375 | 0.190 | 0.121 | 1 | 0 |
| 100 | 47 | 6.12 | 0.413 | 0.227 | 0.131 | 2 | 0 |
| 100 | 53 | 6.33 | 0.388 | 0.153 | 0.043 | 2 | 0 |

Findings:
- Hermitian symmetry A_{n-s}=conj(A_s) holds to numerical precision
  (error 0), consistent with F_a real.
- L1/L2 ~5.8-6.4, essentially the random-complex value
  ~0.886*sqrt(n-1) (5.7-6.4).
- Phase concentration |mean exp(i arg A_s)| is 0.39-0.54 at logx=25
  (most coherent for q=53, whose outlier is largest), and drops to
  0.04-0.13 at logx=100.
- Cyclic autocorrelation |R_h|/R_0 has average 0.26-0.38 at logx=25
  and 0.15-0.23 at logx=100 (random reference ~0.886/sqrt(n-1)~0.12);
  max |R_h|/R_0 is 0.37-0.54, about 3-4 random standard deviations.
- One residue exceeds 3 RMS at logx=25 for each q; none at logx=100.

Interpretation:
- The outlier residue is a DFT peak of A_s caused by partial phase
  coherence/autocorrelation in s, not a sparse set of terms.
- At logx=100 the sequence is much closer to a random-phase DFT.
- Thus a proof of max_a needs control of the DFT max of A_s, e.g. via
  autocorrelation/fourth-moment/additive-energy bounds or arithmetic
  estimates on R_h = sum_s A_s bar{A_{s+h}}.  This is still the
  character-shift/Type III core, now phrased as a DFT maximal problem.
