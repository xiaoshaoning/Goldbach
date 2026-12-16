# Ratio-character shift profile of E_q (cached primes q=29..53)

`scripts/ac2_shift_profile.py` decomposes E_q for cached prime moduli:
\[
A_s=\sum_i K_{i,i+s},\qquad
E_q=\sum_{s\ne0}|A_s|^2,\qquad
D_s=\sum_i |K_{i,i+s}|^2,\qquad
D_q=\sum_{s\ne0}D_s,
\]
and groups contributions by the order `n/gcd(n,s)` of the ratio character
`s`, at T=100, logx=25/100.

## Findings

1. **D_s is nearly uniform across shifts**
   - For all q=29..53, each shift contributes
     `D_s/(phi T^2) ≈ 0.018-0.025`.
   - Therefore `D_norm = D_q/(phi T^2) ≈ 0.02*phi ≈ 1.8*phi/T` at T=100
     (observed 0.57 at q=29, 1.18 at q=53).
   - No special small-order or low-frequency shift dominates the diagonal
     Frobenius part.

2. **E_s and C_s fluctuate across shifts/orders**
   - `|A_s|^2` contributions vary; top shifts depend on q and logx
     (different at logx=25 vs logx=100).
   - Grouped by ratio-character order, E/D ratios range from ~0.1 to ~3.7;
     both positive and negative C_s occur, with no systematic low-order
     dominance.

3. **Important scaling warning for the second-moment target**
   - Empirically at T=100:
     `E_norm = E_q/(phi T^2)` obeys roughly `E_norm ~ 3.9*phi/T`
     (q=29: 1.06, q=53: 2.05 at logx=100), while `D_norm ~ 1.8*phi/T`.
   - Combined with the earlier T-scaling (`E_norm` roughly ~1/T), this
     suggests `E_norm ~ c*phi/T` at fixed logx.
   - Thus the target `E_q << phi T^2 log^C` (i.e. `E_norm << log^C`)
     requires roughly `T >> phi/log^C`.  In the tested range phi/T <= 0.53,
     so it holds numerically, but uniformly over q<=x^{1-eps} with T much
     smaller than phi it would fail.
   - The direct max observable can still be much better than Cauchy from E_q:
     for Gaussian-like fluctuations, `maxdev ~ sqrt(log phi)*RMS`
     instead of `sqrt(phi)*RMS`, so direct max needs only `T >= log phi`
     rather than `T >= phi`.

## Consequence

- `D_q` is delocalized and obeys `D_q ~ phi^2 T` (not `phi T^2 log^C`
  uniformly when phi >> T).
- The ratio-Fourier second moment E_q is a good finite-range/Cauchy target
  only if T is large compared to phi, or if one accepts the sqrt(phi) loss.
- To reach uniform q<=x^{1-eps} when T is polylog/polynomial smaller than
  q, the next target must be a **direct maximal/Gaussian-extreme bound**
  on `max_a |F_a-A0|` (using sqrt(log phi) rather than sqrt(phi)), or a
  higher-moment/exponential-tail/large-sieve bound.
