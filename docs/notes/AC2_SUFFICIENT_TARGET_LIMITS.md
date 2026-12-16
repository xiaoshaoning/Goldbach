# Scaling limits of sufficient AC2 targets in the random/CUE model

Collecting the short-height data and the random/CUE scalings exposes which
sufficient routes are too strong in the `q >> T` regime required by
`T >= x^eps`, `q <= x^{1-eps}`.

Let `phi=phi(q)`.  From cached probes (q=29..53, T=5..100):
- `E_norm = E_q/(phi T^2)` scales like `phi/T` at short heights;
- Cauchy `maxdev <= sqrt(phi E_q)` gives
  `maxdev/(phi T) <= sqrt(E_norm) ~ sqrt(phi/T)`;
- averaged autocorrelation `S_q` scales like `sqrt(phi) E_q`, hence
  `S_norm = S_q/(phi^2 T^2) ~ E_norm/sqrt(phi) ~ sqrt(phi)/T`;
- pointwise `A_s` scales like `sqrt(D_s) ~ sqrt(phi T)`;
- diagonal `D_s` scales like `phi T` (in the tested regime), so
  `D_s/T^2 ~ phi/T`;
- Gaussian extreme over phi residues: if `RMS^2 ~ E_q` and
  `E_q ~ phi^2 T` (from `E_norm ~ phi/T`), then
  `maxdev ~ sqrt(log phi) * sqrt(E_q) ~ phi sqrt(T log phi)`, so
  `maxdev/(phi T) ~ sqrt(log phi / T)`.

Consequences for uniform targets as `T=x^eps` and `phi<=x^{1-eps}`:
- `D_s << T^2 polylog` fails when `phi/T` grows;
- `E_q << phi T^2` (Cauchy) fails like `phi/T`;
- `S_norm << log^C` fails like `sqrt(phi)/T` when `phi >> T^2 log^{2C}`;
- pointwise `|A_s| << T log^C` fails like `sqrt(phi/T)`;
- l1 `sum_s|A_s| << phi T log^C` fails similarly.

On the other hand, the **direct** random Gaussian-extreme prediction
\[
 \frac{\max_a |F_{q,a}-A_0|}{\phi T}
 \;\sim\; C\sqrt{\frac{\log\phi}{T}}
\]
is `<<1` whenever `T >> log phi` (in particular for `T >= x^eps` and
`phi <= x^{1-eps}`).  Finite data roughly follow this scaling up to
constants/outlier spikes (observed maxdev/(phiT) / sqrt(log phi/T) ~3-8,
without visible blow-up).

Lesson:
- All l1/l2/pointwise sufficient targets (`L1`, `E_q`, `S_q`, `D_s`,
  `max_s|A_s|`) are too strong in the short-height `q >> T^2` regime; they
  are valid finite-range diagnostics but cannot prove uniform Conjecture 2.
- The true target must control the **direct maximum** with only a
  `sqrt(log phi)` extreme-value factor over a Gaussian-like RMS, or an
  equivalent high-moment/Type III bound, not a `sqrt(phi)` or `l1` loss.
- This matches the earlier finding that the outlier maxima track
  `sqrt(2 log phi) RMS`, while fixed fourth moments lose `phi^{1/4}` and
  the raw autocorrelation l1 loses relative to max in the asymptotic regime.
