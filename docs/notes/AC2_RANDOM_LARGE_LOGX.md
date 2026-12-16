# Random large-logx sample for AC2 resonances

`scripts/ac2_random_large_logx_probe.py` samples 25 random logx values in
[5,10^6] for cached q=43,47,53, T=100 (seed 2026).

| q | sampled logx range | max maxdev/(phiT) | avg maxdev/(phiT) | max E_norm | avg E_norm |
|---:|---:|---:|---:|---:|---:|
| 43 | 1.28e4-9.67e5 | 0.790 | 0.495 | 2.55 | 1.64 |
| 47 | 1.89e5-9.47e5 | 0.671 | 0.497 | 2.88 | 1.78 |
| 53 | 1.81e3-9.90e5 | 0.782 | 0.519 | 2.51 | 1.96 |

Findings:
- At astronomically large logx (up to ~10^6) the sampled maximum
  `maxdev/(phiT)` stays <=0.79 and average ~0.5; E_norm max <=2.88,
  average ~1.6-2.0.
- No rare high-phase resonance was encountered among these random samples;
  values are even smaller than at logx=5-200 due averaging over more
  phases.
- This supports the absence of phase resonances in the tested finite-zero
  sums, but finite random sampling is not a proof of a uniform worst-case
  bound.
