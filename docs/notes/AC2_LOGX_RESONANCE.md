# Wide logx scan (5 to 1000) for AC2 resonances

`scripts/ac2_logx_resonance_probe.py` scans logx uniformly on 31 points
from 5 to 1000 for cached q=43,47,53, T=100.

Results (excluding the coherent logx=0 point, where x=1 and F is huge):

| q | max maxdev/(phiT) | at logx | avg maxdev/(phiT) | max E_norm | at logx | avg E_norm |
|---:|---:|---:|---:|---:|---:|---:|
| 43 | 1.292 | 5 | 0.528 | 8.32 | 5 | 1.83 |
| 47 | 1.104 | 5 | 0.554 | 13.42 | 5 | 2.18 |
| 53 | 1.307 | 5 | 0.537 | 13.40 | 5 | 2.34 |

Findings:
- Modulo the coherent x=1 (logx=0) artifact, the worst phase in [5,1000]
  is at the smallest logx=5 for these q; no larger resonance up to
  logx=1000.
- `maxdev/(phiT)` averages 0.53-0.55 across [5,1000] and maxima
  <=1.31; `E_norm` averages 1.8-2.3 and maxima <=13.4 at logx=5.
- The scan supports the absence of large logarithmic-phase resonances in
  the tested range, but finite logx<=1000 is far from asymptotic and no
  uniform worst-phase theorem follows.
