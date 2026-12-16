# Numerical maximization of shell kernel energy over L

`scripts/ac2_shell_maximize_probe.py` uses flat zero-pair frequency arrays
and Nelder-Mead optimization from random starts to search for shell
resonances in `L=log x` for q=43,T=100, L in [0,10000].

| shell | Ddiag | maxD (optimized) | at L | maxD/Ddiag |
|---|---:|---:|---:|---:|
| (0.5,1] | 8.35e4 | 9.93e4 | 6468.95 | 1.189 |
| (1,2] | 9.09e4 | 1.09e5 | 1798.16 | 1.203 |

Findings:
- Deliberate optimization over L (20 random starts, up to L=10000) finds
  shell energy maxima only ~1.19-1.20 times Ddiag, consistent with the
  random local-average range (~1.1-1.22) and local Bernstein tests.
- No large constructive resonance was found in this finite search.
- This supports the local-equidistribution/Bernstein architecture but is
  a finite numerical search, not a deterministic bound.

## Additional moduli q=47,53 (10 starts, L<=10000)

| q | shell | Ddiag | optimized maxD | at L | maxD/Ddiag |
|---:|---|---:|---:|---:|---:|
| 47 | (0.5,1] | 1.014e5 | 1.171e5 | 3132.36 | 1.155 |
| 53 | (0.5,1] | 1.253e5 | 1.419e5 | 7840.89 | 1.132 |

The maximum ratio decreases slightly with q (q43 1.189, q47 1.155,
q53 1.132), again showing no large constructive resonance in this finite
search.
