# Frequency coincidences in shell kernels and long-L averages

For a fixed character pair (i,j), write
\[
K_{i,j}^{\rm shell}(L)=\sum_p w_p e^{iL d_p},
\qquad d_p=\gamma-\delta \text{ in the dyadic shell}.
\]
The long-L average of `|K_{i,j}^{shell}(L)|^2` is
\[
D_{\rm long}:=\sum_{\text{distinct }d}\left(\sum_{p:d_p=d}w_p\right)^2,
\]
so exact coincidences of zero-pair differences add cross weight to Ddiag.

`scripts/ac2_frequency_coincidence_probe.py` (q=43, T=100, rounded 1e-10
for frequency equality) gives:

| shell | terms | repeated pair frequencies | max mult | Dlong/Ddiag |
|---|---:|---:|---:|---:|
| (0.5,1] | 108904 | 1384 | 2 | 1.0253 |
| (1,2] | 214910 | 2532 | 2 | 1.0238 |
| (2,4] | 427188 | 5010 | 2 | 1.0236 |

Findings:
- Exact pair-frequency coincidences are rare (~1% of terms, multiplicity
  <=2) and add only ~2.4% to Ddiag.
- This matches the earlier random long-L average D_shell/Ddiag
  1.012-1.026.
- Frequencies are very dense (adjacent spacing ~1e-5), so near-coincident
  distinct frequencies still require control for local-window averages;
  exact coincidences are small but nonzero and must be included.
- A deterministic long-L/local averaging theorem would need:
  1. a bound on exact/very-near frequency coincidences;
  2. an exponential-sum/equidistribution estimate for the remaining dense
     frequency differences on windows of size ~1/b.
