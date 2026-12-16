# Absolute additive-energy bound for shell local averages

In the local-average expansion, the naive absolute cross-term bound is
\[
 W_{\rm abs}
 =\sum_{p\ne q}w_pw_q
   \left|\operatorname{sinc}\!\left(\frac{d_p-d_q}{2b}\right)\right|.
\]
`scripts/ac2_additive_energy_probe.py` computes it per character pair for
q=43,T=100:

| shell | terms | terms/pair | Ddiag | Wabs | Wabs/Ddiag |
|---|---:|---:|---:|---:|---:|
| (0.5,1] | 108904 | 63.2 | 8.35e4 | 3.44e6 | 41.2 |
| (1,2] | 214910 | 124.8 | 9.09e4 | 7.37e6 | 81.0 |
| (2,4] | 427188 | 248.1 | 4.75e4 | 7.43e6 | 156.4 |

Thus naive absolute bounding of the oscillatory local-average terms loses
factors 41-156, growing with shell bandwidth/frequency density.  Any proof
of uniform local averages must exploit phase cancellation across the dense
zero-pair differences, not triangle/absolute values; this is the same
maximal exponential-sum gap isolated in AC2_LOCAL_AVG_PROOF_ATTEMPT.md.
