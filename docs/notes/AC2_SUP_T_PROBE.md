# Cached test of the sup_{T'<=T} maximal layer

`scripts/ac2_sup_T_probe.py` evaluates F_{q,a} at T' cuts
{5,10,15,20,25,35,50,75,100} for cached q=43,47,53, logx=25/100, and
computes the cumulative maximum over T'<=100 per residue.

Results (outer normalization `phi(q)*T` with T=100):

| logx | q | cumulative max `maxdev/(phiT)` | argmax T' | final T=100 max |
|---:|---:|---:|---:|---:|
| 25 | 43 | 0.7198 | 100 | 0.7198 |
| 25 | 47 | 0.6984 | 100 | 0.6984 |
| 25 | 53 | 1.1250 | 100 | 1.1250 |
| 100 | 43 | 0.5568 | 100 | 0.5568 |
| 100 | 47 | 0.4753 | 100 | 0.4753 |
| 100 | 53 | 0.4198 | 100 | 0.4198 |

Findings:
- The cumulative maximum over T'<=100 is attained at the largest T'=100
  in every tested case; no larger intermediate-T excursion appears.
- This supports (but does not prove) the expectation that the
  `sup_{T'<=T}` layer does not dominate the direct bound in the tested
  range; the main issue remains the per-T residue maximal/Gaussian bound.
