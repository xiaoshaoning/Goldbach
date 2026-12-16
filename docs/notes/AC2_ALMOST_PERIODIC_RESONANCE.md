# Almost-periodic coherent resonances in shell kernels

For a fixed character pair and shell, write
\[
 K_{\rm shell}(L)=\sum_p w_p e^{iLd_p}.
\]
If the frequencies `d_p` have no rational relations (or high Q-rank),
Kronecker's theorem implies the orbit `L -> (Ld_p mod 2pi)` is dense in a
torus, so
\[
 \sup_{L\in\mathbb R}|K_{\rm shell}(L)|=\sum_p w_p
\]
can be approached arbitrarily closely at some potentially enormous L.
This coherent ceiling is much larger than Ddiag.

`scripts/ac2_almost_periodic_probe.py` computes this ceiling for q=43,
T=100:

| shell | Ddiag/(phi^2T) | Dcoh/(phi^2T) | Dcoh/Ddiag |
|---|---:|---:|---:|
| (0.5,1] | 0.473 | 30.61 | 64.7 |
| (1,2] | 0.515 | 64.21 | 124.6 |
| (2,4] | 0.269 | 63.29 | 235.1 |

Consequences:
- Finite scans up to L<=10^6 and numerical maximization find only
  ratios ~1.2, because simultaneous alignment of dozens/hundreds of
  frequencies occurs only at astronomically large L (Diophantine scale).
- A deterministic `sup_L` local-equidistribution bound cannot hold
  uniformly for all L with constant Ddiag; the almost-periodic ceiling is
  larger by factors 65-235 in the tested shells (and grows with frequency
  rank).
- AC2 has `x^eps` room: at an alignment occurring at L=log x, `x^eps`
  can absorb a fixed coherent amplitude once L is large enough relative to
  q,T.  But a proof must control how large L must be (Diophantine lower
  bounds for linear combinations of zero ordinates) and uniformity in q,T.
  No such Diophantine/equidistribution input is available from GRH or
  zero-density estimates.
- This is a strong caution against treating the Bernstein/local average
  architecture as a uniform-in-L proof; finite-L data cannot distinguish
  Ddiag behavior from rare huge-L almost-periodic alignments.
