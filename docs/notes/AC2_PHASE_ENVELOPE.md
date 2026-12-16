# Dense-logx phase envelope for AC2 outliers

`scripts/ac2_phase_envelope_probe.py` scans cached q=43,47,53, T=100 over
logx={5,10,15,20,25,30,40,50,60,75,90,100,120,150,175,200}.  Finite
numerical diagnostic only; no proof.

## Findings

1. **Very small logx=5 is a coherent/large-RMS regime**
   - `max/(phiT)` ~2.4-2.57, `L1/(phiT)` ~2.6-3.3,
     `RMS/(sqrt(phi)T)` ~2.9-3.7.
   - For logx>=10, values drop: `L1/(phiT)` ~0.83-2.05,
     `RMS/(sqrt(phi)T)` ~0.95-1.84, `max/(phiT)` ~1.26-2.28.

2. **Dense logx maxima**
   - q=43: max 2.57 at logx=5; among logx>=10 max 2.05 at logx=15;
     average over grid ~1.74.
   - q=47: max 2.41 at logx=5; among logx>=10 max 1.86 at logx=60;
     average ~1.69.
   - q=53: max 2.57 at logx=5; among logx>=10 max 2.28 at logx=25;
     average ~1.79.

3. **No fixed outlier residue**
   - argmax a* varies widely with logx and q; a=1 is selected only
     occasionally (q43 two grid points, q53 one).
   - Outlier residues are not small special a in general.

4. **L1 bound is loose but numerically close**
   - `maxdev/L1 <= 0.79` over the whole scan (typically 0.4-0.55).
   - The trivial Fourier bound `max_a |F-A0| <= sum_s |A_s| = L1`
     would prove the desired bound if one could show
     `L1 << phi(q) T log^C(qT)`.
   - Empirically L1/(phiT) is O(1)-O(3.3) at logx>=10, but the l1 norm
     in the character-frequency variable is usually harder than l2 and
     would require sign/phase control across all shifts.

5. **Gaussian-extreme comparison**
   - `maxdev / (sqrt(2 log phi) RMS)` is usually 0.7-1.2 and can reach
     1.56-1.81 at the worst phases (q53 logx=15,25).
   - So the maximum behaves like a Gaussian extreme most of the time but
     has non-Gaussian spikes at resonant logx.

## Possible next targets

- Try to prove an l1 ratio-Fourier bound
  `sum_{s!=0} |A_s| << phi(q) T log^C(qT)` (sufficient via triangle
  inequality; hardest).
- Or prove a high-moment/maximal bound controlling the rare spikes
  (q53 logx=15,25) via character orthogonality/Type III.
- Or use a smooth window / average over logx so the coherent logx~5 and
  resonant spikes are damped; the AC2 formulation with `sup_T` still
  needs control of spikes, but smoothing over x/logx may permit an
  averaged maximal inequality.
