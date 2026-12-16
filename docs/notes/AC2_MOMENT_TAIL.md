# High-moment / tail diagnostic for AC2 residue deviations

`scripts/ac2_moment_tail_probe.py` reads cached zeros for q=29..53, T=100
and computes even moments
\[
 M_{2r}=\frac1{\varphi(q)}\sum_a |F_{q,a}-A_0|^{2r},
 \qquad r=1,\dots,6,
\]
normalized moments `M2r/RMS^(2r)`, and deterministic moment-to-max envelopes
\[
 B_r=\varphi(q)^{1/(2r)} M_{2r}^{1/(2r)} .
\]
Finite numerical diagnostic only; no proof.

## Findings

At logx=25 (worst phase for heavy tails):
- q=43: maxdev/RMS=3.03, kurtosis m4=3.79, m12=1.45e4;
- q=47: maxdev/RMS=3.31, m4=4.08, m12=3.86e4;
- q=53: maxdev/RMS=4.40, m4=8.41, m12=1.01e6.
Complex Gaussian reference: m4=2, m12=720; real Gaussian: m4=3,
m12=10395.  The q=43..53 logx=25 distributions are strongly heavy-tailed:
one outlier residue dominates high moments.

At logx=100 the moments are more moderate (m4 2.3-3.8, m12 343-5560;
maxdev/RMS 2.1-2.8), closer to a real Gaussian but still heavier than CUE.

The deterministic moment bound B_r at r=6 is essentially equal to the actual
maxdev for q=53 logx=25 (B_r/RMS=4.3994 vs maxdev/RMS=4.3993) because the
single outlier dominates M12; it is not a real Gaussian-tail bound.  For
fixed r, B_r still carries a `phi^{1/(2r)}` loss, and r would have to grow
with log phi.  The heavy-tail/outlier phenomenon means a simple Gaussian
exponential-moment assumption is not supported by the data, and a
moment-only proof of the direct max bound is not available from these
finite checks.

## Consequence

- The direct max bound cannot be extracted from second moments by a
  Gaussian-tail argument without additional structure.
- One needs either:
  1. arithmetic control of rare outlier residues (character orthogonality/
     large-sieve/Type III), or
  2. a deterministic maximal inequality exploiting the specific
     character-residue Fourier structure, not just generic random moments.
- The next diagnostic should identify the worst residue(s) `a` at
  q=43,47,53 logx=25 and see whether their large value comes from coherent
  low-order characters, a few zero pairs, or an exceptional linear phase.
