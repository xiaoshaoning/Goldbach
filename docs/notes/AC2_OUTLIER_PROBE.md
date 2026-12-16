# Outlier-residue structure in AC2 F_{q,a}

`scripts/ac2_outlier_probe.py` examines the maximizing residue a* for cached
q=43,47,53 at T=100, logx=25/100.  Decomposes
F_{a*}=A0 + D, where A0=sum_i K_{i,i} (constant in a) and
D=sum_{i!=j} bar{chi_i(a*)} chi_j(a*) K_{i,j}, into:
- top character-pair contributions C_{i,j};
- ratio-shift contributions S_s=chi_s(a*) A_s;
- zero-height separation contributions |gamma-delta|<=d.

Finite numerical diagnostic only; no proof.

## Findings

1. **No single/few character pairs dominate**
   - At q43/47/53, the top character pair contributes only ~1-2% of |D|;
     top 5 pairs sum to ~4-10% of |D|.
   - Outliers are collective, distributed over many character pairs.

2. **Ratio-shift contributions are phase-aligned across many shifts**
   - At logx=25, q53 a*=1: sum of positive Re S_s =1.203 (normalized phiT)
     vs negative 0.078; D/(phiT)=1.125.  Top single shift contributes only
     ~0.062 (5.5% of D); top 5 ~26%.
   - q47 a*=8: positive 0.836, negative 0.138; top shift ~0.054.
   - At logx=100 the outlier residue differs (q43 a*=24, q47 a*=4,
     q53 a*=6) and shifts are less aligned (positive 0.5-0.7).
   - Thus the worst residue is caused by constructive alignment of many
     ratio-character coefficients, not one low-order character.

3. **Height separation: nearby zero pairs carry much of D**
   - q47/53 logx25: |gamma-delta|<=2 accounts for ~97%/99% of D;
   - q53 logx100: <=2 accounts for ~99%;
   - q43 logx25: <=4 accounts for ~61% (with sign cancellations below).
   - The Lorentzian kernel strongly weights nearby zeros, as expected; no
     single zero pair dominates, but all nearby pairs contribute collectively.

4. **a*=1 appears as outlier at logx25 for q43/53**
   - At a=1 all character values are 1, so phases align; at other logx the
     maximizing residue is non-1 (8,24,4,6).
   - This suggests outlier values are a resonance of character phases at
     specific residues and phases logx, again collective rather than a fixed
     coherent low-order character.

## Consequence

- A proof of the maximal bound must control a collective phase alignment
  over many character pairs/shifts (or average over residues via large
  sieve/character orthogonality).  It cannot isolate a few exceptional
  character pairs or zero pairs.
- This supports the ratio-character Fourier/Type III route, but rules out
  simple "sparse outlier" explanations.

Correction recorded: A0=(1/phi) sum_a F_a = sum_i K_{i,i}, not
(1/phi) sum_i K_{i,i}; fixed in AC2_A_NORM_TARGET.md.
