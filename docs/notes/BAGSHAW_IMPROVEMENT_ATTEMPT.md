# Option 1: improving Bagshaw's 1/2+1/38 level

We tried to push Bagshaw's averaged FF-EH theorem (Theorem 2.6 of
arXiv:2401.10399) slightly past theta = 1/2 + 1/38 to recover the exact
threshold when combined with the exact-degree product theorem.
Two quantitative facts were established.

## 1. Joint threshold includes Bagshaw's q-condition

Earlier optimization used only theta < 1/2+1/38 for Bagshaw and ignored
its own q-condition
    q > p^2 e^2 ((10-theta)/(10-19 theta))^2.
It must hold simultaneously with the exact-degree SS22 condition
    q > (e p R(theta'))^{2/(1-2 beta)},   theta'=1-theta,
where exact degree gives R = 4(1+theta')/(1-2 theta') = 4(2-theta)/(2theta-1).
Balancing the two factors at E=3 gives
    theta = 0.5225151...,
    R = (10-theta)/(10-19 theta) = 131.2438...,
    p > e^2 * 131.2438^2 = 127276.05.
So the true residual set for the exact-degree Route-3 theorem is 4515
fields:
- E=3: 4497 primes with 75353 < p < 127277;
- E=4: 13 primes 277..353;
- E=5: p=43,47;
- E=6: p=17; E=8: p=7; E=9: p=5.
(Previously quoted p>92689 and 1535 fields omitted Bagshaw's q-factor.)

## 2. What improving Bagshaw by 1/38 -> 0.5291 would require

At p=75353, to make the joint route work one needs both factors
<= sqrt(75353)/e = 100.99. Solving R(theta)=100.99 gives
    theta = 0.52913 > 10/19 = 0.526315...
i.e. theta'=0.47087, which is outside Bagshaw Theorem 2.6.
In Bagshaw's notation omega' = (2 theta-1)/theta; at this point
    omega' = 0.11014 > 1/10.

Inspecting the source proof (Files/ProofVonMangoldt.tex, proof of
Theorem 2.6) shows why omega'<1/10:
- The terms S2 are bounded using Theorem 2.4, whose third term gives
      S2 <= q^{R(1 + 9/10 + 9 eps/10 + o(1))}.
  With R <= omega n, i.e. n >= R(2-omega'), saving requires
      1 + 9/10 + 9 eps/10 < 2 - omega',  i.e.  eps < (1/10 - omega')*10/9.
  Bagshaw sets eps = (10/9)(1/10-omega'-2 theta_param), which needs
  omega'<1/10.
- To allow omega'=0.11014 one needs improve Theorem 2.4's coefficient
  9/10 to strictly below 1-omega' = 0.88986 (a reduction by >=0.01014).

Where the 9/10 comes from in Theorem 2.4 (IrvingProof.tex):
- small-j term: Lemma smallr0 gives exponent 1/2 + alpha (with j cutoff
  alpha=2/5);
- T2 term in Case 3: exponent 1 - alpha/4.
  These balance at alpha=2/5 giving 9/10. Alternative k choices do not
  improve the uniform maximum: k=1 helps the second term but makes the
  first term hit trivial exponent 2n, k>=3 worsens the second term;
  optimizing case boundaries and swapping v <-> n-v still leaves 9/10 as
  the minimax value in this proof architecture.
- Other terms are 5/8+5r/4, r+4n/5, 7r/6+13n/18; the 7/6+13/18=17/9?
  =34/18=1.8889 term is already below 0.88986, so the only obstruction is
  the 9/10 family.

A possible route to the required 0.010 saving would be a sharper
averaged additive-energy bound than Lemma `add_energy_average`
(Σ_{degF=r} E^{inv}_{F,k}(n) <= q^{r+n(k+eps)}+q^{n(2k+eps)}) or a
sharper small-j AP Möbius bound, neither of which is available in
Bagshaw's paper.

## 3. Conclusion

Option 1 is not a small endpoint tweak:
1. Jointly with Route 3, Bagshaw's q-condition gives p>127276 (4515
   residual fields), not p>92689.
2. Reaching p=75353 requires omega' up to 0.11014, which needs a genuine
   improvement of Bagshaw's Theorem 2.4 coefficient from 0.9 to <0.8898
   (and simultaneously a less singular Bagshaw q-factor, <=101 at
   theta=0.529). The boundary 1/38 is a pole of the proof's factor
   (10-19 theta)^(-2); a mere exponent extension without constant
   improvement will not close the gap.
3. No quick constant optimization inside the published proof achieves
   this; it requires a new energy/small-j estimate (or Route 4).
