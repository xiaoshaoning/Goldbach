# Trying the four Langlands/spectral methods for AC2 one by one

The Langlands counterpart recorded in `LANGLANDS_COUNTERPART_AC2.md` is
the GL2 principal-series Kuznetsov/relative-trace formula with
Rankin--Selberg factorization.  Here we try its four components.

## 1. Rankin--Selberg method for GL2 principal series

For `pi_{ij}=Ind(chi_i,chi_j)` and `pi_{kl}=Ind(chi_k,chi_l)`,
Rankin--Selberg factorization gives
\[
  L(s,\pi_{ij}\times\pi_{kl})
   =L(s,\chi_i\chi_k)L(s,\chi_i\chi_l)
     L(s,\chi_j\chi_k)L(s,\chi_j\chi_l).
\]
Unfolding the Rankin--Selberg integral produces a double Dirichlet
series whose local coefficients are products of four GL1 characters;
the diagonal/constant-term subtraction corresponds to removing the
Eisenstein constant term.  This formally matches our four-χ product
congruence and diagonal subtraction.

Limitation: rankin--Selberg factorization gives a product of four
L-functions as a single L-function; bounding its logarithmic derivative/
zero correlations in the short log window is equivalent to the original
zero-pair/off-diagonal problem.  The principal series is non-cuspidal
and reducible; its residual/constant terms are exactly the large diagonal
piece we must subtract, and standard unfolding does not produce an
upper bound below that diagonal without spectral input.

## 2. Kuznetsov/Petersson trace formula on GL2

The Kuznetsov formula relates a spectral sum over GL2 automorphic forms
of level `q` to a geometric sum over Kloosterman sums
\[
  \sum_{c} \frac{1}{c}\,S(m,n;c)\,I(...) + \text{continuous}.
\]
Our four-prime product congruence after additive characters gives
product phases `e(hmr/q)`, not Kloosterman phases `e((m a+n a^{-1})/q)`;
no Kloosterman sum appears, and Poisson reciprocity changes variables
without yielding a Kuznetsov kernel.  Even if a spectral identity were
constructed, level-aspect (`q<=x^{1-eps}`) Kuznetsov/Petersson bounds
lose powers of `q` and require fixed/smooth test functions, not the
short Lorentzian window plus `Lambda` weights.

## 3. Relative trace formula for torus periods

The determinant/product condition `mr==ns mod q` is a torus/determinant
condition; Waldspurger, Gross--Zagier, Jacquet--Rallis relative trace
formulas express toric periods in terms of central L-values.  However:
- their test functions are automorphic spherical/smooth, not the
  explicit-formula `Lambda(p^k)`/short-log-window kernel;
- the period integrals naturally involve one torus/Heegner condition,
  whereas our four-prime product congruence has two independent
  multiplicative pairs (`mr` and `ns`);
- uniform level-aspect `q<=x^{1-eps}` bounds are unavailable.
Thus no relative-trace-formula identity matches the AC2 kernel at the
required scale.

## 4. Katz--Sarnak/random-matrix predictions

The complete family of Dirichlet characters mod `q` has unitary symmetry
in the Katz--Sarnak classification; pairs enter through GL2 principal
series.  `U(N)`/GUE random matrix theory predicts the fourth-moment/
pair-correlation constants and level repulsion; CFKRS/Ratios/Keating--
Snaith give precise moment conjectures.

Limitation: these are distributional predictions for large conductor
averages, not arithmetic Frobenius trace bounds over `Q`.  They do not
give the unconditional `T^2 log^C(qT)` bound for the specific
Lorentzian zero-pair energy uniformly in `q<=x^{1-eps}`, nor do they
supply a proof of GRH/pair correlation.

## Outcome

All four Langlands components confirm the identification but none
yields the AC2 estimate:
- Rankin--Selberg reproduces the four-GL1 factorization and diagonal
  subtraction but no short-window bound;
- Kuznetsov lacks a Kloosterman kernel for the product phase and loses
  in the level aspect;
- torus relative trace formulas need a different test function and do
  not cover two independent pairs;
- Katz--Sarnak/GUE are predictions, not proofs.

The missing input remains a level-aspect spectral/moment theorem or a
new finite Frobenius-weight realization over `Q`; AC2 remains open.
