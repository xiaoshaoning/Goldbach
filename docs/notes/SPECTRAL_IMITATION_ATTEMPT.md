# Attempts to imitate the closest L-infinity / phased character-average methods

Goal: prove the missing fixed-q L-infinity bound
    |a_d(r)| <= d^C q^{(d-L)/2},   r in (F_q[t]/t^L)^x,
or an equivalent bound for the reciprocal t-adic slice.

## 1. Large sieve / Bombieri--Vinogradov / Barban--Davenport--Halberstam

For `G=(F_q[t]/t^L)^x` and `a_d(r)=sum_{g in M_d, g==r mod t^L}mu(g)`,
the character expansion gives
    a_d(r) = (1/|G|) sum_{Lambda in G^} conj(Lambda(r)) c_d(Lambda).
Plancherel/large sieve gives only
    sum_r |a_d(r)|^2 = (1/|G|) sum_Lambda |c_d(Lambda)|^2.
Recovering a single `r` by Cauchy loses `sqrt(|G|) ~ q^{L/2}`; for
`L~d/2` this exactly destroys the target `q^{(d-L)/2}`.  This is the same
gap as individual-modulus vs average-over-moduli BV.  No amplification
argument is available: characters form an abelian group, and there is no
Hecke/multiplicative relation between the twists `c_d(Lambda)` that would
make an amplifier's off-diagonal terms cancel.

## 2. Vertical Sato--Tate / Sawin 2018 equidistribution

Sawin (arXiv:1805.04330) proves, for fixed conductor exponent and
`q -> infinity`, equidistribution of the Frobenius spectra
`(phi_{Lambda,i})` of `L(s, pi_i ⊗ Lambda)`, i.e. for **conjugacy-invariant
test functions on the unitary groups**.  The determinant carries the root
number/Gauss-sum information.

Mismatch with our inverse Fourier problem:
- The phases `conj(Lambda(r))` are **not** functions of the conjugacy
  class of the Frobenius matrices (nor only of the determinant in general);
  they depend on the character `Lambda` itself.  Knowing the distribution of
  the spectra therefore does not give cancellation of the sum
  `sum_Lambda conj(Lambda(r)) c_d(Lambda)`.
- The conductor exponent is fixed and the limit is `q -> infinity`;
  our `L~d/2` grows at fixed `q`.  Sawin's monodromy/Deligne sheaf proof
  gives equidistribution in the field-size limit, not a uniform discrepancy
  in growing conductor.
- One could try a quantitative Erdős--Turán/character orthogonality version
  with error uniform in `L`, but no such uniformity exists in the cited
  theorem (the error and set sizes depend on the fixed conductor/sheaf).

## 3. Individual L-function / Burgess--Weil coefficient bounds

For nonprincipal primitive `Lambda mod t^L`, `L(z,Lambda)=prod_{i=1}^M
(1-alpha_i z)` with `|alpha_i|=sqrt(q)`, `M<=L`, so
    |c_d(Lambda)| <= binom(d+M-1,M-1) q^{d/2}.
With `M~L~d/2`, this is `exp(O(d)) q^{d/2}`, far above `d^C q^{(d-L)/2}`.
Summing absolute values over characters cancels the `1/|G|` factor and
leaves the same exponential loss.  Individual bounds cannot be turned into
a phased average without cancellation among characters.

## 4. Finite abelian uncertainty / abstract Fourier analysis

On an arbitrary finite abelian group, L^2 Fourier information cannot control
the L-infinity norm of the inverse transform: a function can concentrate on
one residue (`a_d` a spike) while having the same Plancherel norm.  Thus no
abstract harmonic-analysis inequality gives the desired bound; any proof
must use arithmetic input on `mu` (biases/signs across residue classes).

## 5. Amplification / Kuznetsov / DFI imitation

An amplification proof needs:
1. a family of twisted L-functions `L(s, pi ⊗ Lambda)` with a trace formula
   relating sums over `Lambda` of products `c_d(Lambda)c_{d'}(Lambda)` to
   geometric/spectral side;
2. Hecke/amplifier relations or a large-sieve identity controlling off-
   diagonal terms;
3. a test function with a harmonic weight that localizes at one residue `r`.

For an abelian character group, the only exact relation is orthogonality,
which returns the residue square/norm; there are no Hecke correspondences
on `W_{L,q}` linking different `Lambda` values.  Our object is also
`theta`-cyclic reciprocal `1/L`, not a trace of a fixed automorphic
representation, and has `Lambda x mu`/divisor weights not represented by a
GL_m L-function.  The Kuznetsov/Petersson side is missing, so the DFI
amplification pattern cannot be imitated.

## 6. Selberg sieve / large sieve for prime powers

Sieve weights are nonnegative and control `mu^2`; signed `mu` and the
phased average over `t^L` characters hit the parity problem.  No L-infinity
signed bound.

## Conclusion

Every analogous method stops at the same point: L^2/Plancherel averages
lose `q^{L/2}`; vertical Sato--Tate ignores `Lambda(r)` phases and is
fixed-conductor/large-q; individual character bounds are exponential in d;
abstract uncertainty forbids a purely harmonic-analysis bound; and
amplification lacks a trace formula/Hecke relations for the abelian
t-adic twists and the `Lambda x mu` product.  The fixed-q phased
L-infinity character-average theorem remains a genuinely new arithmetic
input.
