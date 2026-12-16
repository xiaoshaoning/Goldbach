# Attempts to prove the maximal/local large-sieve and RMS inputs

The two missing analytic inputs are:

(RMS)
\[
 E_q=\sum_{s\ne0}|A_s|^2
   =\frac1{\varphi(q)}\sum_a|F_{q,a}-A_0|^2
   \ll \varphi(q)^2 T\log^C(qT).
\]

(MAX/EQ) a maximal/local equidistribution bound for the dense zero-pair
frequency sums, e.g. for each dyadic shell `d=gamma-delta in (a,b]`,
\[
 \sup_L \sum_{i\ne j}
   \Bigl|\sum_{\gamma\in Z_i,\delta\in Z_j,\ d\in(a,b]}
       w(\gamma-\delta)e^{iL(\gamma-\delta)}\Bigr|^2
   \ll \varphi(q)^2T\log^C(qT),
\]
with `w(d)=4/(4+d^2)`.

## 1. Attempt via Montgomery-Vaughan large sieve

For one character pair and shell frequency set `{d_p}` with weights `w_p`,
write `f(L)=sum_p w_p e^{iLd_p}`. A large-sieve inequality would say
\[
 \sum_{r=1}^M |f(L_r)|^2
   \le (M + \Delta^{-1})\sum_p |w_p|^2
\]
provided the sample points `L_r` and frequencies `d_p` satisfy suitable
separation conditions (typically frequencies separated by `\Delta`).

Problem: zero-pair gaps `d_p=gamma-delta` are dense, not separated.
In the q=43,T=100 shell `(0.5,1]`, there are shortly ~63 gaps per
character pair in an interval of length 0.5 (adjacent gap spacing
~10^{-5}-10^{-4}).  The large-sieve frequency-separation parameter is
small (`\Delta << 1`), giving `\Delta^{-1}` huge and destroying the bound.
No separation theorem for zero ordinate differences is available; under
GRH zeros can be arbitrarily close.

## 2. Attempt via long-L averaging/large sieve in sample points

For a long interval `[0,L]`,
\[
 \frac1L\int_0^L |f(u)|^2du
 = D_{\rm long} + O\!\left(\frac1L
    \sum_{p\ne q}\frac{|w_pw_q|}{|d_p-d_q|}\right).
\]
Sampling `M~bL` points and applying a large-sieve average gives
\[
 \frac1M\sum_{r=1}^M |f(L_r)|^2
   \le (1+C b^2/M)D_{\rm diag} .
\]
This controls the **global average** but not the maximum: a finite
trigonometric polynomial with dense frequencies in a band can have
constructive peaks much larger than its average (for a single Dirichlet
kernel of N commensurate terms, max/mean ~N).  Exact frequency
coincidences are rare (~1% of terms, `Dlong/Ddiag~1.024`) and can be
handled, but near-coincident dense frequencies remain uncontrolled.

## 3. Attempt via additive energy/absolute bounds

The local average expansion
\[
 A_{i,j}(L_0)=D_{\rm diag,ij}
  +\sum_{p\ne q}w_pw_q e^{iL_0(d_p-d_q)}
    \operatorname{sinc}\!\left(\frac{d_p-d_q}{2b}\right)
\]
has absolute cross-term bound `Wabs`.  Measured `Wabs/Ddiag =41.2`
(shell (0.5,1]), `81.0` ((1,2]), `156.4` ((2,4]).  Triangle/absolute
bounds therefore lose factors 41-156 and cannot prove (MAX/EQ).

## 4. Attempt via explicit formula and prime sums

Using the explicit formula for each `A_i(\xi)` in the Fourier variable
`\xi` transforms the problem into products of prime-character sums; summing
over characters i imposes product congruences for prime variables.  This
returns exactly to the primitive four-prime Type III product-congruence
core already identified in the AC2 notes.  No available large-sieve or
Kuznetsov estimate controls the needed pair of prime sums uniformly in
`q<=x^{1-\eps}` with the required logarithmic loss; the standard
large-sieve bound loses a `q` factor and yields `Q^3T`, not `Q^2T`.

## 5. Attempt at (RMS): from shell bounds to E_q

If shell bounds (MAX/EQ) hold, summing shells gives `D_q << phi^2 T log^C`
(D_q=||K_off||^2).  To get `E_q`, one needs
\[
 E_q = D_q + C_q \le (1+o(1))\text{-type control of cross-shift } C_q.
\]
Finite data give `E_q/D_q=1.4-3.3` at logx>=10 (inflated to ~10 at
logx=5), but no deterministic proof: PSD matrices can have unbounded
`E/D` (rank-one example), so this cannot follow from positivity alone.
Character orthogonality/Type III again required.

## Conclusion

Both missing inputs reduce to the same obstruction: a **maximal/local
equidistribution theorem for dense zero-pair gap exponential sums** (or
the equivalent Type III character correlation).  Standard large-sieve
inequalities require frequency separation absent here; long-L averaging
controls means, not maxima; absolute-value/additive-energy bounds lose
factors 41-156; PSD/positivity loses a factor phi; explicit formula
returns to the Type III core.  No proof was obtained from current tools.
