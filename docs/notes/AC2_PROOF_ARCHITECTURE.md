# AC2 proof architecture: proven reductions, finite evidence, remaining targets

## 1. Definitions

For prime q (or general Dirichlet characters mod q), cyclic character index
i, ratio shift s, zeros on Re(s)=1/2,
\[
K_{i,j}=\sum_{\gamma\in Z_i,\delta\in Z_j}
 w(\gamma-\delta)e^{iL(\gamma-\delta)},\quad L=\log x,\quad
 w(d)=\frac4{4+d^2},
\]
\[
F_{q,a}=\sum_{i,j}\overline{\chi_i(a)}\chi_j(a)K_{i,j},
\quad A_0=\sum_i K_{i,i},
\quad A_s=\sum_i K_{i,i+s}.
\]
Then `F_{q,a}=A_0+sum_{s!=0} chi_s(a)A_s`.

## 2. Deterministic reductions

- AC2 follows from the pointwise bound
  \[
  \sup_{T'\le T}F_q(x,T';a)\ll \varphi(q)T x^\varepsilon
  \quad\Longleftrightarrow\quad
  \max_a|F_{q,a}-A_0|\ll\varphi(q)T x^\varepsilon .
  \]
- Cauchy/Parseval in characters:
  \[
  E_q=\frac1{\varphi(q)}\sum_a|F_{q,a}-A_0|^2
      =\sum_{s\ne0}|A_s|^2,\qquad
  \max_a|F_{q,a}-A_0|\le \sqrt{\varphi(q)E_q}.
  \]
  Lean: `ac2_deviation_normSq_le_sum`, `ac2_summed_maxdev_bound`.
- Autocorrelation/DFT bound:
  \[
  R_h=\sum_s A_s\overline{A_{s+h}},\quad
  \max_a|F_{q,a}-A_0|^2\le \sum_{h\ne0}|R_h|=:S_q.
  \]
- `l1` bound: `max_a|F-A0| <= sum_s |A_s|`
  (Lean: `ac2_ratio_l1_bound`).
- Positive definite kernel: `w` has Fourier transform `exp(-2|xi|)`, so
  \[
  K_{i,j}=\int_{\mathbb R}e^{-2|\xi|}A_i(\xi)\overline{A_j(\xi)}\,d\xi,
  \qquad
  A_i(\xi)=\sum_{\gamma\in Z_i}e^{i(L-\xi)\gamma}.
  \]
  Quadrature validates `|xi|<=1-2` captures K, D, E, C to <1-10%.
- D_q decomposition:
  \[
  D_q=\|K_{\rm off}\|_F^2=D_{\rm diag}+D_{\rm cross},
  \qquad
  D_{\rm diag}=\sum_{i\ne j}\sum_{\gamma,\delta}w(\gamma-\delta)^2.
  \]
  Zero-counting gives `D_diag << phi^2 T log^2(qT)` (conditional only on
  standard zero-density interval counts). Empirical max zeros per unit
  interval is 2 at q<=53,T=100.

## 3. Best remaining sufficient targets

### (RMS) Ratio-Fourier second moment
\[
 E_q\ll \varphi(q)^2 T\log^C(qT).
\]
Finite data: `E/(phi^2 T)` average 3.3-5.2 (max <=7.1 at T>=25; max
<=10.1 down to T=5); CUE/Poisson comparable.  This scaling has no `phi/T`
obstruction in the short-height range.

### (MAX) Gaussian/residue maximal tail
\[
 \max_a|F_{q,a}-A_0|
   \ll \sqrt{\log\varphi(q)}\,\mathrm{RMS}_q\,x^\varepsilon .
\]
Finite data: `maxdev/(sqrt(2 log phi) RMS)` averages 0.9-1.3 and max
<=2.0 over q<=53, T=5..100 (q/T up to ~10).

Together (RMS)+(MAX) imply AC2 uniformly for `T>=x^eps`, `phi<=x^{1-eps}`:
\[
 \frac{\max|F-A_0|}{\varphi T}
 \ll \sqrt{\frac{\log\varphi\log^C}{T}}x^\varepsilon
 \ll x^{\varepsilon'}.
\]

Equivalent/stronger intermediate targets:
- `E_q <= C D_q` (up to logs) combined with `D_diag` bound and `D_cross`
  control; finite E/D 1.4-3.3 at logx>=10, inflated to ~10 at logx=5.
- `D_cross << phi^2 T log^C`: shellwise |Dcross|/Ddiag <=10% at large
  logx, but small-L coherence breaks shellwise diagonal dominance.
- `l1` or pointwise `A_s` targets fail asymptotically in q>>T^2 under
  random scaling; not viable as uniform routes.

## 4. Remaining analytic conjectures

(R1) Shellwise/zero-pair interference:
\[
 D_{\rm cross}\ll \varphi(q)^2T\log^C(qT)
\]
(after dyadic shell decomposition; zero-density controls Ddiag).

(R2) Cross-shift interference:
\[
 C_q=E_q-D_q\ll\varphi(q)^2T\log^C(qT),
\]
or directly `E_q <= C D_q` up to logs.

(R3) Residue maximum:
\[
 \max_a|F_{q,a}-A_0|\ll\sqrt{\log\varphi(q)}\,\mathrm{RMS}_q\,x^\varepsilon .
\]

No proof of R1-R3 is currently available; GRH/single-character zero
bounds, generic CUE random statistics, PSD trace bounds, and naive
integration-by-parts do not suffice.  The low-frequency Fourier
representation reduces R1-R2 to single-character zero sums at |xi|<=O(1)
and their character-index autocorrelations, again a Type III/character
orthogonality problem.  R3 needs a high-moment/exponential-tail or direct
arithmetic maximal inequality.
