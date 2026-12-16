# Goldbach after GRH: what is actually left, and what is not

State of the board as of 2026-12-15, and the one runnable check in `probe.py`.

## 0. Who proved what

- **RH / GRH (Nov 2026)**: Levent Alpöge (Anthropic) with Claude; Lean formalisation,
  independently compiled; GRH for Dirichlet L-functions included, ERH not.
  OpenAI's October "quasi-Riemann hypothesis" only narrowed the zero-free strip
  (and its December follow-up is a different claim). OpenAI's December contribution
  is the *arithmetic tensor geometry* toolkit.
- **Goldbach reduction (Li & Liu, Shandong, 2026-11-13)**: GRH(N) + either of two
  spectral hypotheses ⇒ binary Goldbach for all sufficiently large even N, with the
  Hardy–Littlewood asymptotic. Paper: `refs/liu_lijiamin_goldbach.pdf`.
  Authors: 刘建亚 (Jianya Liu) and his doctoral student 李嘉旻 (Jiamin Li).

## 1. The one thing that remains

Theorem 7.1 of Li–Liu is an exact identity, not an estimate:

    c*S(N) - G(N) = <T_N v_N, v_N>,   ||v_N|| <= 1,

so `|G(N) - cS(N)| <= ||T_N||`.  Here `T_N` is a compact self-adjoint Hilbert–Schmidt
operator on the Hardy space of the strip `1/log N < Re s < 1/8`, with kernel

    E_N(s, z̄) / ((1+s)(1+z̄)),   E_N = P_N - D_N - K_N,
    P_N(s,z) = (2/φ(N)) Σ_{χ odd mod N} (L'/L)(1/2+s,χ) (L'/L)(1/2+z,χ̄),
    D_N(w)   = Σ_{(n,N)=1} Λ(n)^2 n^{-1-w},
    K_N      = the continued Beta model, eq. (2.12).

The two hypotheses are norm bounds (their §2.4.1 zero classification and (2.30)):

    Hypothesis R  <=>  ||T_N|| <= Λ_N := sqrt(S(N) (log N)^3 / N),
    Hypothesis S  <=>  ||T_N|| <= Λ_N / (2 h(N)),   h(N) → ∞, prescribed.

`X_N(q) = det(Id - 4 Λ_N^{-2} q(1-q) T_N^2)`: its zeros lie on `Re q = 1/2` exactly when
`||T_N|| <= Λ_N`.  So "every spectral zero has real part 1/2" is *not* a second
Riemann-type conjecture about an unrelated object; it is a restatement of a norm bound
on `T_N`, as the authors themselves show (2.30).

The gap: GRH alone gives `||T_N|| <= C (log N)^2` (Theorem 6.2) by triangle inequality
over the three pieces, each `O((log N)^2)`.  What is needed is
`Λ_N ~ sqrt(S(N)) (log N)^{3/2} / sqrt(N)`.  The deficit is `sqrt(N)/sqrt(log N)` and
each of `P_N, D_N, K_N` is *individually* larger than `Λ_N` (e.g. `tr D_N ~ (log N)/2`
against `Λ_30030 = 0.43`).  So the missing input is **cancellation between the three
components**, not a better bound on any one of them.  The authors say this in §2.4.3.

A structural obstruction, from their Appendix A.4: for a fixed modulus `N` and strip
width `c/log N -> 0`, `||T_{N,c}|| >= z_N/c`.  So no estimate can be uniform in the
strip parameter; any proof has to use the joint limit `c = 1`, `N -> ∞`.

## 2. Numerical check (`probe.py`, `probe_results.csv`)

Checks the necessary consequence `|G(N) - cS(N)| <= Λ_N` of R.

- `N = 30030` has **905** unordered Goldbach pairs in total, 276 of them with both
  primes in `[N/3, 2N/3]` — matches the count quoted in the paper's Appendix B.
- `Λ_30030 = 0.432310239587548` reproduces the paper's value to 15 digits, so the
  normalisation of `S(N)` and `Λ_N` here is exactly theirs.
- Over **all** even `N <= 60000`: `|G(N) - cS(N)| / Λ_N` has max **0.2848**,
  mean 0.0574, median 0.0483.  By decade the max is 0.229 / 0.256 / 0.260 / 0.285 —
  flat, no upward drift.  R's necessary consequence has 3.5x slack and is not
  falsified anywhere in range.
- The arithmetic error itself obeys square-root cancellation (`err*sqrt(N)/S(N)` is
  O(1)); `Λ_N` carries the extra `(log N)^{3/2}`.

Weight used: `phi(u) = (1 - (6(u-1/2))^2)^2` on `[1/3,2/3]`, symmetric and supported as
required; `c = int phi^2 = 0.135450`.

## 3. Does the tensor-geometry batch help?  Verdict: no direct purchase

The same conclusion as in the BSD project's tensor notes (on the old PC:
`D:/Projects/codes/BSD/no_go_tensor_bsd.md`, `gaps_to_openai.md`; not present on
this machine), and for the same two reasons:

1. **Wrong shape of quantity.** Strassen/arithmetic tensor geometry is a monotonicity
   calculus for *asymptotic ranks*: prices are sub/super-additive valuations of tensor
   `⊗, ⊕`, and the target quantity is `(rk T^n)^{1/n}` — a root of a dimension.  Here
   the target is `||T_N||`, an eigenvalue of a weighted L² Gram operator built from
   values `L'/L(1/2+s,χ)`.  There is no `⊗`-family to root, no local map that T_N is
   monotone under (`gaps_to_openai.md` G5).
2. **What is priced is the diagonal, not its spectrum.** The character orthogonality
   `1_{n ≡ -m} = (2/φ(N)) Σ_{χ odd} χ(n) χ̄(m)` is exactly a shared-label diagonal
   `S(q)` with `q = φ(N)/2`, and its price in the framework is mean width
   (Thm 5.3, a Minkowski valuation).  But the number that decides Goldbach is the
   largest eigenvalue of the Gram matrix `(⟨u_χ, u_ψ⟩)_w` of the boundary traces
   `u_χ = (L'/L(1/2+s,χ))/(1+s)`.  The mean-width calculus gives no bound on that.

What the framework *does* suggest, as an analogy only (not a theorem transfer):

- G3's repair: do not bound one functional, bound a compatible family.  Here: do not
  bound the single quadratic form `⟨T_N v_N, v_N⟩`, bound `||T_N||`, which is exactly
  what Li–Liu's hypotheses already do.
- G4's slogan "an index costs a logarithm": `Λ_N`'s `(log N)^{3/2}` factor is the only
  log-scale luggage left in the statement; a bound at the `1/sqrt(N)` scale is what
  the framework calls a shared-label price.

Also: nothing in this route is algebraic geometry.  The geometry that appears is
quaternionic slice-regular (Fueter) analysis of `E_N(s, z̄)` plus a Hardy-space operator.
The AG-shaped approaches to Goldbach remain the ones that already exist (circle
method / van der Corput, affine sieve for twin primes — Li–Liu §8 explains why the
orbit formulation does not reach Goldbach's varying modulus).

## 4. Where an attack could actually go

1. **Cancellation.** Prove `||P_N - D_N - K_N|| <= Λ_N` directly, not by triangle
   inequality.  The diagonal part of the character sum is `D_N`; splitting `P_N` into
   its diagonal piece and the rest and matching against `D_N + K_N` is the only route
   that can produce a `sqrt(N)` saving.
2. **Gram flatness.** `tr P_N <= C (log N)^2` and `rank P_N <= φ(N)/2`.  The norm
   target only requires the effective rank of the Gram matrix
   `G_{χψ} = ⟨u_χ, u_ψ⟩` to exceed `~ sqrt(N log N / S(N))` — far below the available
   `φ(N)/2 ~ N/2` directions.  A large-sieve / Petersson-type orthogonality statement
   for the odd characters' logarithmic derivatives on the boundary lines is the
   concrete open estimate.
3. **Respect the A.4 obstruction.** No fixed-modulus, strip-width-uniform argument can
   work; `c = 1` must stay coupled to `N -> ∞`.

## 5. Function-field analogue of the Gram matrix

See `FF_GRAM.md`: the square Gram matrix diagonalises over F_q[t] and its top eigenvalue
is an exact class mass (`|E| * max sum_{f == +-g mod F} a_f`); the actual Li-Liu Gram
matrix (with the `(1+s)^{-1}` weight) does not diagonalise, and its annulus analogue over
F_q[t] is rank-poor (effective rank ~ n/2, ratio to the transported threshold 3.5-6.6).

## 6. Diagonal split of P_N (item 2, `split_check.py`)

- (2.1) verified exactly: 2000 random pairs (n,m) mod 30, 0 mismatches.
- For even N >= 4 and (n,N)=1: `n != -n mod N` (N | 2n with n coprime to N is
  impossible), so no unit residue is self-negative (`split_check.py` (ii): [] for N=30).
- Hence the n=m term of the first indicator is exactly
  `D_N(s+z) = sum_{(n,N)=1} Lambda(n)^2 n^{-1-s-z}`, and

      P_N = D_N + P_N^{off},      T_N = P_N^{off} - K_N.

- Number check (N=30, w = 1/2+s, s=0.7, X=2e5):
  `(2/phi) sum_chi |g_chi(w)|^2 = 0.0300402922` equals the double sum from (2.1)
  exactly; `D_N(2s) = 0.3773209371`; off-diagonal `full - D_N = -0.3472806449`.
  D_N and P_N^{off} cancel to 1/12 of D_N at this point.

## 7. The real (Z-side) Gram matrix (item 1, `gram_z.py`)

`G_{chi,psi} = sum_{sigma in {sigma_N, 1/8}} int_R u_chi(s) conj(u_psi(s)) dt`,
`s = sigma + i t`, `u_chi(s) = (L'/L)(1/2+s, chi)/(1+s)`, odd chi mod N.

Method: `L(s,chi) = N^{-s} sum_{a in units} chi(a) zeta(s, a/N)`, Hurwitz zeta and
its s-derivative by Euler-Maclaurin (validated: L(2,chi) vs Dirichlet series to 1e-11;
g vs mpmath to 1.6e-8; Hermiticity of G to 1e-14). Grid t in [-T,T], dt=0.125,
T>=20 (dt-converged: N=210 lmax 159.79 at dt=0.125 vs 159.75 at dt=0.0625; T=25->40
changes lmax by <0.1%).

| N | \|E\| | sigma_N | lam_max(G) | tr G | eff.rank=tr/lam | \|P_N\|=(2/phi)lam | Lambda_N | ratio |
|---|----|---------|-----------|------|------------------|---------------------|----------|-------|
| 210 | 24 | 0.1870 | 159.8 | 482 | 3.01 | 6.658 | 1.754 | 3.8 |
| 2310 | 240 | 0.1291 | 2523.0 | 10622 | 4.21 | 10.512 | 0.972 | 10.8 |
| 6006 | 720 | 0.1149 | 8548.0 | 41125 | 4.81 | 11.872 | 0.649 | 18.3 |
| 30030 | 2880 | 0.0970 | 39761.4 | 210281 | 5.29 | 13.806 | 0.432 | 31.9 |

Boundary split at N=2310: sigma_N line alone lam=1233 (||P||=5.14), 1/8 line alone
lam=1290 (||P||=5.37), both 2523 (||P||=10.51).

Facts:
- The **actual Gram matrix is not flat**: effective rank 3.0, 4.2, 4.8, 5.3 for
  |E| = 24, 240, 720, 2880; it tracks `~0.53 log N` (0.56, 0.54, 0.55, 0.51 x log N).
  Top 5 of 2880 eigenvalues hold over half the trace at N=30030.
- `||P_N|| / Lambda_N` grows: 3.8 -> 10.8 -> 18.3 -> 31.9.  `||P_N|| ~ 0.13-0.23 (log N)^2`
  (same order as the paper's baseline bound (2.24)).
- Contrast with the square (Plancherel) Gram of the same characters: its norm is the
  largest +-class mass of `a_n = Lambda(n)^2 n^{-1-2 sigma}` (no (1+s)^{-1} weight):

  | N | max class mass at sigma_N | mean | ratio to Lambda_N |
  |---|--------------------------|------|-------------------|
  | 2310 | 0.278 | 0.045 | 0.29 |
  | 6006 | 0.365 | 0.019 | 0.56 |
  | 30030 | 0.275 (X=2e6, missing ~25% tail) | 0.006 | 0.64 |

  i.e. the square Gram sits *below* Lambda_N, while the actual Gram sits 10-30x above
  it.  The archimedean weight `(1+s)^{-1}` is what concentrates the spectrum into
  ~0.5 log N directions.
- Consequence: "Gram flatness" (flat spectrum over the |E| odd characters) is false for
  the actual Gram, so bounding P_N alone cannot give `||T_N|| <= Lambda_N`.  With §6 the
  target is a joint estimate of `P_N^{off}` against `K_N`.

Open / to check: Lambda_N comparison at N=30030 uses sigma_N boundary as in Li-Liu
(strip sigma_N < Re s < 1/8 exists only for N > e^8 ~ 2981; 210/2310 rows are below
that threshold and use the same two boundary lines anyway).

### 7.1 Spectral shape of G^Z (new, not in the paper)

- Eigenvalues decay smoothly, not geometrically.  For the first ~10 eigenvalues the
  sequence is harmonic: `k * lambda_k` is flat.
  - N=2310, sigma_N line: lambda = 1233, 740, 451, 356, 267, 232, 185, 145, 127, 110
    -> k·lambda = 1233, 1480, 1353, 1424, 1333, 1390, 1296, 1162, 1142, 1104 (~1300).
  - N=6006, both lines: k·lambda = 8548, 11131, 10764, 10787, 11049, 11115, 10726,
    10260, 10498, 9770  (~10800 for k=2..10, within 5%).
  - N=30030, both lines (k=1..5): k·lambda = 39761, 56793, 59449, 55710, 59215 (~58000).
  So `lambda_k(G) ~ C/k`, with `C ~ (0.78-0.98) phi log N` (N=2310: 0.78, 6006: 0.86,
  30030: 0.98).  Then `||P_N||=(2/phi)lambda_1 ~ (1.35-2.0) log N` and
  `eff.rank = tr/lambda_1 ~ log |E|`, consistent with the measured 0.53 log N up to the
  factor in the k=1 normalisation.
- The two boundary lines give nearly the same top eigenvalue
  (N=2310: 1233 at sigma_N, 1290 at 1/8; both = 2523), so the strip width is irrelevant
  to the top of the spectrum; the `(1+s)^{-1}` weight, not the strip, is what makes the
  Gram low-rank.
- Cumulative trace share at N=2310 (sigma_N): k=1 24%, k=4 54%, k=16 84%, k=48 96%.

## 8. The delta in "Weil + (FF spectral delta) => Goldbach"

Dictionary (same as FF_GRAM.md): N -> |F| = q^n, log N -> n log q,
S(N) -> S_F(F) = prod_{P nmid F} (1-2/|P|)/(1-1/|P|)^2 * prod_{P|F} 1/(1-1/|P|),
Lambda_N -> Lambda_F = sqrt(S_F(F)) (n log q)^{3/2} q^{-n/2}.

For a prescribed h(n) -> infinity define

    delta_n := h(n)^2 (n log q)^3 / (q^n S_F(F)) = h(n)^2 Lambda_F^2 / S_F(F)^2
               (admissible while delta_n <= 1/4).

FF-Hypothesis S(delta): X_F(q) = det(1 - (4/Lambda_F^2) q(1-q) T_F^2) has no zero with
Re q > 1 - delta_n.

Equivalences (Li-Liu (2.20)-(2.24) algebra, checked numerically):
- factor zeros: q(1-q) = Lambda_F^2/(4 mu_j^2), mu_j = eigenvalues of T_F,
  d_j = Lambda_F^2/mu_j^2:  d_j>1 -> Re q = 1/2;  d_j=1 -> double zero at 1/2;
  0<d_j<1 -> real pair q = 1/2 +- (1/2) sqrt(1-d_j).
- q_+ = 1 - eps(M), eps(M) = (1 - sqrt(1 - Lambda_F^2/M^2))/2, eps(M)(1-eps(M)) =
  Lambda_F^2/(4M^2), M = max |mu_j|.
- no zero in Re q > 1-delta  <=>  ||T_F|| <= Lambda_F / (2 sqrt(delta(1-delta)))
  <=>  M <= Lambda_F / (2 sqrt(delta(1-delta))).
- S(delta_n)  <=>  ||T_F|| <= S_F(F)/(2 h(n) sqrt(1-delta_n))  ~  S_F/(2h):
  i.e. ||T_F|| = o(S_F(F)) at rate h;  conclusion G(F) = c S_F(F) + O(S_F(F)/h(n)).
- Strong form FF-R: all zeros on Re q = 1/2  <=>  ||T_F|| <= Lambda_F;  remainder O(Lambda_F).

What Weil gives: |alpha_j(chi)| = q^{1/2} for all odd chi mod F (FF-GRH, a theorem).
That fixes the L-zero positions, not the spectrum of T_F.

Checked numbers:
- Z: delta_N := h^2 (log N)^3/(N S(N)) equals h^2 Lambda_N^2/S(N)^2 (machine precision,
  N = 2310, 6006, 30030);  Lambda_N/(2 sqrt(delta(1-delta))) = S(N)/(2h sqrt(1-delta))
  (1.5220 / 1.1794 / 1.4751 for h=1.7).
- zero classification: 20000 random (Lambda, mu) pairs, 0 failures (up to floating-point
  cancellation at d << 1, rel err ~ 4e-9).
- FF admissibility (h=1, q=3): delta_n <= 1/4 first at n=9 (delta_9 = 0.124; n=8: 0.261).

Caveats:
- T_F is undefined until the FF analogue of K_F (the Beta model) is chosen;  K_N is an
  archimedean object.  Our annulus Gram: ||P_F|| ~ 2-3 against S_F(F) ~ 0.4, so the
  delta-inequality is far from being supplied by Weil (P_F alone exceeds it).
- Alternative reading: delta = saving beyond Weil = theta - 1/2 > 0, where theta is the
  level of distribution for irreducibles in AP.  Sawin (2019): theta up to 3/4 for
  q >= 23173;  Sawin-Shusterman (2022): twin/Goldbach for q > 685090 p^2.  For small q
  no theta > 1/2 is known.

## 9. A1 + A2 results (2026-12-15)

### A1: finite-model operator norms (`a1_ops.py`)

Nystrom discretisation on the two boundary lines sigma in {sigma_N, 1/8}, kernel divided
by (1+s)(1+zbar); matrices (2 phi) etc.  K_N formula used:
  K_N(s,zbar) = S(N)(pi/N)^{s+zbar} P_N^Euler(s+zbar) zeta(1-s-zbar) X1(s)X1(zbar)
  (verified numerically against the Beta definition K^-: ratio 1.0; note the factor
  (pi/N)^{s+z} in (2.12) is missing in the pdftotext extraction).
Validation: P-part reproduces the earlier ||P_N|| numbers (6.656 vs 6.658; 10.44-10.45
vs 10.512; 11.881 vs 11.872); T-part gives ||T_30030||/Lambda_N = 0.92 (coarse grid)
against Li-Liu's 0.8269 (their fine grid T=40, dt=1/16).

| N | grid (T,dt) | ||P|| | ||D|| | ||K|| | ||T|| | Lambda_N | ||T||/Lambda |
|---|---|---|---|---|---|---|---|
| 210 | 10, .5 | 6.66 | 9.73 | 7.86 | 1.43 | 1.754 | 0.81 |
| 2310 | 10, .25 | 10.44 | 11.30 | 5.54 | 0.742 | 0.972 | 0.76 |
| 2310 | 10, .125 | 10.45 | 11.18 | 5.47 | 0.732 | 0.972 | 0.75 |
| 6006 | 10, .25 | 11.88 | 12.42 | 4.67 | 0.644 | 0.649 | 0.99 |
| 30030 | 8, .5 | 15.06 | 17.81 | 5.95 | 0.397 | 0.432 | 0.92 |

Traces: tr P = 19.2 / 41.5 / 54.1 / 68.6;  tr D = 48.8 / 67.2 / 78.2 / 94.7;
tr K = -30.8 / -25.8 / -24.0 / -26.3;  tr T ~ 0 (0.07 .. 0.12).

Findings:
- ||P_N|| and ||D_N|| are comparable, both ~ 1.4-1.7 log N (D a bit larger);
  ||K_N|| ~ 0.3-0.6 log N;  the residual ||T_N|| = ||P-D-K|| is 30-50x smaller than
  any of the three: massive cancellation.
- ||T_N|| / Lambda_N = 0.81, 0.75, 0.99, 0.92 (coarse at 30030; paper's fine 0.827).
  The spectral hypothesis is TIGHT: the finite model sits at 0.75-1.0 of the threshold.
  No comfortable margin - a proof has to be sharp.

### A2: arithmetic probe to N <= 1e7 (`a2_probe.py`)

86 samples: 39 random even N in (1e5,1e6), (1e6,5e6), (5e6,1e7) + 47 primorial-heavy N
(products/multiples of 2*3*5*7*11*13*17*19 and combos of small primes; S(N) up to 5.46).
max |G(N)-cS(N)| / Lambda_N = 0.1874 (N=821146);
no ratio > 0.19; the overall max over all even N <= 60000 remains 0.2848 (N=3742).
No drift toward 1; nothing falsifies Hypothesis R up to 1e7.


### 9.1 Re-check of the finite-model ratio (item 2) and a fixed numerical bug

- Found and fixed a bug in the zeta-based evaluation of D_N(w) added in a1_ops.py
  (the G-correction sum must run over ALL primes; subtracting p|N separately).  Now
  D_zeta agrees with direct Lambda^2 sums: D_6006(w=2)=0.027035 (direct 0.02704),
  w=1: 0.32823, w=0.5: 2.5194.
- Converged finite-model norms (fixed D):
    N=2310  T=10 dt=0.25: ||T||=0.742  (Lambda=0.972 -> ratio 0.76)
    N=6006  T=10 dt=0.25: ||T||=0.644  (Lambda=0.649 -> ratio 0.992)
    N=6006  T=10 dt=0.125: ||T||=0.651 -> ratio 1.003
    N=30030 T=10 dt=0.25 (old D, same to ~1%): ||T||=0.335, ratio 0.775
      (Li-Liu's own fine grid: 0.8269)
- So at N=6006 the ratio sits AT the threshold (0.99-1.00), within numerical error;
  no clear violation.  (N=6006 < e^10, outside the theorem's claimed range anyway.)
  To settle: 6006 at T=20, dt=0.0625.

### 9.2 Diagonal FF target (item 1) - bookkeeping sketch

Using Cantarini's diagonal version: sum over k only, fixed class x == F mod k, y = N.

  FF-dEH_mu(theta'): sum_{(k,F)=1, deg k<=theta'n} |T_F(k)| << q^n/n^A,
    T_F(k) = sum_{x == F mod k} Lambda(x) g(F-x) - (1/phi(k)) sum_x Lambda(x) g(F-x).

Steps worked out:
 1. k non-squarefree: F-x = k y => mu(F-x)=0 => first sum vanishes identically.
    (The average term stays; it is small by the same argument applied to phi(k).)
 2. k squarefree: x = F - k y  =>  mu(F-x) = mu(k) mu(y) (if (k,y)=1).
 3. Lambda(F-ky) = sum_{d | F-ky} mu(d) deg((F-ky)/d):
    y == F k^{-1} mod d  (modulus d only, NOT d*k).
 4. inner sum = mu-sum in AP mod d; Sawin-Shusterman Thm 1.7 requires
    deg d <= (1-eta)(n - deg k).
 5. leftover range deg d > (1-eta)(n-deg k): set m = (F-ky)/d (small degree);
    leads to two-point sums sum_d mu(d) mu(F - m d) over an AP: the bilinear
    mu*mu affine-linear correlation; NOT covered by SS Thm 1.3 (fixed shifts)
    nor by Sawin-Shusterman arXiv:2008.09905 (single mu on polynomial sequences) -
    unless an affine-linear two-point version is available.
    UPDATE: SS Thm 4.5 with n=2 does cover affine-linear two-point mu*mu
    (ATTACK_EH.md, ninth pass); the boundary case is proved by degree slices
    (BOUNDARY_GAP.md / ff_goldbach_note.tex), not by this route.

## Files

    refs/liu_lijiamin_goldbach.pdf   Li & Liu, 63 pp.
    refs/liu.txt                     pdftotext -layout extraction
    scripts/probe.py                 the check above (runs in ~1 min)
    data/probe_results.csv           N, S(N), err, Lambda_N, ratio for even N <= 60000
    scripts/ff_gram.py, ff_classmass.py, ff_probe.py, FF_GRAM.md   function-field analogue
    scripts/znchars.py, split_check.py, gram_z.py   item 2 and item 1
    docs/notes/STATUS.md             one-page digest of the state (what is new / not new)
    scripts/a1_ops.py                finite-model norms of P, D, K, T
    scripts/a2_probe.py              probe to N <= 1e7 (sampled + primorial-heavy)


### 9.3 Fine-grid check at N=6006 (fine6006.py)

T=20, dt=0.125 (642 nodes, 1923 distinct w):
   ||P||=11.869  ||D||=12.229  ||K||=4.594  ||T||=0.6612
   Lambda_6006 = 0.6490  =>  ||T_N|| / Lambda_N = 1.0188

Previous coarser grid: T=10,dt=.125 gave 1.003; T=20,dt=.25 gave .992.
So refining pushes the ratio slightly ABOVE 1 (~1.02).  At N=6006, Hypothesis R
(||T_N|| <= Lambda_N) appears numerically to FAIL by ~2% (discretisation error est.
<1%).  N=6006 < e^10 is below the range in which Li-Liu assert their theorem; no
contradiction, but a warning: the finite-model ratio sits at/above the threshold.


### 9.4 Settled: ||T_6006||/Lambda_6006 = 1.017 (robust); FF boundary case test

N=6006 refined (settle6006.py; LP tail now via E1(w log P); PL=5e5 vs 2e6 same):
   T=16, dt=1/8 : ratio 1.0146
   T=16, dt=1/16: ratio 1.0136
   T=20, dt=1/8 : ratio 1.0188
   T=20, dt=1/16: ratio 1.0177
   => converged ||T||=0.660, ratio ~1.017: Hypothesis R fails at N=6006 by ~1.7%
      (robust).  N=6006 < e^10, below Li-Liu's asserted range: no contradiction.

FF boundary case test (ff_boundary_test.py, q=3):
   S = sum_{z in M_d} Lambda(F-kz) mu(z), deg F=n, deg k=e, d=n-e (deg a = m+d boundary)
   mean |S|/q^d over 8 random (F,k) coprime:
     d=5: 0.068 (e=2), 0.084 (e=3)
     d=4: 0.100 (e=1,n5), 0.065 (e=2,n6), 0.139 (e=3,n7), 0.181 (e=4,n8)
     d=3: 0.116 (e=2,n5), 0.194 (e=3,n6), 0.301 (e=4,n7), 0.389 (e=5,n8)
   => clear cancellation in the boundary case (ratio shrinks with d, grows with e),
      numerically consistent with a boundary version of Cor 6.1.


### 9.5 Scan of ||T_N||/Lambda_N for several N (settle6006.py, T=8, PL=5e5)

  N      dt=1/2    dt=1/4   dt=1/8
  3030   1.116     0.828    0.792
  3990   1.123     0.913
  4290   0.981     0.972
  7410   1.189     0.915
  10010  1.313     0.983
  (8190 skipped: NOT squarefree (contains 9); znchars only handles squarefree N)
  earlier: 2310: 0.76 ; 6006: 1.017 ; 30030: 0.78 (coarse) / 0.83 (paper)

Coarse dt=1/2 grossly overestimates (grid dependence is large: matrices with ~66 nodes).
After refinement all N go below 1 except 6006 (1.017 at dt=1/16, T=20).
Tentative conclusion: no systematic exceedance; 6006 is isolated so far.


### 9.6 znchars squarefree check fixed; scaling trick for the Cor 6.1 boundary

- znchars.ZN now actually rejects non-squarefree N (8190 = 2*3^2*5*7*13 was silently
  accepted before; its ratio 13.7 in 9.5 is garbage and excluded).
- Scaling attempt for the boundary case: for c in F_q^* let
    T(c) = sum_{z in M_d} Lambda(F - c k z) mu(z) = sum_{z} Lambda(c^{-1}F - k z) mu(z)
  (units).  For c != 1: deg(F - c k z) = n = m+d (leading coefficients 1 and c do not
  cancel), so Cor. 6.1 applies to T(c) (up to monic normalisation of c^{-1}F k).
  The target T(1) is precisely the c=1 member and cannot be isolated as a linear
  combination of the T(c), c != 1: Fourier orthogonality on F_q^* gives back T(1)
  tautologically.  So the scaling trick does not remove the boundary gap.


### 9.7 Verification scripts (after final edits)

- verify_paper.py: A Lambda identity, B FF-Lemmas 1-2 constants, C FF-Lemma 3 partial,
  D F_3 exceptions, E FF orthogonality  -- ALL PASS
- verify_proofs.py: transfer identities F1 mu^2 expansion, F3 S1 (x vs d,b),
  F4 S2 (x vs k-sum)  -- PASS  (found & fixed sign error in S2 coefficient;
  now deg k - deg(F-x))
- verify_prop81.py: P1/P2 parametrisation+identity (90 cases), P3 inner-sum ratio
  (~0.2-0.4 q^d'), P4 trivial count, P5 exponent bookkeeping -- ALL PASS
- ff_lem12_check.py, ff_boundary_test.py, settle6006.py as before.
Everything in ENFORCERS.md.
