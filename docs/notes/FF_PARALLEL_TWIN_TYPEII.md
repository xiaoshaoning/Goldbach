# Function-field parallel of the remaining Twin Type II estimate

## 1. The remaining Z task, stated again

Need, for some fixed A>0,
    sum_{k<=K,m} mu(m) log m * A(km-h) W(km-h) << N / (log N)^A,
    K=N^{theta'},  theta'<1/2,
where A is the rough large-divisor convolution and the cutoff k<=K is
essential (full k gives Lambda x Lambda twin correlation).

Equivalent determinant/QY form:
    (D+h)/k = (D'+h)/k',   D=d*ell, D'=d'*ell',
with fixed shift h, Möbius weights, summed k,k'<=N^{theta'}.

## 2. FF parallel

In F_q[t], the twin twisted EH_mu^h(theta') is proved as follows:

1. For squarefree k of degree e<=theta' n and residue a mod k, write
   x = a + k y (y of degree d'=n-e); the inner sum becomes
       sum_{deg y=d'} Lambda(a+k y) mu(a+h+k y).
2. Apply SS Corollary 6.1 (a corollary of SS Theorem 4.5 linear forms in
   mu) with variable y.  Conditions are degree inequalities:
       deg(a) < e + d',   e <= alpha d',   etc,
   and the forms are distinct; the bound is
       |sum_{deg y=d'} Lambda(a+k y) mu(a+h+k y)|
           << q^{d'(1-c)},   c>0 uniform in k,a,h.
3. Sum over all squarefree k of degree e<=theta'n (about q^e choices):
       q^e * q^{(n-e)(1-c)}
   dominated by q^{n(1-c(1-theta'))}, an exponential saving that beats
   every polynomial/log weight (including deg k, h, box counts).
4. The engine proving SS Thm 4.5/Cor 6.1:
   - Stickelberger/Pellet: mu(f)=(-1)^{deg f} chi(Disc f);
   - Frobenius derivative: for f=r+s^p M, (s^p)'=0, so
     s -> mu(r+s^p M) is a quadratic Dirichlet character in s
     (SS Lemma 3.2);
   - derivative fibre count g->g' (SS Prop. 4.1, kernel F_q[T^p]);
   - short character sums over affine boxes via Weil/Deligne purity
     (SS Cor. 2.7);
   - character orthogonality, gcd counting and CRT -> SS Prop. 4.3/
     Thm 4.5 -> Cor. 6.1.
The FF proof has NO auxiliary LWW QY/Cauchy/major-arc; the uniform
per-k exponential saving q^{d'(1-c)} is the direct engine.

## 3. What "following the FF parallel" means over Z

The direct Z counterparts of the FF steps would be:

- Step 1 (exterior/tensor parity): established.  mu(d)mu(m) is the parity
  trace of [d] tensor [m]; finite homology probe verifies parity trace =
  T3W exactly, but there is no determinant-preserving differential and no
  small model.
- Step 2 (SS Lemma 3.2, mu on a Frobenius translation line): missing over Z.
  There is no p-th-power derivative collapse on integers; the closest is
  Alpoge D/Cartier on q-expansions / prime suspension T_p, which encodes
  local divisibility but does not turn mu of a linear form into a character
  of a translation parameter.
- Step 3 (short character sum Cor 2.7 -> pointwise saving in k): missing
  uniform Z analogue.  GRH gives square-root bounds for single-character
  sums of mu/Lambda in AP, but the needed determinant/product average
  Lambda x mu (SS Cor 6.1 analogue) is a two-point correlation; LWW/Hughes
  fixed-form results give fixed log saving with constants depending on k,
  not uniform in k<=N^{theta'}.
- Step 4 (sum over q^e choices of k): in FF the exponential saving
  q^{d'(1-c)} absorbs q^e.  In Z we sum over k<=N^{theta'} (~N^{theta'}
  terms); a fixed log saving per k cannot absorb this without uniformity/
  cancellation across k.  That is exactly the large summed denominator
  k,k' in the QY.

## 4. Possible FF-style substitutions

- Substitute SS Cor. 2.7 (Weil bound for quadratic character on affine
  boxes) by a **uniform-in-k Z character-sum/spectral bound** for the
  determinant form
      km - d*ell = h.
  Natural candidates:
  * spectral/Kloosterman shifted-convolution bounds (Deshouillers--Iwaniec,
    Heath-Brown, BFI) for the determinant surface, uniform in k,k'<=N^{theta'};
  * a GRH-based high-conductor character-sum bound combined with a two-point
    large sieve for mu in the factor variables.
- Substitute Prop. 4.1 derivative fibres by Iadp-adic/divisor stratification
  of the determinant equation (what we called Type I/II decomposition):
  the analogue of "many polynomials share derivative" would be a divisor/
  congruence stratification where the k-sum loses only a log power.  The
  homology model shows that no differential preserves the determinant, so
  this stratification must be analytic (LWW/QY or spectral), not
  topological.

## 5. Status

The FF parallel identifies precisely the two missing Z substitutes:
(1) a uniform per-k Lambda x mu linear-form bound with log/power saving
    beating the N^{theta'} count of k's (the SS Cor 6.1 analogue);
(2) either a GRH-driven high-conductor two-point large sieve or a spectral/
    Kloosterman bound for the determinant equation to replace the
    Deligne/Weil short character sum.
Neither exists yet; this is the same remaining Twin Type II gap in FF
language.

## 6. Quantitative mismatch when imitating FF per-k bound over Z

FF:
- For each k of degree e, SS Cor. 6.1 gives q^{d'(1-c)} with d'=n-e.
- There are q^e choices of k; sum is
      q^e * q^{(n-e)(1-c)} = q^{n(1-c(1-theta'))}
  exponentially smaller than q^n, so ANY c>0 wins and absorbs all
  polynomial factors (including deg k<=n).

Z attempt (termwise per-k):
- Fixed-shift LWW/Hughes for a fixed k gives (N/k)L^{-c_k}, c_k>0 fixed
  but constants/saving depend on k; even if uniform with fixed c,
      sum_{k<=K} (N/k)L^{-c} ~ N L^{1-c},
  only a positive power of log if c>1 or negative if c<1, but never
  N/L^A for arbitrary fixed A without c>A+1.  More importantly constants
  grow with k; and if one only gets a power saving N^{-delta} per k,
      sum_{k<=K} N^{1-delta} = N^{1+theta'-delta}
  only beats N if delta>theta' (a high bar).
- Therefore direct termwise imitation of FF's Cor. 6.1 sum cannot produce
  the required saving unless:
   (a) per-k saving is exponential-like or power with delta>theta'
       uniformly in k, or
   (b) cancellation across different k,k' is exploited before summing
       (the QY/determinant operator route).
The FF exponential saving is qualitatively stronger than fixed log/power
savings and is why q^e choices are harmless there.

What the FF proof suggests as Z target:
- Find a Z analogue of the Cor. 6.1 bound that is **uniform in k** and
  has saving depending on the variable/degree scale so that summing k does
  not lose K; in Z the only likely mechanism is the sign-preserving QY
  averaging over k,k' (or a determinant-surface spectral bound that
  directly handles the sum over k,k', not termwise k).
- Spectral/Kloosterman shifted-convolution methods must therefore be
  applied to the **summed determinant equation** km-d*ell=h with k,k' as
  variables, not to each k separately; termwise spectral bounds with
  power savings <theta' would be insufficient.
