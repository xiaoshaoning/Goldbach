# Attempt at the weighted operator moment bound for summed k,k'<=N^{theta'}

We attempt item 1: adapt LWW Prop5.3/Prop4.6 weighted operator moment
estimate to the QY variables k,k'<=K=N^{theta'}.

## 1. The needed estimate

After six-character separation and expanding weights, the QY major-arc
operator involves a sum of the form
    Q(k,k'; D,D') = sum_{k,k'<=K} 1_{k<=K}1_{k'<=K}
        sum_{D=d ell, D'=d'ell'} mu(d)c_V(ell) mu(d')c_V(ell')
        ... e(h_f(k'D - kD' + h(k-k'))/k_f) ...
with fraction equality / kernel normalization, and D,D'~N.
The target is an operator/moment bound of order
    |QY| <<_A N L^{-2A}
uniformly in K<=N^{1/2-eps}, so that Cauchy over the common cofactor
gives T3W <<_A N L^{-A} (or any fixed negative log saving).

## 2. First elementary attempt: Cauchy in k,k'

Write the sum over k,k' with bounded coefficients 1_{k<=K}.  If one
simply applies Cauchy over k,k' (or counts pairs), one gets a factor K^2
or at best K (diagonal/off-diagonal):
    sum_{k,k'<=K} |a_k||a_{k'}| <= K sum_k |a_k|^2
or absolute count ~K^2.
The finite probes confirm the naive size:
- qy_matrix_operator_probe.py: M=GG^T PSD spectral radius ~1.6e6-1.4e7
  at N=5000,K<=80, far larger than N;
- qy_offdiag_cancel_probe.py: OffSigned=OffAbs, OffAbs/N~K/4 up to
  N=16000,K=48 (no cancellation after m-Cauchy);
- qy_r_cauchy_probe.py: Qr_signed/N~2e3-1e4, while T3W^2/(R Qr)
  ~0.06-0.15, so Cauchy needs substantial extra cancellation.
Thus an elementary Cauchy/counting bound cannot reach N/L^{2A}; it loses
at least a power of K.

## 3. Can the major-arc phase e(h_f(k'D-kD')/k_f) cancel k,k'?

For fixed frequency modulus k_f<=L^{A0}:
- k,k' only appear modulo k_f in the additive phase (and in the
  characters modulo k_f); summing k,k' in arithmetic progressions mod k_f
  gives ~K/k_f terms per residue, so the **number** of pairs is not
  reduced by k_f (it carries a factor ~K^2/k_f, or K^2 after characters).
- The phase depends on k,k' multiplied by D,D'; after separation via six
  Dirichlet characters, the sums over k,k' with characters mod k_f are
  bounded by character sums of length K, which are O(K) (no power saving
  better than log/character cancellation; k_f tiny).
- Thus phase separation alone does not cancel K^2; cancellation must come
  from the D,D' divisor/factorization sums and the LWW primitive-vector
  operator in the m,n,r,s-type variables.  LWW's QY operator achieves
  this by using the prime-band product structure of a,b to organize
  congruence/primitive vectors and by having a,b subpolynomial; for
  arbitrary k,k' there is no prime-band tuple/Frobenius structure to
  supply the needed congruence saving.

## 4. Attempt to replace prime-band structure by divisor/SL2 structure

One can try to organize k,k' by gcd/Smith normal form of the matrix
[[k',k],[D',D]] and apply the SL2 primitive-vector operator argument:
- determinant of this matrix is k'D-kD'=h(k-k'), not fixed h, so the
  SL2 determinant equation depends on h(k-k') and is not a constant-det
  orbit;
- after fixing k,k', det is constant, but LWW Props 4.3-4.6 would be
  applied for each pair k,k' uniformly; summing the resulting bounds
  again loses K^2 unless the operator norm decays in k,k'.
- The finite SL2 determinant graph under rough/cutoff constraints had 31
  isolated vertices and no edges (STRENGTHEN_COHOMOLOGY_SL2 §7), showing
  no obvious discrete SL2 path/congruence structure survives the
  constraints.

## 5. What would be required

To close item 1, one needs a genuinely stronger **weighted operator
moment inequality** uniform in K:
    |sum_{k,k'<=K} ... e(h_f(k'D-kD')/k_f) ...| <<_A N L^{-C-2A}
with C independent of K (or with any fixed negative log saving), proved
by exploiting:
- divisor/factorization cancellation in D,D' (spectral/Kloosterman
  estimates), and
- not losing the K^2 count from the denominator variables k,k'.
Equivalently, the determinant-surface spectral estimate must directly
sum over k,k' (not termwise), with a power/log saving that beats K^2.

No elementary Cauchy, character separation, or available LWW operator
argument achieves this; the gap is genuine.
