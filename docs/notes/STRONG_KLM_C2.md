# Using a strong version of the Yildirim/KLM pair-correlation input

We record what "strong version of item 2" would mean and exactly what it
would give.

## 1. KLM/Yildirim pair-correlation statements

Yildirim (1991) / KLM (2026) define F_q(x,T;a), F_q^+(x,T;a) and prove
under GRH:
- Theorem 3: F_q(x,T)<<phi(q)T log x for q<=sqrt{x}/log^{2+eps} and
  T>=x/phi(q).
- Conjecture 2 (pointwise in q): for fixed eps>0, as x->infty,
      F_q(x,T)<<phi(q)T x^eps,  F_q^+(x,T)<<phi(q)T x^eps
  uniformly for 1<=q<=x^{1-eps}, (a,q)=1, x^eps<=T<x.
- KLM show GRH + Conjecture 2 implies
      psi(x;q,a)-x/phi(q) << sqrt(x/q) x^eps,
  and summing q<=x^{1-4eps} gives EH_Lambda(theta<1).

## 2. Strong sufficient hypothesis for AC2

The strongest natural version is pointwise Conjecture 2:
    (C2^strong) for every fixed eps>0,
        sup_{T'<=T} F_q(x,T';a) << phi(q) T x^eps
    uniformly q<=Q<=x^{1-eps}, (a,q)=1, x^eps<=T<x.
Then immediately
    sum_{q<=Q} max_a sup_{T'<=T} F_q(x,T';a)
      << sum_{q<=Q} phi(q) T x^eps << Q^2 T x^eps,
i.e. AC2 follows at once.

Consequences:
- AC2 => EH_Lambda(theta) for every theta<1 (KLM), hence first Goldbach
  input.
- It still does NOT give twisted EH_mu / Lambda x mu (the second input):
  zero pair correlation does not bound two-point mu correlations in AP.
- It is much stronger than current theorems: Yildirim/KLM's proven ranges
  require T>=x/phi(q) (and q<=sqrt x), whereas C2^strong requires
  x^eps<=T including the short-height range T<x/phi(q), which is the
  open bulk.

## 3. What is actually known vs needed

Known under GRH:
- individual character zero-sum bounds, trivial estimate
  F_q<<T(phi(q)log)^2;
- Yildirim/KLM ranges T>=x/phi(q), q<=sqrt{x}/log^2;
- CLR averaged large sieve for q>x^{1/2}, character-average/diagonal,
  smooth windows.
Needed for C2^strong:
- control of zero pair correlations at all short heights T in
  [x^eps, x/phi(q)] uniformly in q<=x^{1-eps} and a mod q;
- sharp height cutoff rather than smooth windows;
- off-diagonal character pairs chi1!=chi2 beyond diagonal averages.
None follows from GRH/Alpoge-Furman/Montgomery second moments; C2^strong
is a genuine strengthening of the pair-correlation conjecture.

## 4. Could a "strong version" be proved from tensor geometry or current machinery?

- Tensor geometry/ERH: one-sided prime excess at sqrt resolution, no
  two-point zero functional; cannot.
- Alpoge-Furman finite compression/rank-trace: lower rank bounds and
  diagonal HS evaluations only; wrong direction/missing max_a/short T.
- Function-field Weil/Deligne: proves the analogous pointwise/strong
  pair-correlation bounds in the large-q/geometric regime via purity of
  trace sheaves; no Z transfer.
Thus C2^strong remains an open conjecture, not a theorem currently
available.

## 5. Status

Using the strong pointwise Yildirim/KLM pair-correlation C2^strong gives
AC2 and EH_Lambda(theta<1) immediately, but:
1. it is not proved by current methods (short-T/max_a/sharp-cutoff bulk);
2. Goldbach still additionally needs twisted EH_mu (second input), and
   twin primes need the fixed-shift twisted EH_mu^h.
So it is a clean sufficient hypothesis, but not a closing input unless
C2^strong is actually proved or replaced by a new theorem.


## 6. Finite coding diagnostic: large-x phases suppress max_a

`scripts/ac2_dirichlet_family_probe.py` computes critical-line zeros for
all real characters mod 8,12,24 (elementary 2-groups; T<=60) and forms the
weighted pair sum with the explicit-formula phase x^{i(gamma1-gamma2)}.

Results (T=60):
- At x=1 (log x=0) all character weights at a=1 add positively:
  max_a F/(phi(q)T)=8.35 (q=8), 7.95 (q=12), 22.73 (q=24),
  max/avg ~3.6,3.5,7.2 (growing like #characters);
  real-character/imprimitive cross terms add constructively.
- With log x=10:
  max/(phi(q)T)=0.96, 0.99, 1.06; max/avg=1.18,1.23,1.18.
- With log x=100:
  max/(phi(q)T)=1.12,1.25,1.77; max/avg=1.32,1.42,1.72.

Interpretation: for large x the phases x^{i gamma} randomise the
character-pair cross terms; max_a no longer loses phi(q) in this finite
sample. The remaining max/(phi T) grows slowly with T (roughly log-like,
consistent with the trivial zero count), absorbable by x^eps for large x.
This supports the plausibility of pointwise C2^strong (and certainly AC2)
but is finite diagnostic only; it does not prove uniform max_a/sharp-T
bounds, and omits complex characters and imprimitive duplication effects.


## 7. Scan over log x at q=11, T=30

`scripts/ac2_complex_logx_scan.py` evaluates F_{q,a}(x,30) for all
characters mod 11 at 104 log x values (0..200 plus 300,500,1000).

- At log x=0: max/avg=8.95, maxF=6170, F(a=1)=6170 (all phases positive).
- For all sampled log x>=2, max/avg is ~1.2-1.8 (worst in scan ~1.8);
  max/(phi T)~1.0-1.6; no resonant spikes found up to log x=1000.
- Finite sample only; simultaneous phase alignment of finitely many
  zero differences could in principle occur at very large log x, but
  within the polynomial x range relevant to C2^strong/AC2 no resonance
  appears in this finite model.
