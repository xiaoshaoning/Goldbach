# Trying RMT hybrids with the remaining historical methods

We combine the CUE/GUE random-matrix model with each remaining method to
see whether the arithmetic/zero-pair obstruction is reduced.

## 1. RMT + random multiplicative/Steinhaus Euler product

Replace independent CUE spectra for each `chi mod q` by a random Euler
product with independent Steinhaus phases `z_p` on primes, mandatory
multiplicative relations `z_{mn}=z_m z_n`, and local factors
`(1-chi(p)z_p p^{-s})^{-1}`.  This fixes the “independent spectra vs
character relations” problem in a probabilistic model: the same `z_p`
appears in all `L(s,chi)` for a fixed prime, and tensor/ratio characters
`chi_i^{-1}chi_j` share phases automatically.

What it gives:
- exact moments factor over primes; arithmetic factors are Euler products
  over `p|q` and primes in the short window;
- character orthogonality/product congruence appears automatically in
  the moment expansion;
- makes a more faithful heuristic normalization than independent CUE.

Limitations:
- deterministic Dirichlet characters are not random Steinhaus phases;
  the model replaces the arithmetic problem by a probability space;
- independent prime phases ignore deterministic prime correlations/zero
  locations; no uniform `q<=x^{1-eps}` bound;
- moments are expectation values, not worst-case/max_a bounds;
- the parity/`Lambda` sign pattern is replaced by random signs.

## 2. RMT + CFKRS/Ratios arithmetic factors

Insert CFKRS/Keating--Snaith arithmetic factors into the fourth-moment
prediction, adjusting for conductor `q`, local Euler factors at `p|q`,
and finite-log corrections.

What it gives:
- explains small-q deviations: actual normalized ratios at q=5,7,11 are
  `0.0107,0.0398,0.1620` (T=30,logx=10), rising toward the CUE scale
  ~0.12 as q grows; finite-conductor/arithmetic factors are expected;
- predicts the constant and log power in `T^2log^C(qT)`.

Limitations:
- Ratios/CFKRS remain conjectures for shifted/short-window fourth moments;
- cannot produce a deterministic error term/upper bound;
- no control of parity-sensitive product congruence.

## 3. RMT + BDHT/Bombieri--Vinogradov large sieve

Combine Haar eigenvalue repulsion with large-sieve/BDHT averaging over
moduli `q<=Q` and characters.

What it gives:
- BDHT/BV can average over moduli/characters; RMT supplies the local
  spectral-form-factor normalization;
- suggests an averaged target `sum_{q<=Q} ||K_off(q)||^2 << Q T^2 log^C`.

Limitations:
- fixed-residue `max_a` requires a bilinear/Type I--II input absent from
  the four-prime product congruence;
- BDHT controls second moments, not the subtracted fourth moment;
- parity barrier remains.

## 4. RMT + Montgomery/Özlük/Hejhal pair correlation

Use the GUE two-level correlation/sine form factor as the actual
zero-pair repulsion model, replacing the unknown arithmetic kernel by
the sine-kernel/GUE predictor.

What it gives:
- explicit predicted kernel and normalization; reproduces the CUE
  finite-data range;
- tells us the expected repulsion/off-diagonal shape.

Limitations:
- Montgomery/Özlük/Hejhal pair correlation for Dirichlet L-functions is
  conditional on GRH and requires compact-support test functions;
- our Lorentzian kernel needs `K~log x` truncation;
- no unconditional transfer to fixed q,T/all a.

## 5. RMT + Chowla/parity-breaking sieve

Combine random-matrix spectral repulsion with averaged Chowla / GPY /
BFI-style parity-breaking weights.

What it gives:
- RMT predicts spectral repulsion; Chowla/GPY predicts averaged
  multiplicative cancellation; BFIs suggest bilinear mechanisms.

Limitations:
- RMT has no `mu/Lambda` signs; GPY/Chen do not control subtracted
  fourth moments; BFI requires bilinear structure;
- averaged Chowla short by `Y/Q~Y^0.52` in the Farey version;
- no theorem about deterministic product congruence `mr==ns mod q`.

## 6. RMT + determinantal/Fredholm/Toeplitz/GMC

Use Toeplitz/Fredholm determinants, Selberg integrals, or GMC to evaluate
the off-diagonal fourth moment.

What it gives:
- exact CUE formulas for characteristic-polynomial moments and spectral
  form factor; predicts the scale/connected component;
- formal trace identity `||K_off||^2=tr((K-D)^2)`.

Limitations:
- actual Dirichlet zero sets are not a determinantal point process with
  known kernel; `K` has no product-form potential/Haar measure;
- Haar average gives total/diagonal, not the deterministic variance;
- GMC/random Euler model is heuristic, not arithmetic.

## Outcome

RMT hybrids improve the **normalization** and **probabilistic modeling**:
- random multiplicative Euler product captures character relations;
- CFKRS arithmetic factors explain small-q growth;
- BDHT/BV suggests averaged-moduli formulations;
- Montgomery gives the correct repulsion shape;
- Toeplitz/Fredholm/GMC give exact model formulas.

None yields a deterministic proof of
`||K_off||_F^2<<T^2log^C(qT)` uniformly in `q<=x^{1-eps}`.  The
remaining blockers are unchanged: ensemble-average vs uniform bound,
unproved arithmetic zero repulsion, and the Λ/parity/product-congruence
four-prime core.
