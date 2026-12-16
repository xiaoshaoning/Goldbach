# Z-side attack: twisted EH_mu at arbitrarily small level theta'

We record a concrete reduction/attempt following the Z_RESUME_PLAN priority (A)
(twin fixed-shift twisted EH_mu) and the Goldbach diagonal variant.

## 0. Key simplification from AC2: theta' can be arbitrarily small

KLM_AVERAGED.md shows: GRH + AC2 implies EH_Lambda(theta) for every theta < 1
(with some power saving).  The Huang-Li/Cantarini (Goldbach) and
Murty-Vatwani (twin) transfers need theta + theta' > 1.  Hence, accepting AC2
as the first input, it is enough to prove twisted EH_mu at **any fixed
level theta' > 0**:
   for every A and fixed theta'>0,
   sum_{k<=N^{theta'}} max_a |AP deviation of Lambda(n) mu(n+h)| << N/L^A.
So the critical modulus exponent need not be 0.48; it can be taken as small
as desired (at the cost of taking theta=1-theta' very close to 1 in AC2).

## 1. Twin target (fixed h != 0)

Write for (a,k)=1, n=a+k m:
  Lambda(n) mu(n+h) = Lambda(a+k m) mu((a+h)+k m).
Hughes arXiv:2612.15815 proves fixed-form correlations
  sum_{m<=X} g(a1 m+b1) f(a2 m+b2) << X L^{-1/2+eta}
with implied constants depending on the forms (and fixed modulus/character
in Remark 45).  Two obstructions to using it uniformly at k<=N^{theta'}:

(i) **Growing coefficients/constants.**  Here a1=k and the intercepts a,
    a+h depend on k (and on the residue a mod k).  Hughes' constants depend
    on the fixed forms; the OpenAI/LWW block construction has a hard modulus
    cap log k <= O((log X)^{15/A}) (OPENAI_THRESHOLD.md (M)), far below
    k <= N^{theta'}.  No uniformity in growing k or a is available.

(ii) **Summing over k and max_a.**  Character orthogonality gives
       S_{k,a} = (1/phi(k)) sum_{chi mod k} bar{chi}(a) D_chi,
       D_chi = sum_{n<=N} Lambda(n) mu(n+h) chi(n) - principal term.
     A bound max_chi |D_chi| << N L^{-B} only yields |S_{k,a}| << N L^{-B};
     summing k<=N^{theta'} would give N^{1+theta'} L^{-B}, too large.
     Even using the trivial |S_{k,a}| << N/k as a cap, we need a genuine
     log saving relative to N/k on most/all moduli: |S_{k,a}| << (N/k)L^{-B}
     would sum to N L^{-B} log N, sufficient for any A<B.
     Hughes' fixed-modulus bound is only N L^{-B}, losing the 1/k factor
     from character orthogonality; a uniform square-root character average
     or large sieve for these twisted correlations would be needed.
     The ordinary large sieve gives
       sum_{k<=K} sum_a |S_{k,a}|^2 << (K^2+N) sum_n Lambda(n)^2
                                        ~ N^2 log N,
     and max_a/Cauchy over moduli loses a power K^{1/2}=N^{theta'/2},
     not a log saving.  So large sieve does not close the target either.

## 2. Goldbach diagonal target

For Goldbach the residue is pinned to a=N (mod k), with growing shift h=N:
  n=N-km,  mu(N-n)=mu(k m)=mu(k)mu(m) if (k,m)=1, else 0.
The k=1 average term is
  C(N)=sum_{n<N} Lambda(n) mu(N-n),
which is a fixed affine-form correlation with forms n and N-n, but the
constant N grows and at cutoff X=N gives log(shift)=log X, violating the
Hughes/LWW/OpenAI shift cap (OPENAI_THRESHOLD.md (H)).  So even the k=1 term
is not covered by current fixed-shift theorems.  For k>=1 the forms are
m and N-km with growing coefficient k and intercept N; both the growing
shift and growing modulus obstructions occur simultaneously.

## 3. What would be enough (sharpened targets)

For twin (fixed h): prove, for some theta'>0 and every A,
  max_{k<=N^{theta'}, (a,k)=1} |S_{k,a}|
    << (N/k) L^{-A-1}     (or a version whose sum over k is << N/L^A).
This requires:
  - a version of the Hughes/LWW bilinear estimate uniform in growing
    coefficients up to k<=N^{theta'} and residues a mod k;
  - retaining the 1/k normalization from character orthogonality (or an
    average over k with max_a);
  - arbitrary log saving (not just fixed L^{-1/2+eta}).

For Goldbach: the same plus replacing fixed h by h=N in the backward shift,
which is outside the sub-polynomial shift regime of the current tensor/block
proofs.

## 4. Status

No proof of the needed uniform/growing-modulus correlation was obtained.
The concrete new piece is the observation that AC2 allows theta' to be
arbitrarily small, reducing the twin target to growing moduli k<=N^{theta'}
for ANY fixed theta'>0, with the precise required normalization
(N/k)L^{-B} (or summed average) rather than merely N L^{-B} per modulus.
The obstruction is the lack of uniformity of Hughes/LWW/OpenAI in growing
moduli/shifts and the loss of the 1/k normalization under character
orthogonality.
