# Trying the three alternatives for the AC2 boundary/smoothing obstruction

We analyze the three proposed alternatives in TENSOR_AC2_1_5_ATTEMPTS §7.

## Alternative 1: dispersion/cancellation of the boundary cross term

Boundary cross term:
    sum_{q<=Q} max_a Re <psi_T(x,T;a), E_{q,a,H}>,
where E is the contribution of zeros in a height strip of width H near T.

If one only uses Cauchy/trivial bounds:
    |<psi,E>| <= ||psi||_2 ||E||_2,
with ||psi||_2^2=F_q(x,T;a) and ||E||_2^2 << H (phi(q) log)^2, one gets
    sqrt(F_q * H) phi(q) log.
If F_q is bounded trivially by T(phi log)^2, this is
    sqrt(T H) phi(q)^2 log^2,
still carrying phi(q)^2 (or phi(q) if one assumes the target).

Possible dispersion:
- Average over characters mod q by orthogonality: for fixed v,
  psi_T(a) = sum_chi bar{chi}(a) psi_{chi,T};
  E similarly.  The product <psi,E> averaged over a keeps only diagonal
  chi1=chi2 terms.
- But we need max_a and sup over T, and boundary heights; Cauchy over the
  phi(q) characters to recover max_a loses sqrt(phi(q)); diagonal zero
  correlation per character still lacks a power saving/repulsion bound
  for zeros in a strip of width H.  If zero pairs in the strip have
  random-square-root weight, diagonal ||E||_2^2~H phi(q) log (not
  phi^2), giving cross bound sqrt(F * H phi(q)), which with target
  F~phi T gives sqrt(phi^2 T H)=phi sqrt(TH), still too big by sqrt(TH)
  unless H<<1/T.
- A genuine dispersion inequality over q,a,T requiring cancellation of
  character-pair/boundary zero sums is not available; it is again a
  pair-correlation/max_a statement.

Status: reduces to a maximal/off-diagonal zero-pair estimate; no proof.

## Alternative 2: average cutoff position + maximal inequality

F_q(x,T';a) is not monotone in T'?  F_q=∫|psi_{T'}(v)|²e^{-2|v|}dv
with psi summing zeros |gamma|<=T'; adding a zero creates cross terms of
either sign, so F_q can decrease; hence KLM keep sup_{T'<=T} F_q.
Could average over T' in a window and use a maximal inequality.

Obstacles:
- The function T' -> psi_{T'} is a cumulative sum of complex exponentials
  e^{i gamma v} with coefficients from zeros of Dirichlet L-functions.
  There is no orthogonality/minimum spacing of gamma's in vertical
  intervals of length <log(qT) (under GRH zeros can cluster; no uniform
  zero-gap known).  Standard Doob/Hardy-Littlewood maximal inequality for
  orthogonal series requires an orthogonality or almost-orthogonality
  property of the frequencies, not known for zeros.
- A crude maximal bound sup_{T'}F_q(T') <= trivial T(phi log)^2 loses the
  target phi T x^eps unless the boundary density/clustering is controlled.
- Averaging over T' gives control of the average (by integrating
  F_q(T')dT'), but converting average over T' to sup_{T'<=T} loses a
  factor (number of jumps/height).  The number of zero ordinates up to T
  is ~phi(q)T log(qT), so a union bound over jumps loses polynomial T.
- Under GRH one can use zero-density/Jensen to bound zero clusters in
  short intervals; but the resulting bound is again O(phi(q)(h+1/q?)
  log(qT)) and the quadratic pair correlation of a cluster near T can be
  large; no uniform cluster-repulsion theorem is available.

Status: no maximal inequality for the non-orthogonal zero exponential
sum; averaging cannot control sup without cluster/repulsion input.

## Alternative 3: direct sharp-cutoff spectral/character estimate

Keep the sharp height cutoff and attack
    F_q(x,T;a)=sum_{rho1,rho2, |rho|<=T} chi1(a)chi2bar(a) G(rho1,rho2)
directly via the explicit formula:
- F_q is the L² norm over v of the sharp-zero sum
      psi_{T}(v)=sum_{chi mod q} bar{chi}(a) sum_{|rho|<=T} xi(...) x^{i rho?} e^{i rho v}.
- Sharp T enters the explicit formula as the indicator |rho|<=T; dual
  prime-side expression involves a Fejer/Dirichlet kernel of width 1/T in
  the v-conjugate variable, not compactly supported.  The classical
  Montgomery-Vaughan/Large sieve evaluations work for smooth windows
  (compact Fourier support) or averaged windows; for sharp cutoff they
  produce boundary terms with phi(q)^2 (the high-frequency spectrum of
  the indicator).
- Under GRH the sum over individual zeros/characters can be controlled
  pointwise by sqrt(x), but summing phi(q)^2 pairs is far larger; using
  Cauchy over characters loses phi(q), same obstruction as smoothing.
- Known large-sieve/BDHT/CLR results control diagonal/character averages or
  smooth modulus weights, not the sharp max_a quadratic form.
- This is the original AC2 problem: no direct sharp-cutoff spectral bound
  is available.

Status: direct sharp estimate is the target itself; no new proof.

## Overall

None of alternatives 1-3 resolves the boundary/phi(q)^2 obstruction:
1 reduces to off-diagonal zero-pair dispersion/max_a;
2 requires a maximal inequality/cluster bound for zero exponential sums;
3 is the original sharp-cutoff AC2 estimate.
AC2 remains open; the only viable route is a genuinely new pair-correlation
or weighted Farey/Fourier estimate uniform in moduli and sharp cutoff.
