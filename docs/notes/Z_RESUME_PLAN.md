# Resume Z-side programme: Goldbach and twin primes over Z

We return to the integer side after the FF exact-threshold detour.  FF notes
are kept as recorded.  This note fixes the current Z targets and priority.

## Current Z architecture (recap)

Both Goldbach and twin primes over Z reduce to two inputs:

1. **EH_Lambda(theta)** for some theta > 1/2 (all moduli):
   sum_{q<=N^theta} max_a max_y |psi(y;q,a)-y/phi(q)| << N/log^A N.
   Equivalent averaged pair-correlation AC2 (KLM_AVERAGED.md); still open.

2. **Twisted EH_mu** for mu:
   - Goldbach (Huang-Li/Cantarini diagonal):
       sum_{k<=N^{theta'}} max_a |
         sum_{n==N (k)} Lambda(n) mu(N-n)
         - (1/phi(k)) sum_n Lambda(n) mu(N-n) | << N/log^A N,
     with growing shift h=N (backward orientation mu(N-n)).
   - Twin (Murty-Vatwani fixed h != 0):
       sum_{k<=N^{theta'}} max_a |
         sum_{n==a (k)} Lambda(n) mu(n+h)
         - (1/phi(k)) sum_n Lambda(n) mu(n+h) | << N/log^A N.

Recent fixed-form progress (Hughes arXiv:2612.15815; LWW/OpenAI) gives
polylog/power saving for **fixed** affine forms and fixed modulus/shift,
e.g. sum_{n<=X} Lambda(a1 n+b1) mu(a2 n+b2) << X L^{-1/2+eta}.
It is far from either Z target because:
- Goldbach requires growing shift h=N and growing modulus k<=N^{theta'};
- twin requires growing modulus k<=N^{theta'} (even with fixed h);
- and the EH_mu sum over k with max_a requires a **uniform** bound whose
  saving beats the number of moduli: fixing each k with only X L^{-B} is
  not enough after summing k<=N^{theta'} unless the bound already has the
  needed decay in k / the proof averages over moduli.

## Priority order

(A) **Twin-side twisted EH_mu^h with fixed h**, uniform/growing modulus.
    This is structurally closer than Goldbach because the shift is fixed.
    Target: for fixed h != 0 and some theta'>1/2,
      sum_{k<=N^{theta'}} max_a |AP_k(a; h) - avg(k;h)| << N/log^A N.
    Needed ingredients beyond Hughes:
      - extend LWW/Hughes amplifier + tensor/block method from fixed forms
        and fixed modulus to linear forms with modulus k growing up to N^{theta'};
      - retain uniformity in the residue a (or average over characters /
        moduli directly, which is stronger than pointwise fixed-modulus);
      - achieve arbitrary log saving in the summed k (not just fixed L^{-1/2}).

(B) **Goldbach-side diagonal twisted EH_mu**:
    as in (A), plus the shift h=N is growing and the residue is pinned to
    N mod k (so N-n=km and mu(N-n)=mu(k)mu(m) on coprime support).
    Harder because the LLWW/OpenAI threshold caps shifts at sub-polynomial
    sizes (OPENAI_THRESHOLD.md); a genuinely new growing-shift method is
    needed.

(C) **EH_Lambda / AC2**:
    still open; current GRH bounds cover only T >= x/phi(q), Q<=x^{1/2+eps/4}
    (KLM_AVERAGED.md sec. 6).  A shorter-T pair-correlation estimate or an
    averaged modulus theorem beyond GRH is needed.

## What to attack first

Start with (A): fixed-shift twisted EH_mu^h in growing modulus.  It isolates
the growing-modulus averaging without the growing-shift obstruction and
already yields twin primes combined with EH_Lambda.  Any method that
solves (A) cleanly is a template for (B).

Concrete first sub-target:
  Prove for fixed h != 0 and some theta' > 1/2, for every A,
    sum_{k<=N^{theta'}} max_{a mod k} |
      sum_{n<=N, n==a(k)} Lambda(n) mu(n+h)
      - (1/phi(k)) sum_{n<=N} Lambda(n) mu(n+h) | << N (log N)^{-A}.
Equivalently by character orthogonality, control uniformly over growing
moduli k and characters chi mod k the twisted correlation
  sum_{n<=N} Lambda(n) mu(n+h) chi(n)
with enough uniformity/saving after summing over k to absorb N^{theta'}.

Status: open; no proof yet.  This note replaces the earlier FF-focused
priority while keeping all FF records intact.
