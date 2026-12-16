# Single-residue / signed structure of the twisted EH_mu targets

Re-checking the transfer proofs (TRANSFER_H.md, TRANSFER_MV.md) shows that
the Z twisted EH_mu inputs needed for Goldbach and twin primes do not
actually require the max over all residue classes a mod k used in some
earlier formulations.

## Goldbach (Huang-Li/Cantarini diagonal)

The diagonal object is
    T_N(k) = sum_{n<N, n==N (k)} Lambda(n) mu(N-n) - (1/phi(k)) C(N),
with the residue fixed to a=N mod k.  The transfer sums this over k with
absolute values (or the Aoki fixed-endpoint/fixed-residue variant), but there
is no max over a: only the single residue class N mod k occurs.

## Twin (Murty-Vatwani)

In S2 after expanding Lambda(f+h) and substituting d=(f+h)/k, deg k<theta'n:
    sum_{f<n, f+h==0 (k)} Lambda(f) mu(f+h)
has the fixed residue f==-h (mod k).  The coefficient is mu(k) deg(f+h)
(or mu(k) deg k), so the k-sum is actually a **signed** sum over k with
mu(k) weights, not an absolute max over residues.

Earlier formulations of twisted EH_mu^h with max_a over all residues were
overstrong; the residue is determined by the shift (-h for twin, N for
Goldbach diagonal).

## Consequences

1. The max_a obstacle disappears for both target transfers.  In particular
   the AP substitution n=a+km for fixed k,a applies without needing uniform
   control over all residues a mod k (only a=N or a=-h as a function of k).
2. For twin, the k-sum carries mu(k) deg k; this opens the possibility of
   signed divisor-switching/Lee-type identities (and Aoki/Lee E4) rather than
   absolute termwise bounds.  The signed sum over k might be rearranged to
   a fixed-shift correlation or complementary-divisor sum, potentially
   avoiding the absolute growing-modulus obstruction.
3. Obstacles still present: uniformity in growing k (Hughes period/threshold
   wall; factor k from interval rescaling/congruence expansion) and arbitrary
   log power saving.  But the target is strictly weaker than the max_a
   version used in earlier estimates.

## Next target (weakened)

Goldbach:
    sum_{k<=N^{theta'}} | sum_{n<N, n==N (k)} Lambda(n) mu(N-n)
                        - (1/phi(k)) C(N) | << N/log^A N.
Twin:
    signed sum over k<=N^{theta'} of mu(k) deg k *
       [ sum_{f<n, f==-h (k)} Lambda(f) mu(f+h)
         - (1/phi(k)) sum_n Lambda(n) mu(n+h) ] << N/log^A N
(with the second term from weight deg(f+h) handled similarly).
