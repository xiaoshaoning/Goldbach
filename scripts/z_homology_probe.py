#!/usr/bin/env python3
"""Finite check: integer Mobius = reduced Euler char of divisor order complex.

Parallel to homology_incidence_probe.py over F_q[t].  For each n>=1 let
P_n = {d : 1 < d < n, d | n}.  Its order complex has chains
d_1 | d_2 | ... | d_k.  Classical Mobius theory gives
    mu(n) = reduced Euler characteristic Delta(P_n).
We also record the alternating chain sum over nonempty chains.
"""



def mobius(n: int) -> int:
    if n == 1:
        return 1
    m = n
    sign = 1
    p = 2
    while p * p <= m:
        if m % p == 0:
            m //= p
            if m % p == 0:
                return 0
            sign = -sign
            while m % p == 0:
                m //= p
        p += 1
    if m > 1:
        sign = -sign
    return sign


def divisors_proper(n: int) -> list[int]:
    return [d for d in range(2, n) if n % d == 0]


def order_complex_chain_counts(n: int) -> tuple[list[int], int, int]:
    """Return chain counts by length and reduced Euler characteristic."""
    divs = divisors_proper(n)
    # adjacency: a < b iff b % a == 0
    chains_by_len = [0] * (len(divs) + 2)  # index 0 = empty chain
    chains_by_len[0] = 1

    def extend(chain: list[int], start_idx: int) -> None:
        # current chain length is len(chain); counted when nonempty
        if chain:
            chains_by_len[len(chain)] += 1
        last = chain[-1] if chain else 1
        for i in range(start_idx, len(divs)):
            d = divs[i]
            if d > last and d % last == 0:
                chain.append(d)
                extend(chain, i + 1)
                chain.pop()

    extend([], 0)
    # reduced Euler char = sum_chains (-1)^{len-1}; empty contributes -1
    chi = 0
    for length, cnt in enumerate(chains_by_len):
        if cnt:
            chi += cnt * ((-1) ** (length - 1))
    return chains_by_len, chi, sum(chains_by_len)


def main() -> None:
    max_n = 500
    mismatches = 0
    total = 0
    max_chain_count = 0
    examples = []
    for n in range(2, max_n + 1):
        _, chi, chains = order_complex_chain_counts(n)
        mu = mobius(n)
        total += 1
        max_chain_count = max(max_chain_count, chains)
        if chi != mu:
            mismatches += 1
            examples.append((n, mu, chi))
    print(f"checked n=2..{max_n}: {total} integers (n=1 is the unit special case), mismatches={mismatches}")
    print(f"max total chains in one order complex: {max_chain_count}")
    if examples:
        print("first mismatches:", examples[:10])
    # a few informative values
    for n in [2, 6, 12, 30, 60, 210]:
        counts, chi, chains = order_complex_chain_counts(n)
        print(f"n={n}: mu={mobius(n)}, reduced_chi={chi}, chains={chains}, "
              f"chain_counts={counts[:4]}")

    # Prime-suspension sign check: for squarefree n and prime p not dividing n,
    # mu(p n) = -mu(n); if p | n, mu(p n) = 0.
    susp_mismatches = 0
    susp_checks = 0
    for n in range(2, 120):
        if mobius(n) == 0:
            continue
        for p in (2, 3, 5, 7):
            if p * n > 500:
                continue
            susp_checks += 1
            expected = -mobius(n) if n % p else 0
            if mobius(p * n) != expected:
                susp_mismatches += 1
    print(f"prime-suspension checks: {susp_checks}, mismatches={susp_mismatches}")


if __name__ == "__main__":
    main()
