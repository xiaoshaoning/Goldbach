#!/usr/bin/env python3
"""Verify embedding W(m)=sum_{q|m} c_q into the Type II determinant sum.

Finite check: direct T3*W(m) equals sum over band squarefree q of c_q
times the determinant terms with q|m.  Reports identity mismatches,
number of expanded terms, max combined coefficient k*q.  (W(ell) cannot
work asymptotically because R_Z(ell)=1 forbids band primes dividing ell.)
"""

from math import log
from numeric_utils import sieve_mu_lam_spf



def main() -> None:
    N = 10000
    K = 40
    h = 2
    U = 6
    V = 6
    rho = 0.5
    P1 = [5, 7]
    P2 = [11, 13, 17, 19]
    V1 = sum(1.0 / p for p in P1)
    V2 = sum(1.0 / p for p in P2)
    mu, lam, spf = sieve_mu_lam_spf(N + h)
    cV = [0.0] * (N + 1)
    for d in range(V + 1, N + 1):
        if lam[d]:
            for mlt in range(d, N + 1, d):
                cV[mlt] += lam[d]

    # build c_q for squarefree band divisors with nonempty count in both bands
    entries = []

    def rec(idx, q, coeff, counts):
        if idx == 2:
            if all(c >= 1 for c in counts):
                entries.append((q, coeff))
            return
        primes = P1 if idx == 0 else P2
        Vi = V1 if idx == 0 else V2
        L = len(primes)
        for mask in range(1 << L):
            qq = q
            cnt = 0
            for j, p in enumerate(primes):
                if mask & (1 << j):
                    qq *= p
                    cnt += 1
            if cnt >= 1:
                newc = coeff * cnt * ((rho - 1) ** (cnt - 1)) / Vi
                rec(idx + 1, qq, newc, counts + [cnt])

    rec(0, 1, 1.0, [])
    def W(n):
        val = 0.0
        for q, c in entries:
            if n % q == 0:
                val += c
        return val

    def divisors(n):
        ds = [1]
        m = n
        while m > 1:
            p = spf[m]
            e = 0
            while m % p == 0:
                m //= p
                e += 1
            new = []
            pe = 1
            for _ in range(e + 1):
                for d in ds:
                    new.append(d * pe)
                pe *= p
            ds = new
        return ds

    direct = 0.0
    expanded = 0.0
    direct_terms = 0
    expanded_terms = 0
    maxD = 0
    term_sum = 0.0
    for k in range(1, K + 1):
        maxm = (N + h) // k
        for m in range(1, maxm + 1):
            n = k * m - h
            if n <= 2 or mu[m] == 0:
                continue
            base = mu[m] * log(m)
            for d in divisors(n):
                if d <= U:
                    continue
                ell = n // d
                if ell <= V:
                    continue
                md = mu[d]
                cv = cV[ell]
                if md == 0 or cv == 0:
                    continue
                t = md * cv * base
                term_sum += t
                direct_terms += 1
                direct += t * W(m)
                # expanded over q|ell in band divisor list
                for q, cq in entries:
                    if m % q == 0:
                        expanded += t * cq
                        expanded_terms += 1
                        maxD = max(maxD, k * q)
    print(f"N={N},K={K},h={h},U=V={U},band_divisors={len(entries)}")
    print(f"base T3={term_sum:.6f}, direct_terms={direct_terms}")
    print(f"direct T3*W(m)={direct:.6f}")
    print(f"expanded sum={expanded:.6f}, mismatch={abs(direct-expanded):.3e}")
    print(f"expanded_terms={expanded_terms}, max combined coefficient k*q={maxD}")
    print("(finite identity check only)")


if __name__ == "__main__":
    main()
