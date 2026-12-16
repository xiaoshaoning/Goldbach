#!/usr/bin/env python3
"""Finite probe: attach LWW W to N=km-h with bands ABOVE small Z.

Use Z=3 (R_Z excludes primes <=3), band P1={5,7}, P2={11,13,17,19}
(all >Z), rho=0.5. Evaluate Type II denominator terms
    T3 = sum_{k<=K,m} sum_{d*ell=km-h, d>U,ell>V,
                         P^-(d)>Z,P^-(ell)>Z}
             mu(d)c_V(ell) mu(m) log m
and test W(N)=sum_{a|N} c_a embedded into N=km-h.
"""
from math import log
from numeric_utils import sieve_mu_lam_spf



def main():
    N = 10000
    K = 40
    h = 2
    U = 6
    V = 6
    Z = 3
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

    def spf_of(n):
        if n <= 1:
            return n
        return spf[n]

    def rough(n):
        return n == 1 or spf_of(n) > Z

    # band divisor coefficients c_a
    entries = []

    def rec(idx, a, coeff, counts):
        if idx == 2:
            if all(c >= 1 for c in counts):
                entries.append((a, coeff))
            return
        primes = P1 if idx == 0 else P2
        Vi = V1 if idx == 0 else V2
        L = len(primes)
        for mask in range(1 << L):
            aa = a
            cnt = 0
            for j, p in enumerate(primes):
                if mask & (1 << j):
                    aa *= p
                    cnt += 1
            if cnt >= 1:
                newc = coeff * cnt * ((rho - 1) ** (cnt - 1)) / Vi
                rec(idx + 1, aa, newc, counts + [cnt])

    rec(0, 1, 1.0, [])
    def W(n):
        return sum(c for a, c in entries if n % a == 0)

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

    total = 0.0
    totalW = 0.0
    expanded = 0.0
    terms = 0
    wterms = 0
    expanded_terms = 0
    maxa = 0
    for k in range(1, K + 1):
        maxm = (N + h) // k
        for m in range(1, maxm + 1):
            n = k * m - h
            if n <= 2 or mu[m] == 0:
                continue
            base = mu[m] * log(m)
            for d in divisors(n):
                if d <= U or not rough(d):
                    continue
                ell = n // d
                if ell <= V or not rough(ell):
                    continue
                md = mu[d]
                cv = cV[ell]
                if md == 0 or cv == 0:
                    continue
                t = md * cv * base
                total += t
                terms += 1
                wn = W(n)
                if wn != 0:
                    wterms += 1
                totalW += t * wn
                for a, ca in entries:
                    if n % a == 0:
                        expanded += t * ca
                        expanded_terms += 1
                        maxa = max(maxa, a)
    print(f"N={N},K={K},h={h},U=V={U},Z={Z},band_divs={len(entries)}")
    print(f"terms={terms}, W(N)!=0 terms={wterms}, expanded_terms={expanded_terms}, maxa={maxa}")
    print(f"T3={total:.6f}, T3*W(N) direct={totalW:.6f}, expanded={expanded:.6f}, "
          f"mismatch={abs(totalW-expanded):.3e}")
    print(f"ratio W(N)/T3={totalW/total if total else 0:.4f}")


if __name__ == "__main__":
    main()
