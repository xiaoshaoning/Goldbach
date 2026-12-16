#!/usr/bin/env python3
"""Finite probe of LWW auxiliary weight W recovery on the Type II term.

Collects terms of the small determinant sum
    T3 = sum_{k<=K,m} sum_{d*ell=km-h, d>U, ell>V}
             mu(d)c_V(ell)mu(m)log m
for N=20000, K=50, h=2, U=V=7, then evaluates W(rho) on variables m/ell
for several rho and reports recovery fractions. Finite diagnostic only.
"""

from math import log
from numeric_utils import sieve_mu_lam_spf



def main() -> None:
    N = 20000
    K = 50
    h = 2
    U = 7
    V = 7
    mu, lam, spf = sieve_mu_lam_spf(N + h)
    cV = [0.0] * (N + 1)
    for d in range(V + 1, N + 1):
        if lam[d]:
            for mlt in range(d, N + 1, d):
                cV[mlt] += lam[d]

    P1 = [5, 7]
    P2 = [11, 13, 17, 19, 23, 29, 31]
    V1 = sum(1.0 / p for p in P1)
    V2 = sum(1.0 / p for p in P2)

    def omega(n, P):
        return sum(1 for p in P if n % p == 0)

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

    terms = []
    m_values = set()
    ell_values = set()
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
                if md == 0:
                    continue
                cv = cV[ell]
                if cv == 0:
                    continue
                t = md * cv * base
                terms.append((m, ell, t))
                m_values.add(m)
                ell_values.add(ell)

    def Wfunc(n, rho):
        val = 1.0
        for P, Vi in ((P1, V1), (P2, V2)):
            w = omega(n, P)
            if w == 0:
                return 0.0
            val *= (rho ** (w - 1)) * w / Vi
        return val

    total = sum(t for _, _, t in terms)
    print(f"N={N}, K={K}, h={h}, U=V={U}, terms={len(terms)}, T3={total:.4f}")
    print("rho    meanW(m)   T3Wm/T3   err/T3     T3Well/T3")
    for rho in (0.1, 0.2, 0.3, 0.5, 0.7, 0.9):
        wm_cache = {m: Wfunc(m, rho) for m in m_values}
        wl_cache = {l: Wfunc(l, rho) for l in ell_values}
        mean_w = sum(wm_cache.values()) / max(1, len(wm_cache))
        twm = sum(t * wm_cache[m] for m, _, t in terms)
        twl = sum(t * wl_cache[ell] for _, ell, t in terms)
        print(f"{rho:4.1f}  {mean_w:9.4f}  {twm/total:9.4f}  "
              f"{(total-twm)/total:9.4f}  {twl/total:9.4f}")
    print("(finite diagnostic only; no asymptotic conclusion)")


if __name__ == "__main__":
    main()
