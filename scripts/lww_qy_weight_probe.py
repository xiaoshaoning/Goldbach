#!/usr/bin/env python3
"""Finite probe of weighted Cauchy over cofactor r with H(a,r).

For bands above Z=3, expand W(N)=sum_{a|N} c_a, N=km-h=a r.
Build H_a(r)=sum_{d*ell=N, d>U,ell>V} mu(d)c_V(ell) and
F_a(r)=sum_{km=N+h, k<=K} mu(m)log m, then check
  |sum_r H_a(r)F_a(r)|^2 <= (sum_r H_a(r)^2)(sum_r F_a(r)^2)
and report norms/ratios for small N.
"""
from math import log
from numeric_utils import sieve_mu_lam_spf



def main():
    N = 5000
    K = 30
    h = 2
    U = V = 5
    Z = 3
    rho = 0.5
    P1 = [5, 7]
    P2 = [11, 13, 17]
    V1 = sum(1.0 / p for p in P1)
    V2 = sum(1.0 / p for p in P2)
    mu, lam, spf = sieve_mu_lam_spf(N + h)
    cV = [0.0] * (N + 1)
    for d in range(V + 1, N + 1):
        if lam[d]:
            for mlt in range(d, N + 1, d):
                cV[mlt] += lam[d]

    def rough(n):
        return n == 1 or spf[n] > Z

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

    # For each a, maps r -> H and F
    H = {a: {} for a, _ in entries}
    F = {a: {} for a, _ in entries}
    # collect F for all a divisors of N, N=km-h
    for k in range(1, K + 1):
        maxm = (N + h) // k
        for m in range(1, maxm + 1):
            n = k * m - h
            if n <= 2 or mu[m] == 0:
                continue
            fm = mu[m] * log(m)
            for a, _ in entries:
                if n % a == 0:
                    r = n // a
                    F[a][r] = F[a].get(r, 0.0) + fm
            # H for divisors d with d>U,ell>V, rough
            if not rough(n):
                continue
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
                val = md * cv
                for a, _ in entries:
                    if n % a == 0:
                        r = n // a
                        H[a][r] = H[a].get(r, 0.0) + val
    maxratio = 0.0
    total_terms = 0
    print("a      c_a       #r   sumH2       sumF2       |HF|/sqrt(H2F2)")
    for a, ca in entries:
        keys = set(H[a]) | set(F[a])
        if not keys:
            continue
        h2 = sum(H[a].get(r, 0.0) ** 2 for r in keys)
        f2 = sum(F[a].get(r, 0.0) ** 2 for r in keys)
        hf = sum(H[a].get(r, 0.0) * F[a].get(r, 0.0) for r in keys)
        ratio = abs(hf) / ((h2 * f2) ** 0.5) if h2 > 0 and f2 > 0 else 0.0
        maxratio = max(maxratio, ratio)
        total_terms += len(keys)
        if len(keys) > 0:
            print(f"{a:5d} {ca:8.3f} {len(keys):5d} {h2:10.3f} {f2:10.3f} {ratio:10.6f}")
    print(f"entries={len(entries)}, total (a,r)={total_terms}, max Cauchy ratio={maxratio:.6f} (<=1)")


if __name__ == "__main__":
    main()
