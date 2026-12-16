#!/usr/bin/env python3
"""Finite probe: scaling of QY-like sum sum_m |G(m)|^2 with k cutoff K.

Bands above Z=3, W expanded into band divisors a (same as wn probe).
G(m)=sum_{k<=K} sum_{d*ell=km-h, d>U,ell>V, rough} mu(d)cV(ell) c_a
for a|dell (i.e. W(dell)), summed over a coefficients.  Report S2/N vs K.
"""
from numeric_utils import sieve_mu_lam_spf



def main():
    N = 4000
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
        for mask in range(1 << len(primes)):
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
        # note: no need deterministic order
            ds = new
        return ds

    def W(n):
        return sum(c for a, c in entries if n % a == 0)

    print("K    S2/N      Diag/N    Off/N     Off/(N*K)   Off/Diag")
    for K in (5, 10, 20, 40):
        G = [0.0] * (N + h + 1)
        diag = 0.0
        for k in range(1, K + 1):
            maxm = (N + h) // k
            for m in range(1, maxm + 1):
                n = k * m - h
                if n <= 2 or not rough(n):
                    continue
                wn = W(n)
                if wn == 0.0:
                    continue
                val = 0.0
                for d in divisors(n):
                    if d <= U or not rough(d):
                        continue
                    ell = n // d
                    if ell <= V or not rough(ell):
                        continue
                    md = mu[d]
                    if md != 0:
                        val += md * cV[ell]
                if val != 0.0:
                    contrib = val * wn
                    G[m] += contrib
                    diag += contrib * contrib
        S2 = sum(x * x for x in G)
        off = S2 - diag
        ratio = off / diag if diag else 0.0
        print(f"{K:3d}  {S2/N:8.4f}  {diag/N:8.4f}  {off/N:8.4f}  "
              f"{off/(N*K):10.6f}  {ratio:9.5f}")


if __name__ == "__main__":
    main()
