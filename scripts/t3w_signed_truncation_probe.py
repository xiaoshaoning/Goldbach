#!/usr/bin/env python3
"""Direct finite probe of signed T3W(N,K) vs truncation K.

Bands above Z=3, W(N) from band divisors, A(N) rough divisor convolution.
T3W(N,K)=sum_{k<=K,m} mu(m)logm A(km-h)W(km-h) for 2<=km-h<=N.
Reports signed and absolute sums for several K and full K=N+h.
Finite diagnostic only.
"""
from math import log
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
    W = [0.0] * (N + 1)
    for n in range(1, N + 1):
        W[n] = sum(c for a, c in entries if n % a == 0)

    def rough(n):
        return n == 1 or spf[n] > Z

    A = [0.0] * (N + 1)
    for n in range(2, N + 1):
        if not rough(n):
            continue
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
        val = 0.0
        for d in ds:
            if d <= U or not rough(d):
                continue
            ell = n // d
            if ell <= V or not rough(ell):
                continue
            md = mu[d]
            if md != 0:
                val += md * cV[ell]
        A[n] = val

    def compute(K):
        signed = 0.0
        absolute = 0.0
        terms = 0
        for k in range(1, K + 1):
            maxm = (N + h) // k
            for m in range(1, maxm + 1):
                n = k * m - h
                if n < 2 or n > N:
                    continue
                if mu[m] == 0 or A[n] == 0.0 or W[n] == 0.0:
                    continue
                t = mu[m] * log(m) * A[n] * W[n]
                signed += t
                absolute += abs(t)
                terms += 1
        return signed, absolute, terms

    print("N=4000,h=2,U=V=5,Z=3, bands P1={5,7},P2={11,13,17}")
    print("K       T3W_signed     T3W_abs       Signed/Abs   /N     terms")
    for K in (5, 10, 20, 40, 80, 160, 400):
        s, a, t = compute(K)
        print(f"{K:5d} {s:14.4f} {a:14.4f} {s/a if a else 0:11.4f} "
              f"{s/N:8.3f} {t:8d}")
    Kfull = N + h
    s, a, t = compute(Kfull)
    print(f"{Kfull:5d} {s:14.4f} {a:14.4f} {s/a if a else 0:11.4f} "
          f"{s/N:8.3f} {t:8d}  (full k)")


if __name__ == "__main__":
    main()
