#!/usr/bin/env python3
"""Scaling probe of signed T3W(N,K=N^theta) for theta=0.4 and 0.48.

Reuses same finite setup as t3w_signed_truncation_probe:
N in {1000,2000,4000,6000}, h=2,U=V=5,Z=3, bands P1={5,7},P2={11,13,17},
rho=0.5. Reports signed/N, abs/N, Signed/Abs.
Finite diagnostic only.
"""
from math import log
from numeric_utils import sieve_mu_lam_spf



def build_arrays(N, h):
    U = V = 5
    Z = 3
    P1 = [5, 7]
    P2 = [11, 13, 17]
    V1 = sum(1.0 / p for p in P1)
    V2 = sum(1.0 / p for p in P2)
    rho = 0.5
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
    return mu, A, W


def t3w(N, h, K, mu, A, W):
    s = 0.0
    ab = 0.0
    for k in range(1, K + 1):
        maxm = (N + h) // k
        for m in range(1, maxm + 1):
            n = k * m - h
            if n < 2 or n > N or mu[m] == 0 or A[n] == 0.0 or W[n] == 0.0:
                continue
            t = mu[m] * log(m) * A[n] * W[n]
            s += t
            ab += abs(t)
    return s, ab


def main():
    h = 2
    print("theta=0.4:")
    print("N      K    signed/N    abs/N       Signed/Abs")
    for N in (1000, 2000, 4000, 6000, 8000):
        mu, A, W = build_arrays(N, h)
        K = max(1, int(N ** 0.4))
        s, a = t3w(N, h, K, mu, A, W)
        print(f"{N:5d} {K:4d} {s/N:10.4f} {a/N:10.4f} {s/a if a else 0:12.4f}")
    print("theta=0.48:")
    print("N      K    signed/N    abs/N       Signed/Abs")
    for N in (1000, 2000, 4000, 6000, 8000):
        mu, A, W = build_arrays(N, h)
        K = max(1, int(N ** 0.48))
        s, a = t3w(N, h, K, mu, A, W)
        print(f"{N:5d} {K:4d} {s/N:10.4f} {a/N:10.4f} {s/a if a else 0:12.4f}")


if __name__ == "__main__":
    main()
