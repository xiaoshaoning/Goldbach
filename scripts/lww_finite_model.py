#!/usr/bin/env python3
"""Shared finite LWW/Type-II model used by the diagnostic probes.

Builds
    F(n) = sum_{k|n, k<=K} mu(n/k) log(n/k)
    G(n) = A(n) W(n)
for the small rough-divisor bands P1={5,7}, P2={11,13,17}, with
    A(n)=sum_{d*ell=n, d>U, ell>V, rough} mu(d) c_V(ell).
The interface exposes only `build_FG`; band construction and sieve details
stay local to this module.
"""

from math import log
import numpy as np

from numeric_utils import sieve_mu_lam_spf


def build_FG(N, h, K, U=5, V=5, Z=3, rho=0.5):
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

    def W(n):
        return sum(c for a, c in entries if n % a == 0)

    def rough(n):
        return n == 1 or spf[n] > Z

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

    A = [0.0] * (N + 1)
    for n in range(2, N + 1):
        if not rough(n):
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
        A[n] = val
    F = np.zeros(N + 1)
    G = np.zeros(N + 1)
    for n in range(2, N + 1):
        G[n] = A[n] * W(n)
        for k in divisors(n):
            if k <= K and mu[n // k] != 0:
                F[n] += mu[n // k] * log(n // k)
    return F, G
