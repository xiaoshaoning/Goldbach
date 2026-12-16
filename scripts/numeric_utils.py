#!/usr/bin/env python3
"""Shared integer-sieve helpers for the finite diagnostic probes.

`sieve_mu_lam_spf(n)` returns:
- `mu[x]` in {-1, 0, 1} on 0..n (Mobius function),
- `lam[x]` = log p if x is a positive power of a prime p, else 0.0,
- `spf[x]` = smallest prime factor of x (spf[1] = 1).
"""

from math import log


def sieve_mu_lam_spf(n: int):
    spf = list(range(n + 1))
    for i in range(2, int(n ** 0.5) + 1):
        if spf[i] == i:
            for j in range(i * i, n + 1, i):
                if spf[j] == j:
                    spf[j] = i
    mu = [0] * (n + 1)
    lam = [0.0] * (n + 1)
    mu[1] = 1
    for x in range(2, n + 1):
        m = x
        sign = 1
        squarefree = True
        while m > 1:
            p = spf[m]
            e = 0
            while m % p == 0:
                m //= p
                e += 1
            if e > 1:
                squarefree = False
            if e % 2:
                sign = -sign
        if squarefree:
            mu[x] = sign
        m = x
        prime = None
        prime_power = True
        while m > 1:
            p = spf[m]
            if prime is None:
                prime = p
            elif p != prime:
                prime_power = False
                break
            while m % p == 0:
                m //= p
        if prime_power and prime is not None:
            lam[x] = log(prime)
    return mu, lam, spf


def sieve_mu(n: int):
    mu, _, _ = sieve_mu_lam_spf(n)
    return mu
