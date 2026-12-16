#!/usr/bin/env python3
"""Growing-q twisted Mobius exponential sums via FFT.

For each prime q, builds residue sums c_r=sum_{n<=Y,n==r mod q} mu(n)
and obtains all S(a/q)=sum_r c_r exp(2pi i a r/q) by FFT.  Reports
max/rms over a=1..q-1 relative to sqrt(Y), comparing up to q~1000.
Finite diagnostic only.
"""
from math import sqrt
import numpy as np
from numeric_utils import sieve_mu


def primorial_primes(limit):
    sieve = [True] * (limit + 1)
    sieve[0] = sieve[1] = False
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            for j in range(i * i, limit + 1, i):
                sieve[j] = False
    return [i for i in range(2, limit + 1) if sieve[i]]


def main():
    Y = 20000
    mu = sieve_mu(Y)
    nz = [(n, mu[n]) for n in range(1, Y + 1) if mu[n] != 0]
    qs = [q for q in primorial_primes(1000) if q >= 5]
    print(f"Y={Y}, nonzero mu={len(nz)}, sqrt(Y)={sqrt(Y):.2f}")
    print("q      max|S|   rms|S|   max/sqrtY   max/sqrt(qY)   q")
    max_ratio = 0.0
    max_q = None
    rms_ratio_max = 0.0
    for q in qs:
        c = np.zeros(q, dtype=complex)
        for n, mn in nz:
            c[n % q] += mn
        F = np.fft.fft(c)
        vals = np.abs(F[1:])
        mx = float(np.max(vals))
        rms = float(np.sqrt(np.mean(vals ** 2)))
        r1 = mx / sqrt(Y)
        r2 = mx / sqrt(q * Y)
        rm = rms / sqrt(Y)
        if r1 > max_ratio:
            max_ratio = r1; max_q = q
        rms_ratio_max = max(rms_ratio_max, rm)
        if q in [5, 11, 37, 97, 199, 499, 997]:
            print(f"{q:4d} {mx:9.3f} {rms:9.3f} {r1:11.3f} {r2:13.3f}   {rm:9.3f}")
    print(f"max max|S|/sqrtY = {max_ratio:.3f} at q={max_q}")
    print(f"max rms|S|/sqrtY = {rms_ratio_max:.3f}")
    print("GROWING-Q TWISTED MU PROBE COMPLETED")


if __name__ == "__main__":
    main()
