#!/usr/bin/env python3
"""Finite probe of twisted Mobius exponential sums S_mu(a/q;Y).

Computes max_a |sum_{n<=Y} mu(n) exp(2pi i a n/q)| and RMS for small
primes q, compares with sqrt(Y), sqrt(qY), and Y/log^A. Finite diagnostic.
"""
import cmath
from math import log, sqrt, pi
from numeric_utils import sieve_mu



def main():
    Y = 5000
    mu = sieve_mu(Y)
    nz = [(n, mu[n]) for n in range(1, Y + 1) if mu[n] != 0]
    primes = [5, 7, 11, 13, 17, 19, 23, 29, 31, 37]
    print(f"Y={Y}, nonzero mu={len(nz)}, sqrt(Y)={sqrt(Y):.2f}, Y/logY={Y/log(Y):.1f}")
    print("q    max|S|    rms|S|    max/sqrtY   max/sqrt(qY)")
    for q in primes:
        vals = []
        for a in range(1, q):
            s = 0j
            for n, mn in nz:
                s += mn * cmath.exp(2j * pi * a * n / q)
            vals.append(abs(s))
        mx = max(vals)
        rms = sqrt(sum(v * v for v in vals) / len(vals))
        print(f"{q:3d} {mx:9.3f} {rms:9.3f} {mx/sqrt(Y):12.3f} {mx/sqrt(q*Y):14.3f}")
    print("(finite diagnostic only; GRH/Gauss-sum triangle gives sqrt(qY);")
    print(" observed typical/max values test square-root/large-sieve behavior)")


if __name__ == "__main__":
    main()
