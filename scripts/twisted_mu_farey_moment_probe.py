#!/usr/bin/env python3
"""Finite Farey-averaged second moment of twisted Mobius sums.

For Y=20000, computes for all q<=Q and reduced fractions a/q (a>=1):
  A(Q) = sum_{q<=Q} sum_{(a,q)=1} |S_mu(a/q;Y)|^2.
Reports A(Q)/(Q^2 Y) and weighted variants as Q grows.
Finite diagnostic for averaged minor-arc/large-sieve behavior.
"""
from math import sqrt, gcd
import numpy as np
from numeric_utils import sieve_mu


def main():
    Y = 20000
    mu = sieve_mu(Y)
    nz = [(n, mu[n]) for n in range(1, Y + 1) if mu[n] != 0]
    qmax = 400
    vals_q = {}
    for q in range(2, qmax + 1):
        c = np.zeros(q, dtype=complex)
        for n, mn in nz:
            c[n % q] += mn
        F = np.fft.fft(c)
        tot = 0.0
        for a in range(1, q + 1):
            if gcd(a, q) == 1:
                tot += float(abs(F[a % q]) ** 2)
        vals_q[q] = tot
    print(f"Y={Y}, nonzero mu={len(nz)}, sqrt(Y)={sqrt(Y):.2f}")
    print("Q    A(Q)          A/(Q^2 Y)   weighted/(Q Y)   #fractions")
    cum = 0.0
    numfrac = 0
    targets = {50, 100, 200, 400}
    for q in range(2, qmax + 1):
        cum += vals_q[q]
        numfrac += sum(1 for a in range(1, q + 1) if gcd(a, q) == 1)
        if q in targets:
            Q = q
            print(f"{Q:4d} {cum:12.4e}  {cum/(Q*Q*Y):11.4f} "
                  f"{cum/(Q*Y):14.4f}   {numfrac:8d}")
    print("FAREY TWISTED MU MOMENT PROBE COMPLETED")


if __name__ == "__main__":
    main()
