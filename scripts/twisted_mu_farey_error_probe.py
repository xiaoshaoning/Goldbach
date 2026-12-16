#!/usr/bin/env python3
"""Exact diagonal vs Farey-averaged twisted-mu second moment.

Computes D(Q) = (sum_{n<=Y} mu(n)^2)(sum_{q=2..Q} phi(q)) and
A(Q)-D(Q) for Y=10000,20000,40000 at Q ~ Y^0.4 and Y^0.48.
Finite diagnostic for the BDHT/Farey off-diagonal error target.
"""
from math import gcd
import numpy as np
from numeric_utils import sieve_mu


def phi_table(n):
    phi = list(range(n + 1))
    for p in range(2, n + 1):
        if phi[p] == p:
            for k in range(p, n + 1, p):
                phi[k] -= phi[k] // p
    return phi


def farey_A(Y, Qmax):
    mu = sieve_mu(Y)
    nz = [(n, mu[n]) for n in range(1, Y + 1) if mu[n] != 0]
    vals = {}
    for q in range(2, Qmax + 1):
        c = np.zeros(q, dtype=complex)
        for n, mn in nz:
            c[n % q] += mn
        F = np.fft.fft(c)
        tot = 0.0
        for a in range(1, q + 1):
            if gcd(a, q) == 1:
                tot += float(abs(F[a % q]) ** 2)
        vals[q] = tot
    return vals, len(nz)


def main():
    for Y in [10000, 20000, 40000]:
        Q1 = int(Y ** 0.40)
        Q2 = int(Y ** 0.48)
        Qmax = Q2
        vals, nz = farey_A(Y, Qmax)
        phi = phi_table(Qmax)
        S_mu2 = nz  # number of nonzero mu = sum mu^2 for squarefree
        cumA = 0.0
        cumD = 0.0
        targets = {Q1, Q2}
        print(f"\n=== Y={Y}, Qmax={Qmax}, #squarefree={nz} ===")
        print("Q     A            D            Err          Err/(Q^2 Y)  Err/D")
        for q in range(2, Qmax + 1):
            cumA += vals[q]
            cumD += phi[q] * S_mu2
            if q in targets:
                err = cumA - cumD
                print(f"{q:4d} {cumA:12.4e} {cumD:12.4e} {err:12.4e} "
                      f"{err/(q*q*Y):12.4f} {err/cumD:10.4f}")


if __name__ == "__main__":
    main()
