#!/usr/bin/env python3
"""Horizontal monodromy invariants for D=2 via reduced Burau at t=-1.

For D=2, generic fiber U_1 has H_c^1 dimension m-1 where
m=deg_{c0} Disc = d-1.  The Kummer sign local system has monodromy -1
around each puncture, and braid monodromy of the roots acts by the
reduced Burau representation at t=-1.  Using the standard block
[[1-t,t],[1,0]] at t=-1 -> [[2,-1],[1,0]], quotienting by constants,
compute common invariants/coinvariants of all braid generators.

Correct sign convention: invariants use vertical stacking of (M-I)v=0;
coinvariants use horizontal stacking (span of images).  Observed for
m=2..8: invariants dimension = 1 only for m=2 (d=3), 0 for m>=3;
coinvariants dimension = 1 for even m (d odd), 0 for odd m (d even).
"""
import sympy as sp


def reduced_burau_minus1(m):
    n = m - 1
    mats = []
    for i in range(m - 1):
        M = sp.eye(m)
        M[i, i] = 2
        M[i, i + 1] = -1
        M[i + 1, i] = 1
        M[i + 1, i + 1] = 0
        R = sp.zeros(n, n)
        for j in range(n):
            v = sp.zeros(m, 1)
            v[j] = 1
            w = M * v
            wlast = w[m - 1]
            wq = w - wlast * sp.ones(m, 1)
            for r in range(n):
                R[r, j] = wq[r]
        mats.append(R)
    return mats


def main():
    print("m=d-1   reduced_dim   invariants   coinvariants   d parity")
    for m in range(2, 9):
        mats = reduced_burau_minus1(m)
        n = m - 1
        vert = sp.Matrix.vstack(*[(M - sp.eye(n)) for M in mats])
        horiz = sp.Matrix.hstack(*[(M - sp.eye(n)) for M in mats])
        inv = n - vert.rank()
        coinv = n - horiz.rank()
        print(f"{m:4d}   {n:10d}   {inv:10d}   {coinv:12d}   "
              f"{'odd' if (m + 1) % 2 else 'even'}")
        assert inv == (1 if m == 2 else 0)
        assert coinv == (1 if m % 2 == 0 else 0)
    print("BURAU t=-1 INVARIANTS (m=2 only) / COINVARIANTS (m even) PATTERN VERIFIED")


if __name__ == "__main__":
    main()
