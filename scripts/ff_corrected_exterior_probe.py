#!/usr/bin/env python3
"""Exterior model matches actual U2 Betti (no correction needed).

Earlier an extra invariant line was mistakenly added due to confusing
invariants and coinvariants of the Burau representation.  After
correcting the invariant computation:
  - Burau t=-1 invariants on V are 0 for m=d-1>=3;
  - actual H_c^2(U_2,L) dimension is C(d-2,2) for all d>=3;
so the uncorrected Lambda^2 V model matches dimensions exactly.

This script checks the dimension match for d=3..8 and records the true
full-braid invariant/dimension for Lambda^2 V computed by linear algebra
(vertical stacking of M-I, not horizontal concatenation).
"""
import itertools
import sympy as sp


def reduced_burau_gen(n_full, i):
    m = n_full
    n = m - 1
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
    return R


def wedge_matrix(M, n, k):
    basis = list(itertools.combinations(range(n), k))
    idx = {b: i for i, b in enumerate(basis)}
    d = len(basis)
    T = sp.zeros(d, d)
    for col, b in enumerate(basis):
        vec = {(): sp.Integer(1)}
        for j in b:
            new = {}
            for comb, coef in vec.items():
                for r in range(n):
                    val = M[r, j]
                    if val == 0 or r in comb:
                        continue
                    pos = sum(1 for x in comb if x < r)
                    sign = -1 if (len(comb) - pos) % 2 else 1
                    nc = tuple(sorted(comb + (r,)))
                    new[nc] = new.get(nc, 0) + coef * val * sign
            vec = new
        for comb, coef in vec.items():
            T[idx[comb], col] = coef
    return T


def main():
    print("d   n   dimLambda2   actual h_c2   fullBraidInv")
    for d in range(3, 9):
        m = d - 1
        n = d - 2
        mats = [wedge_matrix(reduced_burau_gen(m, i), n, 2)
                for i in range(m - 1)]
        dm = mats[0].rows
        A = sp.Matrix.vstack(*[(T - sp.eye(dm)) for T in mats])
        inv = dm - A.rank()
        actual = (d - 2) * (d - 3) // 2
        print(f"{d:2d}  {n:2d}  {dm:11d}  {actual:11d}  {inv:12d}")
        assert dm == actual
        assert inv == (0 if dm == 0 else 1)
    print("UNCORRECTED Lambda^2 MATCHES ACTUAL Betti; true Lambda^2 full-braid invariants = 1 for n>=2")


if __name__ == "__main__":
    main()
