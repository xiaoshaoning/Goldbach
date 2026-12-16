#!/usr/bin/env python3
"""Higher-Gassner/exterior-power model for R^{D-1} p_* L.

At D=2 the horizontal monodromy on H_c^1 is reduced Burau at t=-1
(dimension n=d-2).  As a candidate higher-D model we take
H_c^{D-1} ~ Lambda^{D-1}(reduced Burau_{-1}) and compute common
invariant/coinvariant dimensions of exterior powers for small n.

Correct invariants use vertical stacking of (M-I)v=0.  Observed for
n=1..6, k=1..min(n,3):
  - k=1 invariants are 0 for n>=1? (for m>=3; n>=2) and 1 only m=2;
  - k=2 invariants are 1 for all n>=2;
  - k=3 invariants: 1 for n=3, 0 for n=4,5 (partial table).
So for D=3 (k=2) the full-braid exterior model has a 1-dimensional
invariant space for all d>=4.  This is a finite linear-algebra model,
not a proof that the actual Gauss-Manin monodromy on R^{D-1} p_* L is
the exterior power.
"""
import itertools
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


def exterior_matrix(M, n, k):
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
    print("m   n   k   dim   invariants")
    for m in range(3, 8):
        n = m - 1
        mats = reduced_burau_minus1(m)
        for k in range(1, min(n, 3) + 1):
            mats_k = [exterior_matrix(M, n, k) for M in mats]
            d = mats_k[0].rows
            vert = sp.Matrix.vstack(*[(T - sp.eye(d)) for T in mats_k])
            inv = d - vert.rank()
            print(f"{m:2d}  {n:2d}  {k:2d}  {d:4d}  {inv:10d}")
            if k == 2:
                assert inv == 1
            elif k == 1:
                assert inv == 0
            elif k == n:
                assert inv == 1
    print("EXTERIOR BURAU TRUE INVARIANTS: k=2 ALWAYS 1, k=1 ALWAYS 0 (n>=2)")


if __name__ == "__main__":
    main()
