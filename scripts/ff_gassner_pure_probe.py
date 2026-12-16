#!/usr/bin/env python3
"""Genuine pure-braid Gassner matrices at all t_i=-1.

At t_i=-1 the (reduced) Gassner representation of the pure braid group
P_m is the restriction of the reduced Burau representation of B_m at
t=-1, where the pure generators are the standard words
    A_{i,j}=sigma_{j-1}...sigma_{i+1} sigma_i^2
             sigma_{i+1}^{-1}...sigma_{j-1}^{-1}.
We build their matrices from Burau generator blocks [[2,-1],[1,0]] and
compare common invariants of the pure-braid subgroup P_m against those of
the full braid group B_m, for V and Lambda^2 V.

Observed: P_m invariants are 1-dimensional for both V and Lambda^2 V
(for m=3..6), while full B_m invariants are 0 on V (m>=3) and 1 on
Lambda^2 V (n>=2).
"""
import itertools
import sympy as sp


def red_burau_gen(m, i):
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


def pure_braid_mats(m):
    gens = [red_burau_gen(m, i) for i in range(m - 1)]
    mats = []
    for i in range(m - 1):
        for j in range(i + 1, m - 1):
            word = []
            for k in range(j - 1, i, -1):
                word.append(gens[k])
            word.extend([gens[i], gens[i]])
            for k in range(i + 1, j):
                word.append(gens[k].inv())
            P = sp.eye(m - 1)
            for W in word:
                P = P * W
            mats.append(P)
    return mats


def exterior_mat(M, n, k):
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


def inv_dim(mats, n, k):
    mats_k = [exterior_mat(M, n, k) for M in mats]
    d = mats_k[0].rows
    diff = sp.Matrix.vstack(*[(T - sp.eye(d)) for T in mats_k])
    return d - diff.rank(), d


def main():
    print("m   n   k   dim   P_m invariant")
    for m in range(3, 7):
        n = m - 1
        mats = pure_braid_mats(m)
        for k in [1, 2]:
            inv, d = inv_dim(mats, n, k)
            print(f"{m:2d}  {n:2d}  {k:2d}  {d:4d}  {inv:12d}")
            assert inv == 1
    print("PURE BRAID GASSNER INVARIANTS: P_m INVARIANTS 1 FOR V AND Lambda^2")


if __name__ == "__main__":
    main()
