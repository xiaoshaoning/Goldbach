#!/usr/bin/env python3
"""Numerical signed-permutation monodromy on the node subspace, d=5.

For d=5, D=3, the three nodes of the plane discriminant curve at fixed
t=c2 are parameterized by roots u of the cubic
    P_t(u) = 5 u^3 + 6 u^2 + 4 u + 2 - t = 0
(with u=r+s, v=rs, and c0,c1 parameterization recovered from u,v).
Its branch values are the two (3,2) exceptional values; the two (4)
values are unbranched for u but make one node discriminant Delta=(r-s)^2
vanish (sign flip of one node basis vector).

Using numerical continuation of the cubic roots along loops around the
four exceptional t-values, compute the signed permutation matrices on
the 3-dimensional node subspace in a common base labeling.  The four
monodromies generate a signed permutation group with rank 3, hence
node-subspace invariants dimension 0.

Each monodromy also has determinant -1: the two (3,2) maps are
transpositions, and the two (4) maps flip one sign.  If the extra
d-odd line carries the determinant character, its monodromy is -1 too,
giving total p_3 horizontal invariants 0.  (Extra-line character is a
hypothesis, not proven here.)
"""
import math
import numpy as np


T4 = [26 / 25 + 32j / 25, 26 / 25 - 32j / 25]
T32 = [26 / 25 + 32j * math.sqrt(6) / 225,
       26 / 25 - 32j * math.sqrt(6) / 225]


def roots_at(t):
    return np.roots([5, 6, 4, 2 - t])


def disc_at(t, u):
    v = (5 * u**3 + 4 * u**2 + 6 * u + 2 * t) / (10 * u + 4)
    return u * u - 4 * v


def track_segment(cur, t_start, t_end, M):
    n = len(cur)
    wind = [0.0] * n
    prevd = [disc_at(t_start, u) for u in cur]
    for k in range(1, M + 1):
        t = t_start + (t_end - t_start) * k / M
        rs = roots_at(t)
        used = set()
        new = [None] * n
        for i, u in enumerate(cur):
            best = None
            bd = 1e9
            for j, v in enumerate(rs):
                if j in used:
                    continue
                d = abs(u - v)
                if d < bd:
                    bd = d
                    best = j
            used.add(best)
            new[i] = rs[best]
        cur = new
        for i, u in enumerate(cur):
            d = disc_at(t, u)
            prev = prevd[i]
            if abs(prev) > 1e-12 and abs(d) > 1e-12:
                wind[i] += np.angle(d / prev) / (2 * np.pi)
            prevd[i] = d
    return cur, wind


def loop_aut(t0, radius=0.04, N=800, base=-1.0):
    start_roots = roots_at(base)
    cur, w1 = track_segment(start_roots.copy(), base, t0 + radius, 200)
    wind_loop = [0.0] * len(cur)
    prevd = [disc_at(t0 + radius, u) for u in cur]
    for k in range(1, N + 1):
        t = t0 + radius * np.exp(2j * math.pi * k / N)
        rs = roots_at(t)
        used = set()
        new = [None] * len(cur)
        for i, u in enumerate(cur):
            best = None
            bd = 1e9
            for j, v in enumerate(rs):
                if j in used:
                    continue
                d = abs(u - v)
                if d < bd:
                    bd = d
                    best = j
            used.add(best)
            new[i] = rs[best]
        cur = new
        for i, u in enumerate(cur):
            d = disc_at(t, u)
            prev = prevd[i]
            if abs(prev) > 1e-12 and abs(d) > 1e-12:
                wind_loop[i] += np.angle(d / prev) / (2 * np.pi)
            prevd[i] = d
    cur, wback = track_segment(cur, t0 + radius, base, 200)
    perm = [int(np.argmin([abs(u - s) for s in start_roots])) for u in cur]
    totalwind = [w1[i] + wind_loop[i] + wback[i] for i in range(len(cur))]
    signs = [(-1 if round(x) % 2 else 1) for x in totalwind]
    return perm, signs


def main():
    labels = ["(3,2)+", "(3,2)-", "(4)+", "(4)-"]
    centers = [T32[0], T32[1], T4[0], T4[1]]
    mats = []
    print("loop       perm        signs      det")
    for name, t0 in zip(labels, centers):
        perm, signs = loop_aut(t0)
        M = np.zeros((3, 3))
        for i in range(3):
            M[perm[i], i] = signs[i]
        det = round(np.linalg.det(M))
        print(f"{name:8s}  {perm!s:12s}  {signs!s:12s}  {det:3d}")
        assert det == -1
        mats.append(M)
    A = np.vstack([M - np.eye(3) for M in mats])
    rank = int(np.linalg.matrix_rank(A, tol=1e-7))
    inv = 3 - rank
    print(f"node-subspace invariant dimension = {inv}")
    assert rank == 3 and inv == 0
    print("all four monodromies have det -1; determinant character is nontrivial")
    print("P3 D=5 NODE MONODROMY PROBE PASSED")


if __name__ == "__main__":
    main()
