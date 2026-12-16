#!/usr/bin/env python3
"""Numerical signed-permutation p_3 monodromy on the d=6 node subspace.

Fix high coefficients c5=1,c4=2,c3=3 and vary t=c2.  Double roots give
the node discriminant polynomial (after eliminating the second symmetric
coordinate):
  Q_t(u) = 60u^6+120u^5+157u^4+76u^3-36u^2 t+78u^2-24u t+44u-4t-3.
For generic t, Q_t has 6 roots u=r+s corresponding to the C(4,2)=6 nodes.
Tracking the roots around:
  - 6 branch values of Q_t (roots of Disc_u Q_t), giving transpositions;
  - 6 candidate cusp/Delta values (resultant with cusp factor), of which
    3 produce a sign flip of one node basis vector (r=s collision),
gives signed permutation matrices in a common base labeling.  The
generated group has rank 6 on the 6-dimensional space, hence node
subspace invariants dimension 0.  The node subspace is the full
H_c^2(U_2,L) (dimension C(d-2,2)=6), so p_3 horizontal invariants
vanish for d=6.

Numerical continuation diagnostic; centers computed at high precision.
"""
import math
import numpy as np
import sympy as sp


def main():
    u, t = sp.symbols('u t')
    Q = (60 * u**6 + 120 * u**5 + 157 * u**4 + 76 * u**3
         - 36 * u**2 * t + 78 * u**2 - 24 * u * t + 44 * u - 4 * t - 3)
    Pbranch = (2015539200 * t**6 - 23118514560 * t**5
               + 120148164027 * t**4 - 350514940220 * t**3
               + 602848619700 * t**2 - 582092682000 * t
               + 258693470000)
    tbranch = [complex(z) for z in sp.nroots(Pbranch, n=30, maxsteps=200)]
    Pc1 = 6400 * t**3 - 42320 * t**2 + 158824 * t - 195453
    Pc2 = (108000000 * t**3 - 506214000 * t**2
           + 713847128 * t + 159910249)
    tcand = []
    for P in (Pc1, Pc2):
        tcand += [complex(z) for z in sp.nroots(P, n=30, maxsteps=200)]
    centers = tbranch + tcand
    mind = min(abs(centers[i] - centers[j])
               for i in range(len(centers)) for j in range(i))
    assert mind > 0.3

    def Qcoeff(tv):
        return [60, 120, 157, 76, -36 * tv + 78, -24 * tv + 44, -4 * tv - 3]

    def q1v_coeffs(uu, tv):
        return [-6, 18 * uu * uu + 10 * uu + 8,
                -6 * uu**4 - 5 * uu**3 - 8 * uu**2 - 9 * uu - 2 * tv]

    def q0res(uu, tv, vv):
        return (5 * uu**5 + 4 * uu**4 - 20 * uu**3 * vv + 6 * uu**3
                - 12 * uu**2 * vv + 6 * uu**2 + 15 * uu * vv**2
                - 12 * uu * vv + uu * tv + 4 * vv**2 - 6 * vv)

    def v_for(uu, tv, prev=None):
        a, b, c = q1v_coeffs(uu, tv)
        roots = np.roots([a, b, c])
        if prev is None:
            vals = [abs(q0res(uu, tv, rv)) for rv in roots]
            return roots[int(np.argmin(vals))]
        return roots[int(np.argmin([abs(rv - prev) for rv in roots]))]

    def track(us, vs, ts, te, M):
        for k in range(1, M + 1):
            tv = ts + (te - ts) * k / M
            rs = np.roots(Qcoeff(tv))
            used = set()
            nxt = [None] * len(us)
            for i, uu in enumerate(us):
                best = None
                bd = 1e9
                for j, vv in enumerate(rs):
                    if j in used:
                        continue
                    d = abs(uu - vv)
                    if d < bd:
                        bd = d
                        best = j
                used.add(best)
                nxt[i] = rs[best]
            us = nxt
            vs = [v_for(us[i], tv, vs[i]) for i in range(len(us))]
        return us, vs

    def loop_aut(center, radius=0.01, N=300, base=-2.0):
        start_u = np.roots(Qcoeff(base))
        start_v = [v_for(start_u[i], base) for i in range(6)]
        us, vs = track(start_u.copy(), start_v.copy(), base,
                       center + radius, 100)
        wind = [0.0] * 6
        prevd = [us[i]**2 - 4 * vs[i] for i in range(6)]
        for k in range(1, N + 1):
            tv0 = center + radius * np.exp(2j * math.pi * (k - 1) / N)
            tv = center + radius * np.exp(2j * math.pi * k / N)
            us, vs = track(us, vs, tv0, tv, 1)
            for i in range(6):
                d = us[i]**2 - 4 * vs[i]
                prev = prevd[i]
                if abs(prev) > 1e-12 and abs(d) > 1e-12:
                    wind[i] += np.angle(d / prev) / (2 * np.pi)
                prevd[i] = d
        us, vs = track(us, vs, center + radius, base, 100)
        perm = [int(np.argmin([abs(uu - ss) for ss in start_u])) for uu in us]
        signs = [(-1 if round(w) % 2 else 1) for w in wind]
        return perm, signs

    mats = []
    trans_count = 0
    flip_count = 0
    for center in centers:
        perm, signs = loop_aut(center)
        M = np.zeros((6, 6))
        for i in range(6):
            M[perm[i], i] = signs[i]
        mats.append(M)
        if perm != list(range(6)):
            trans_count += 1
        if sum(1 for x in signs if x == -1) == 1:
            flip_count += 1

    A = np.vstack([M - np.eye(6) for M in mats])
    rank = int(np.linalg.matrix_rank(A, tol=1e-6))
    inv = 6 - rank
    print(f"branch points={len(tbranch)}, cusp candidates={len(tcand)}")
    print(f"nontrivial permutations={trans_count}, sign-flip loops={flip_count}")
    print(f"rank={rank}, node-subspace invariant dimension={inv}")
    assert trans_count == 6
    assert flip_count == 3
    assert rank == 6 and inv == 0
    print("P3 D=6 NODE MONODROMY PROBE PASSED")


if __name__ == "__main__":
    main()
