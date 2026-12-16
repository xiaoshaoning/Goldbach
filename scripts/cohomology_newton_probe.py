"""Small tests of cohomological/Betti constant improvements.

For Q=t^d and h in M_D (lower D coefficients free), compute symbolically
Disc(Q-h) as a polynomial in the D free coefficients, its Newton polytope
normalized volume, and compare with:
  - crude degree-Deligne constant (2d-2)^D;
  - D=1 hyperelliptic genus bound (2g+?)*sqrt(q).
Also compare actual finite-field discriminant sums (via Stickelberger) with
the D=1 cohomological bound.
"""
import sys

import numpy as np
import sympy as sp
from scipy.spatial import ConvexHull

sys.path.insert(0, '.')
from smallff import SmallField


def newton_data(d, D):
    t = sp.symbols('t')
    vs = sp.symbols('a0:' + str(D))
    h = t ** D + sum(vs[i] * t ** i for i in range(D))
    disc = sp.expand(sp.discriminant(sp.Poly(t ** d - h, t), t))
    P = sp.Poly(disc, *vs)
    mon = P.monoms()
    if D == 1:
        exps = [m[0] for m in mon]
        nv = max(exps) - min(exps)
    else:
        pts = np.array(mon, dtype=float)
        nv = ConvexHull(pts).volume * sp.factorial(D)
    return len(mon), max(sum(m) for m in mon), float(nv)


def main():
    print("Newton polytope / Betti-constant probe for Disc(Q-h):")
    print(f"{'d':>2} {'D':>2} {'terms':>6} {'deg':>4} {'normvol':>9} "
          f"{'crude(2d-2)^D':>14} {'ratio':>8}")
    for d in (3, 4, 5, 6):
        for D in range(1, min(d - 1, 4) + 1):
            terms, deg, nv = newton_data(d, D)
            crude = (2 * d - 2) ** D
            print(f"{d:2d} {D:2d} {terms:6d} {deg:4d} {nv:9.1f} "
                  f"{crude:14d} {crude / nv if nv else float('inf'):8.2f}")

    print("\nD=1 hyperelliptic comparison (Q=t^d, h=t+a, a in F_p):")
    print(f"{'p':>2} {'d':>2} {'Disc deg':>8} {'genus':>6} {'bound':>9} {'|S|':>5}")
    for p, d in [(3, 4), (3, 5), (3, 6), (5, 4), (5, 5), (7, 4)]:
        field = SmallField(p, d)
        Q = [0] * d + [1]
        S = 0
        for h in field.polys[1]:
            f = field.sub(Q, h)
            S += field.mu[d][field.encode(f)]
        t = sp.symbols('t')
        a = sp.symbols('a')
        disc = sp.Poly(sp.discriminant(sp.Poly(t ** d - t - a, t), t), a)
        ddeg = disc.degree()
        genus = (ddeg - 1) // 2 if ddeg >= 1 else 0
        # cohomology dimension of hyperelliptic curve ~ 2g+2; Weil bound
        bound = (2 * genus + 2) * (p ** 0.5)
        print(f"{p:2d} {d:2d} {ddeg:8d} {genus:6d} {bound:9.2f} {abs(S):5d}")


if __name__ == "__main__":
    main()
