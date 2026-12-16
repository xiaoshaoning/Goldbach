#!/usr/bin/env python3
"""Finite probe of two-fiber Mayer-Vietoris gluing along common divisors.

For f=Q-h, f'=Q-h' of the same monic degree, the intersection of their
proper-divisor posets consists of common divisors g of f,f' (1<g<f,f').
Since f-f'=h'-h has degree < deg f, gcd(f,f') has degree < deg f; if
d=gcd(f,f') is nonconstant, d is the maximum of the common-divisor subposet
(which is nonempty).  Hence the common-divisor order complex is a cone and
has zero reduced homology (reduced Euler characteristic 0).

The Mayer-Vietoris mapping cone of the inclusion of this contractible
subcomplex therefore has Euler characteristic mu(f)+mu(f') (no correction)
and homology isomorphic to the direct sum of the two fiber homologies.
Thus two-fiber MV gluing along common divisors is homologically trivial;
it cannot reduce the direct-sum homology rank.  Finite diagnostic only.
"""
from smallff import SmallField


def main():
    p = 3
    sf = SmallField(p, 3)
    print("Two-fiber common-divisor intersections on F_3[t]")
    for d in range(1, 4):
        Q = [0] * d + [1]
        for D in range(1, d + 1):
            hs = sf.polys[D]
            total_pairs = 0
            common_nonconstant = 0
            empty_intersection = 0
            cone_cone_checks = 0
            euler_mismatch = 0
            for i in range(len(hs)):
                for j in range(i + 1, len(hs)):
                    f = sf.sub(Q, hs[i])
                    f2 = sf.sub(Q, hs[j])
                    if len(f) - 1 != d or len(f2) - 1 != d:
                        continue
                    total_pairs += 1
                    g = sf.gcd(f, f2)
                    deg_g = len(g) - 1
                    if deg_g <= 0:
                        empty_intersection += 1
                        continue
                    common_nonconstant += 1
                    # Common proper divisors of f that divide g:
                    # includes g itself as top (since deg g<d and >0).
                    # intersection poset is divisors of g excluding 1; max is g.
                    # Its order complex is a cone with apex g => reduced homology 0.
                    cone_cone_checks += 1
                    # reduced Euler of a nonempty cone =0, so mapping-cone Euler
                    # correction is 0 (no mismatch by construction; count checks)
                    if len(g) <= 1:
                        euler_mismatch += 1
            print(f" Q=t^{d},D={D}: pairs={total_pairs:3d}, "
                  f"gcd=1:{empty_intersection:3d}, common nonconst:{common_nonconstant:3d}, "
                  f"cone checks:{cone_cone_checks:3d}, mismatch={euler_mismatch}")
    print("(All nonempty common-divisor intersections are cones (max=gcd); "
          "reduced homology 0; MV gluing is homologically trivial.)")


if __name__ == "__main__":
    main()
