#!/usr/bin/env python3
"""Symbolic critical-value degree for the D=2 slice projection.

Fix generic values of c_2,...,c_{d-1}; let Disc(c0,c1) be the discriminant
as a polynomial in the low coefficients.  Projection to c1 has critical
locus Disc=0, dDisc/dc0=0.  Eliminating c0 gives a univariate polynomial
in c1 whose roots are the bad (tangency/singular) values.  For d=3,4,5
the resultant degree is d*(d-2): 3, 8, 15.

This is a finite symbolic diagnostic supporting the stratification picture:
the number of critical values is polynomial, while the critical points
are of higher-multiplicity root-collision types indexed by partitions.
"""
import sympy as sp


def main():
    z = sp.symbols('z')
    c0, c1 = sp.symbols('c0 c1')
    print("d   deg_c1(Disc)   deg_c1(resultant)")
    for d in range(3, 6):
        cs = sp.symbols('c0:' + str(d))
        f = z**d + sum(cs[i] * z**i for i in range(d))
        disc = sp.discriminant(f, z)
        subs = {cs[i]: (i + 2) for i in range(2, d)}
        D2 = sp.expand(disc.subs(subs))
        d0 = sp.diff(D2, cs[0])
        res = sp.resultant(D2, d0, cs[0])
        deg_disc = sp.Poly(D2, cs[1]).degree()
        deg_res = sp.Poly(res, cs[1]).degree()
        print(f"{d}   {deg_disc:12d}   {deg_res:16d}")
        assert deg_res == d * (d - 2)
    print("ALL D=2 CRITICAL-VALUE DEGREE CHECKS PASSED")


if __name__ == "__main__":
    main()
