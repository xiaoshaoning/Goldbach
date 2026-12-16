#!/usr/bin/env python3
"""Symbolic discriminant-degree check for low-dimensional fixed slices.

For monic f(t)=t^d+c_{d-1}t^{d-1}+...+c_0:
- degree of Disc(f) in c0 is d-1 (D=1 slice);
- total degree in (c0,c1) is <= 2d-2 (D=2 slice);
- total degree in all coefficients is 2d-2.
These degree bounds feed the D=1/Betti and D=2 plane-curve linear-system
bounds.  Symbolic diagnostic over Q for d<=5.
"""
import sympy as sp


def main():
    t = sp.symbols('t')
    print("d   deg_c0   deg_(c0,c1)   total_degree")
    for d in range(2, 6):
        cs = sp.symbols('c0:' + str(d))
        f = t**d + sum(cs[i] * t**i for i in range(d))
        disc = sp.discriminant(f, t)
        deg_c0 = sp.Poly(disc, cs[0]).degree()
        p01 = sp.Poly(disc, cs[0], cs[1])
        deg01 = p01.total_degree()
        pall = sp.Poly(disc, *cs)
        total = pall.total_degree()
        print(f"{d}   {deg_c0:7d}   {deg01:11d}   {total:12d}")
        assert deg_c0 == d - 1
        assert deg01 <= 2 * d - 2
        assert total == 2 * d - 2
    print("ALL DISCRIMINANT DEGREE CHECKS PASSED")


if __name__ == "__main__":
    main()
