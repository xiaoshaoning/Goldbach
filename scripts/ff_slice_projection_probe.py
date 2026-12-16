#!/usr/bin/env python3
"""Symbolic degree checks for coordinate-slice projections.

For monic f(t)=t^d+c_{d-1}t^{d-1}+...+c_0:
- deg_{c_0} Disc(f) = d-1;
- deg_{c_i} Disc(f) = d for i>=1 (up to d=5).
The projections used for the relative vanishing-cycle induction fix all
coefficients except one (or a block); these degree bounds control the
number of critical values of the top free coefficient.
"""
import sympy as sp


def main():
    t = sp.symbols('t')
    print("d   deg_c0   deg_ci (i>=1)")
    for d in range(2, 6):
        cs = sp.symbols('c0:' + str(d))
        f = t**d + sum(cs[i] * t**i for i in range(d))
        disc = sp.discriminant(f, t)
        degs = [sp.Poly(disc, cs[i]).degree() for i in range(d)]
        print(f"{d}   {degs[0]:7d}   {degs[1:]}")
        assert degs[0] == d - 1
        assert all(x == d for x in degs[1:])
    print("ALL SLICE PROJECTION DEGREE CHECKS PASSED")


if __name__ == "__main__":
    main()
