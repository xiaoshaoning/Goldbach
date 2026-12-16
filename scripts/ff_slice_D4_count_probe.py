#!/usr/bin/env python3
"""Check D=4 codimension-4 stratum total for d=6.

For d=6, D=4 fixes high coefficients c5,c4 and leaves (c0,c1,c2,c3)
free.  The codimension-4 root-multiplicity partitions possible in degree 6
are (5,1), (4,2), (3,3).  Eliminating the second root from the leading
coefficient constraints c5,c4 gives a quadratic in r for each type:
  (5,1): 2 labelled solutions;
  (4,2): 2 labelled solutions;
  (3,3): 2 labelled solutions, but r,s have equal multiplicity, so the
         symmetric swap counts the same polynomial twice -> 1.
Total distinct codim-4 points = 2+2+1 = 5 = C(5,4).
"""
import sympy as sp


def main():
    t, r, s, A, B = sp.symbols('t r s A B')

    def coeff(poly, k):
        return sp.Poly(sp.expand(poly), t).coeff_monomial(t**k)

    total = 0
    print("partition   labelled_degree   symmetry   distinct")
    for name, expr, sym in [
        ('(5,1)', (t - r)**5 * (t - s), 1),
        ('(4,2)', (t - r)**4 * (t - s)**2, 1),
        ('(3,3)', (t - r)**3 * (t - s)**3, 2),
    ]:
        c5 = coeff(expr, 5)
        c4 = coeff(expr, 4)
        sol_s = sp.solve(c5 - A, s)[0]
        res = sp.factor(c4.subs(s, sol_s) - B)
        deg = sp.Poly(res, r).degree()
        distinct = deg // sym
        total += distinct
        print(f"{name:10s}  {deg:14d}   {sym:8d}   {distinct:8d}")
        assert deg == 2
        assert deg % sym == 0
    print("total distinct:", total)
    assert total == 5
    print("D=4 (d=6) TOTAL MATCHES C(5,4)=5")


if __name__ == "__main__":
    main()
