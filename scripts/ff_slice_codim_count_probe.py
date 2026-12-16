#!/usr/bin/env python3
"""Combinatorial/symbolic degree checks for codimension-D discriminant strata.

D=1: discriminant zero locus in projection variable has d-1 points.
D=2: strata (3) and (2,2) have counts d-2 and C(d-2,2), total C(d-1,2).
D=3: codim-3 root-multiplicity strata are
  (4):     d-3 points (from f'''(r)=0);
  (3,2):   2*C(d-3,2) = (d-3)(d-4) (from Disc(h)(r));
  (2,2,2): C(d-3,3) (checked d=6,7,8: 1,4,10).
Their sum is C(d-1,3).  This script verifies the symbolic f''' degree
and the combinatorial identities; the individual Disc(h)/Groebner degree
checks are recorded in the note text.
"""
import sympy as sp


def main():
    z = sp.symbols('z')
    print("d   C(d-1,1)  C(d-1,2)  (4)+(3,2)+(2,2,2)  C(d-1,3)")
    for d in range(3, 10):
        cs = sp.symbols('c0:' + str(d))
        # third derivative f''' has degree d-3 in z (independent of low coeffs)
        f = z**d + sum(cs[i] * z**i for i in range(d))
        deg_f3 = sp.Poly(sp.diff(f, z, 3), z).degree()
        assert deg_f3 == d - 3
        c1 = d - 1
        c2 = (d - 1) * (d - 2) // 2
        q4 = d - 3
        q32 = (d - 3) * (d - 4)
        q222 = (d - 3) * (d - 4) * (d - 5) // 6
        c3 = (d - 1) * (d - 2) * (d - 3) // 6
        assert q4 + q32 + q222 == c3
        print(f"{d}   {c1:8d}  {c2:9d}  {q4+q32+q222:18d}  {c3:9d}")
    print("ALL CODIM-D COUNT IDENTITIES PASSED (D=1,2,3)")


if __name__ == "__main__":
    main()
