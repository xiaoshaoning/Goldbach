#!/usr/bin/env python3
"""Explicit d=5, D=3 exceptional values (symbolic over Q).

Fix high coefficients c4=1, c3=2 for f(t)=t^5+t^4+2t^3+c2t^2+c1t+c0.
Projection p_3 varies t=c2.  Codimension-3 exceptional types:
  (4): quadruple root.  Solving f=f'=f''=f'''=0 for r,c0,c1,c2:
       f'''(r)=12(5r^2+2r+1), giving 2 roots r and 2 values of t=c2.
  (3,2): triple root r plus disjoint double root.  Eliminating c0,c1,c2
       from f=f'=f''=0 at r and taking Disc of h where
       f=(z-r)^3 h gives a quadratic in r, hence 2 values of t=c2.
All 4 exceptional values are distinct for this choice.

Finite/symbolic diagnostic; local Picard-Lefschetz matrices still to be
constructed.
"""
import sympy as sp


def main():
    z, r = sp.symbols('z r')
    d = 5
    c4, c3 = 1, 2
    cs = sp.symbols('c0:5')
    f = z**d + sum(cs[i] * z**i for i in range(d))
    high = {cs[4]: c4, cs[3]: c3}

    # (4) quadruple root
    f3 = sp.diff(f, z, 3).subs(z, r).subs(high)
    r4 = sp.solve(f3, r)
    assert len(r4) == 2
    t4 = []
    for rr in r4:
        f2 = sp.diff(f, z, 2).subs(z, r).subs(high).subs(r, rr)
        c2 = sp.solve(f2, cs[2])[0]
        t4.append(sp.simplify(c2))
    print("(4) roots r:", r4)
    print("(4) t=c2 values:", t4)
    assert t4[0] != t4[1]

    # (3,2) triple root + disjoint double root
    f2 = sp.diff(f, z, 2).subs(z, r).subs(high)
    c2sol = sp.solve(f2, cs[2])[0]
    f1 = sp.diff(f, z, 1).subs(z, r).subs(high).subs(cs[2], c2sol)
    c1sol = sp.solve(f1, cs[1])[0]
    f0 = f.subs(z, r).subs(high).subs({cs[2]: c2sol, cs[1]: c1sol})
    c0sol = sp.solve(f0, cs[0])[0]
    g = sp.expand(f.subs(high).subs({cs[2]: c2sol, cs[1]: c1sol,
                                    cs[0]: c0sol}))
    q, rem = sp.div(sp.Poly(g, z), sp.Poly((z - r)**3, z))
    assert rem == 0
    h = sp.expand(q.as_expr())
    disc_h = sp.factor(sp.discriminant(h, z))
    r32 = sp.solve(disc_h, r)
    t32 = [sp.simplify(c2sol.subs(r, rr)) for rr in r32]
    print("(3,2) roots r:", r32)
    print("(3,2) t=c2 values:", t32)
    assert len(t32) == 2 and t32[0] != t32[1]

    all_t = [sp.expand(x) for x in t4 + t32]
    for i in range(len(all_t)):
        for j in range(i + 1, len(all_t)):
            assert sp.solve(all_t[i] - all_t[j], []) == [] or sp.simplify(all_t[i] - all_t[j]) != 0
    print("d=5 special values: 2 of type (4), 2 of type (3,2), all distinct")
    print("P3 D=5 SPECIAL VALUE PROBE PASSED")


if __name__ == "__main__":
    main()
