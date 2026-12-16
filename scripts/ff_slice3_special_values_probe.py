#!/usr/bin/env python3
"""Finite-field diagnostic: D=3 exceptional projection values.

Fix high coefficients c_3,...,c_{d-1} over F_p and view the D=3 slice with
free (c0,c1,c2), projected to t=c2.  For each t the fiber discriminant
curve in (c0,c1) has the generic D=3 singularities:
  - cusp (one triple root, partition (3,1,...)),
  - node (two double roots, partition (2,2,1,...)).
A t is *exceptional* when the fiber singular locus contains a polynomial
with a worse root-multiplicity pattern (part >=4, two triple roots, or a
triple root plus a disjoint double root).

Enumerates singular points Disc=dDisc/dc0=dDisc/dc1=0 over F_p and prints
exceptional t values/patterns.  Finite diagnostic only.
"""
import sympy as sp


def partition_of_poly(z, coeffs, d, p):
    poly = sp.Poly(z**d + sum(coeffs[i] * z**i for i in range(d)),
                   z, modulus=p)
    mults = []
    for fac, mult in poly.factor_list()[1]:
        deg = sp.Poly(fac, z, modulus=p).degree()
        mults.extend([mult] * deg)
    return tuple(sorted(mults, reverse=True))


def is_generic_d3(pat):
    # cusp (3,1,...) or node (2,2,1,...)
    if pat.count(3) == 1 and pat.count(2) == 0 and all(x == 1 for x in pat if x != 3):
        return True
    if pat.count(2) == 2 and pat.count(3) == 0 and all(x == 1 for x in pat if x != 2):
        return True
    return False


def run(d, p):
    z = sp.symbols('z')
    cs = sp.symbols('c0:' + str(d))
    f = z**d + sum(cs[i] * z**i for i in range(d))
    disc = sp.discriminant(f, z)
    high = {cs[i]: (i + 3) % p for i in range(3, d)}
    D = sp.expand(disc.subs(high))
    D0 = sp.diff(D, cs[0])
    D1 = sp.diff(D, cs[1])
    fD = sp.lambdify((cs[0], cs[1], cs[2]), D, 'math')
    f0 = sp.lambdify((cs[0], cs[1], cs[2]), D0, 'math')
    f1 = sp.lambdify((cs[0], cs[1], cs[2]), D1, 'math')
    special = {}
    for t in range(p):
        pats = set()
        for a in range(p):
            for b in range(p):
                if fD(a, b, t) % p != 0:
                    continue
                if f0(a, b, t) % p != 0 or f1(a, b, t) % p != 0:
                    continue
                coeffs = [a, b, t] + [high[cs[i]] for i in range(3, d)]
                pat = partition_of_poly(z, coeffs, d, p)
                if not is_generic_d3(pat):
                    pats.add(pat)
        if pats:
            special[t] = sorted(pats)
    return special


def main():
    for d in [4, 5]:
        print(f"\n=== d={d} (D=3 exceptional values) ===")
        for p in [7, 11]:
            spvals = run(d, p)
            print(f" p={p}: {spvals}")
            for pats in spvals.values():
                for pat in pats:
                    # every exceptional pattern has part>=4, or a 3 plus another >=2, or two 3s
                    ok = (max(pat) >= 4 or
                          (pat.count(3) >= 1 and sum(1 for x in pat if x >= 2) >= 2))
                    assert ok, (d, p, pat)
    print("\nALL D=3 EXCEPTIONAL PATTERNS ARE WORSE SINGULAR CLUSTERS (FINITE CHECK)")


if __name__ == "__main__":
    main()
