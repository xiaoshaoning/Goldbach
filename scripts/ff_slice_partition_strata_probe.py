#!/usr/bin/env python3
"""Finite-field diagnostic: critical-point multiplicity partitions (D=2).

For monic degree-d f(t)=t^d+c_{d-1}t^{d-1}+...+c_2 t^2+c_1 t+c_0
with generic fixed high coefficients c_2,...,c_{d-1} over F_p, enumerate
critical points of the D=2 slice projection:
    Disc(c0,c1) = 0,  dDisc/dc0 = 0.
Factor f over F_p and record the root-multiplicity partition of f over
an algebraic closure (factor multiplicities repeated by factor degree).

Observed patterns are singular root partitions: either a root of
multiplicity >=3 or at least two double roots (weighted by the rational
roots available over F_p).  Finite diagnostic only.
"""
import sympy as sp


def partition_of_poly(f_expr, z, p):
    poly = sp.Poly(f_expr, z, modulus=p)
    factors = poly.factor_list()[1]
    mults = []
    for fac, mult in factors:
        deg = sp.Poly(fac, z, modulus=p).degree()
        mults.extend([mult] * deg)
    return tuple(sorted(mults, reverse=True))


def run(d, p):
    z = sp.symbols('z')
    cs = sp.symbols('c0:' + str(d))
    f = z**d + sum(cs[i] * z**i for i in range(d))
    disc = sp.discriminant(f, z)
    high = {cs[i]: (i + 3) % p for i in range(2, d)}
    D = sp.Poly(disc.subs(high), cs[0], cs[1], modulus=p)
    D0 = sp.Poly(D.as_expr().diff(cs[0]), cs[0], cs[1], modulus=p)
    patterns = {}
    for a in range(p):
        for b in range(p):
            if D.eval({cs[0]: a, cs[1]: b}) % p != 0:
                continue
            if D0.eval({cs[0]: a, cs[1]: b}) % p != 0:
                continue
            coeffs = [a, b] + [high[cs[i]] for i in range(2, d)]
            f_expr = z**d + sum(coeffs[i] * z**i for i in range(d))
            pat = partition_of_poly(f_expr, z, p)
            patterns[pat] = patterns.get(pat, 0) + 1
    return patterns


def is_singular_partition(pat):
    return max(pat) >= 3 or sum(1 for x in pat if x >= 2) >= 2


def main():
    for d in [3, 4, 5]:
        print(f"\n=== d={d} ===")
        total = {}
        for p in [13, 17, 19, 23]:
            pats = run(d, p)
            print(f" p={p}: {pats}")
            for pat, c in pats.items():
                assert is_singular_partition(pat), (d, p, pat)
                total[pat] = total.get(pat, 0) + c
        print(" aggregated singular patterns:", total)
    print("\nALL CRITICAL-POINT PATTERNS ARE SINGULAR PARTITIONS (FINITE CHECK)")


if __name__ == "__main__":
    main()
