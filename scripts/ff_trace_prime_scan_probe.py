#!/usr/bin/env python3
"""Prime scan of normalized traces |S_D|/q^{D/2} for p=5,7.

Extends the p=2,3 scaling table to p=5,7 for d=4..7 and D=2,3.
Uses sympy factorization over F_p; finite diagnostic only.
"""
import itertools
from math import comb
import sympy as sp

x = sp.symbols('x')


def trim(a):
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def mobius_poly(f, p):
    f = trim([c % p for c in f])
    poly = sp.Poly(sum(int(c) * x**i for i, c in enumerate(f)),
                   x, modulus=p)
    fl = poly.factor_list()[1]
    return (-1)**len(fl) if all(m == 1 for _, m in fl) else 0


def S_D(p, d, D):
    Q = [0] * (d + 1)
    Q[d] = 1
    total = 0
    for lows in itertools.product(range(p), repeat=D):
        h = list(lows) + [1]
        f = [(Q[i] - (h[i] if i < len(h) else 0)) % p
             for i in range(d + 1)]
        total += mobius_poly(f, p)
    return total


def main():
    max_norm = 0.0
    max_case = None
    for p in [5, 7]:
        print(f"=== p={p} ===")
        for d in range(4, 8):
            row = []
            for D in [1, 2, 3]:
                if D >= d:
                    continue
                s = S_D(p, d, D)
                norm = abs(s) / (p ** (D / 2))
                if norm > max_norm:
                    max_norm = norm
                    max_case = (p, d, D, s)
                row.append((D, s, round(norm, 3), comb(d - 2, D)))
            print(f"d={d}: {row}")
    print(f"max normalized = {max_norm:.3f} at {max_case}")
    print("PRIME TRACE SCAN COMPLETED")


if __name__ == "__main__":
    main()
