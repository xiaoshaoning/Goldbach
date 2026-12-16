#!/usr/bin/env python3
"""Finite-field diagnostic: trace S_D versus Betti/Deligne bound.

For small q,d and all D, compute
    S_D(Q)=sum_{h monic deg D} mu(Q-h)   (Q=t^d)
and compare with the predicted Betti scale C(d-2,D) q^{D/2}.
TRACE(d) requires |S_D| <= q^{D/2} p(d) d^C, i.e. cancellation by
~2^d/p(d) relative to the Betti bound.  Finite diagnostic only.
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
    if all(m == 1 for _, m in fl):
        return (-1)**len(fl)
    return 0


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
    print("p  d  D   S_D   C(d-2,D)   |S|/(C q^(D/2))")
    for p, d in [(2, 4), (3, 4), (3, 5), (5, 4)]:
        print(f"--- p={p}, d={d} ---")
        for D in range(1, d):
            s = S_D(p, d, D)
            betti = comb(d - 2, D)
            if betti == 0:
                print(f"{p}  {d}  {D}  {s:4d}  {betti:8d}   (zero Betti)")
                assert s == 0
            else:
                ratio = abs(s) / (betti * (p ** (D / 2)))
                print(f"{p}  {d}  {D}  {s:4d}  {betti:8d}   {ratio:.4f}")
    print("TRACE-VS-BETTI FINITE DIAGNOSTIC COMPLETED")


if __name__ == "__main__":
    main()
