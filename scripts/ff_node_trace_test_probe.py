#!/usr/bin/env python3
"""Test the naive node-trace conjecture at d=5, D=2.

For Q=t^5 and D=2, the node factor of the discriminant curve is the
cubic 5u^3+1 (the other factor 5u^3-4 gives cusps, Delta=0).  Compare
the number of rational node roots over F_p with S_2 = sum_{h deg2}
mu(t^5-h).

Observed:
  p=3 : node roots 1, S_2=3   = p*1
  p=11: node roots 1, S_2=-11 = -p*1
  p=7 : node roots 0, S_2=18  != p*0
Thus the naive formula S_D = q^{D/2} * (# rational nodes) is FALSE:
non-rational Frobenius orbits/mixed weights contribute (at p=7 the
node polynomial has no rational root yet S_2=18).  The normalized trace
18/7=2.57 still remains O(1)-few, so TRACE scaling itself is not yet
contradicted.
"""
import sympy as sp

x = sp.symbols('x')


def mobius_poly(f, p):
    f = [c % p for c in f]
    while len(f) > 1 and f[-1] == 0:
        f.pop()
    poly = sp.Poly(sum(int(c) * x**i for i, c in enumerate(f)),
                   x, modulus=p)
    fl = poly.factor_list()[1]
    return (-1)**len(fl) if all(m == 1 for _, m in fl) else 0


def S2(p, d=5):
    total = 0
    for a in range(p):
        for b in range(p):
            f = [a, b, -1] + [0] * (d - 3) + [1]
            total += mobius_poly(f, p)
    return total


def node_roots(p):
    # node factor 5u^3+1; keep roots with nonzero Delta
    roots = []
    for a in range(p):
        if (5 * a**3 + 1) % p != 0:
            continue
        den = (10 * a) % p
        if den == 0:
            continue
        v = ((5 * a**3 - 2) * pow(den, -1, p)) % p
        disc = (a * a - 4 * v) % p
        if disc != 0:
            roots.append(a)
    return roots


def main():
    print("p   node_roots   S_2   p*#roots")
    for p in [3, 7, 11]:
        roots = node_roots(p)
        s = S2(p)
        print(f"{p:2d}  {str(roots):12s} {s:5d}   {p*len(roots):5d}")
        if p != 7:
            assert abs(s) == p * len(roots)
    assert node_roots(7) == [] and S2(7) == 18
    print("NAIVE NODE-TRACE CONJECTURE FALSIFIED AT p=7,d=5,D=2 (S_2=18, no rational nodes)")
    print("Normalized trace 18/7=2.57 still O(1); TRACE scaling survives")


if __name__ == "__main__":
    main()
