#!/usr/bin/env python3
"""p-adic Newton polygons of good-prime slice characteristic polynomials.

Computes lower convex hulls of p-adic valuations of coefficients of known
Frobenius characteristic polynomials from generic slice extension data:
  p=3,d=5,D=2: x^3 + 5x^2 + 15x + 27
  p=5,d=6,D=3: x^4 + 25x^2 + 625
  p=7,d=5,D=2 random Q: x^3 - 9x^2 + 18x + 62
Dwork/slope-filtration hint: mixed slopes can split off low-rank weight
parts and reduce the trace-cancellation problem to fewer eigenvalues.
"""
import sympy as sp


def vp(n, p):
    if n == 0:
        return 10**9
    n = abs(n)
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def newton_slopes(coeffs, p):
    # coeffs low->high; valuations
    vals = [vp(c, p) for c in coeffs]
    # lower convex hull of points (i, vals[i])
    pts = [(i, v) for i, v in enumerate(vals)]
    hull = []
    for pt in pts:
        while len(hull) >= 2:
            (x1, y1), (x2, y2) = hull[-2], hull[-1]
            # remove if slope previous >= new slope (lower hull)
            if (y2 - y1) * (pt[0] - x2) >= (pt[1] - y2) * (x2 - x1):
                hull.pop()
            else:
                break
        hull.append(pt)
    slopes = []
    for (x1, y1), (x2, y2) in zip(hull, hull[1:]):
        slopes.append(sp.Rational(y2 - y1, x2 - x1))
    return vals, slopes


def main():
    cases = [
        ("p=3,d=5,D=2", 3, [27, 15, 5, 1]),
        ("p=5,d=6,D=3", 5, [625, 0, 25, 0, 1]),
        ("p=7,d=5,D=2 random", 7, [62, 18, -9, 1]),
    ]
    for name, p, coeffs in cases:
        vals, slopes = newton_slopes(coeffs, p)
        print(f"{name}: coeff valuations low->high = {vals}")
        print(f"  Newton slopes = {slopes}")
    print("NEWTON SLOPE PROBE DONE")


if __name__ == "__main__":
    main()
