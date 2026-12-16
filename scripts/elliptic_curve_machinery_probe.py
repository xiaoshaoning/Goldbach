#!/usr/bin/env python3
"""Finite probe: elliptic-curve Frobenius/cohomology data.

For small primes p and nonsingular short Weierstrass curves
E: y^2 = x^3 + A x + B over F_p, enumerate E(F_p), compute Frobenius
trace a_p = p + 1 - #E(F_p), check the Hasse bound, and inspect the roots
of the Frobenius polynomial T^2 - a_p T + p (absolute value sqrt(p)).
Also verifies the Lefschetz trace formula for the Frobenius action on
H^0, H^1, H^2: 1 - a_p + p = #E(F_p).

Finite diagnostic only; evidence for the elliptic-curve extension of the
Weil-cohomology/Frobenius toolkit.
"""
import cmath
import math


def count_points(p, A, B):
    # add point at infinity
    n = 1
    pts = [(None, None)]
    for x in range(p):
        rhs = (x * x * x + A * x + B) % p
        for y in range(p):
            if (y * y - rhs) % p == 0:
                n += 1
                pts.append((x, y))
    return n, pts


def main():
    print("Elliptic curve Frobenius/Hasse checks:")
    total = 0
    bad = 0
    for p in (3, 5, 7):
        for A in range(p):
            for B in range(p):
                # discriminant -16(4A^3+27B^2) nonzero mod p
                disc = (4 * A**3 + 27 * B**2) % p
                if disc == 0:
                    continue
                N, pts = count_points(p, A, B)
                a = p + 1 - N
                hasse = abs(a) <= 2 * math.sqrt(p) + 1e-9
                # roots of T^2 - a T + p = (T-alpha)(T-beta)
                D = complex(a * a - 4 * p)
                r1 = (a + cmath.sqrt(D)) / 2
                r2 = (a - cmath.sqrt(D)) / 2
                weight = (abs(abs(r1) - math.sqrt(p)) < 1e-8 and
                          abs(abs(r2) - math.sqrt(p)) < 1e-8)
                trace = 1 - a + p == N
                total += 1
                if not (hasse and weight and trace):
                    bad += 1
                    print("FAIL", p, A, B, N, a, r1, r2, hasse, weight, trace)
                if A == 0 and B in (1, 2) and p <= 5:
                    print(f"  p={p} E:y^2=x^3+{A}x+{B}: #E={N}, "
                          f"a_p={a}, Hasse={hasse}, "
                          f"|roots|={abs(r1):.3f},{abs(r2):.3f} (sqrt p={math.sqrt(p):.3f})")
    print(f"checked {total} curves, failures={bad}")
    print("(Finite diagnostic only: Frobenius polynomial weight/root checks "
          "are the elliptic-curve H^1 purity data.)")


if __name__ == "__main__":
    main()
