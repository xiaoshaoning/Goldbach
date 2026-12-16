#!/usr/bin/env python3
"""Extension traces for d=6, D=3, Q=t^6 over F_{3^n}.

Uses the fast GF module from ff_trace_extensions_probe and a degree<=6
squarefree/distinct-degree Mobius routine.  Computes S_3 over
F_3, F_9, F_27 to see normalization and Frobenius weights at D=3.
"""
import sys
import time
sys.path.insert(0, 'scripts')
import ff_trace_extensions_probe as base


def mobius_upto6(f, F):
    f = base.trim([x for x in f])
    if len(f) == 1:
        return 0
    if len(base.poly_gcd(f, base.poly_deriv(f, F), F)) > 1:
        return 0
    xpoly = [0, F.one]
    d1 = len(base.poly_gcd(
        f, base.poly_sub(base.poly_powmod(xpoly, F.q, f, F),
                         xpoly, F), F)) - 1
    xq2 = base.poly_powmod(xpoly, F.q ** 2, f, F)
    d2tot = len(base.poly_gcd(f, base.poly_sub(xq2, xpoly, F), F)) - 1
    xq3 = base.poly_powmod(xpoly, F.q ** 3, f, F)
    d3tot = len(base.poly_gcd(f, base.poly_sub(xq3, xpoly, F), F)) - 1
    n1 = d1
    n2 = (d2tot - d1) // 2
    n3 = (d3tot - d1) // 3
    rem = (len(f) - 1) - n1 - 2 * n2 - 3 * n3
    # For degree<=6, remaining factors all have degree >=4; they must be
    # a single irreducible factor of degree rem (rem in {0,4,5,6}).
    nrest = 1 if rem > 0 else 0
    return (-1) ** (n1 + n2 + n3 + nrest)


def S3_extension(p, n, d=6):
    F = base.GF(p, n, base.IRRED[p][n])
    neg_one = F.neg[F.one]
    total = 0
    for a in range(F.q):
        for b in range(F.q):
            for c in range(F.q):
                # f = t^6 - t^3 - c t^2 - b t - a
                f = [F.neg[a], F.neg[b], F.neg[c], neg_one, 0, 0, F.one]
                total += mobius_upto6(f, F)
    return total


def main():
    print("p n q S_3(d=6,D=3)")
    vals = []
    for n in [1, 2, 3]:
        t0 = time.time()
        val = S3_extension(3, n)
        vals.append(val)
        print(f"3 {n} {3**n:3d} {val:8d}  time={time.time()-t0:.2f}s")
    print("sequence:", vals)
    print("D3 EXTENSION PROBE COMPLETED")


if __name__ == "__main__":
    main()
