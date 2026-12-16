#!/usr/bin/env python3
"""Generic D=4,d=7 extension traces at p=2 (good prime, 2 does not divide 7).

Q=t^7+t^6, h monic degree4; computes S_4 over F_{2^n}, n=1..4 using
the fast GF module and a degree-7 squarefree/distinct-degree Mobius
routine.  Observed: S_4 = 0, 0, 192, 0 for n=1..4; normalized by
q^{D/2}=q^2 values are 0,0,3,0 (O(1)).  Nonzero at n=3 demonstrates
D=4 cohomology exists; full rank-5 char poly would need n>=5.
"""
import sys
import time
sys.path.insert(0, 'scripts')
import ff_trace_extensions_probe as base


def mob7(f, F):
    f = base.trim(list(f))
    if len(f) == 1:
        return 0
    if len(base.poly_gcd(f, base.poly_deriv(f, F), F)) > 1:
        return 0
    xp = [0, F.one]
    d = []
    for k in [1, 2, 3]:
        xq = base.poly_powmod(xp, F.q ** k, f, F)
        d.append(len(base.poly_gcd(f, base.poly_sub(xq, xp, F), F)) - 1)
    n1 = d[0]
    n2 = (d[1] - d[0]) // 2
    n3 = (d[2] - d[0]) // 3
    rem = (len(f) - 1) - n1 - 2 * n2 - 3 * n3
    nrest = 1 if rem > 0 else 0
    return (-1) ** (n1 + n2 + n3 + nrest)


def S4(p, n):
    F = base.GF(p, n, base.IRRED[p][n])
    neg = F.neg
    one = F.one
    total = 0
    for a in range(F.q):
        for b in range(F.q):
            for c in range(F.q):
                for d in range(F.q):
                    f = [neg[a], neg[b], neg[c], neg[d],
                         neg[one], 0, one, one]
                    total += mob7(f, F)
    return total


def main():
    vals = []
    for n in [1, 2, 3, 4]:
        t0 = time.time()
        val = S4(2, n)
        vals.append(val)
        print(f"p=2 n={n} q={2**n:2d} S4={val:6d} time={time.time()-t0:.2f}s")
    print("sequence:", vals)
    assert vals == [0, 0, 192, 0]
    print("D=4,d=7,p=2 TRACE PROBE PASSED")


if __name__ == "__main__":
    main()
