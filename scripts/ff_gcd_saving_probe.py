#!/usr/bin/env python3
"""Probe the common-gcd saving needed to improve the exact Goldbach threshold.

At the worst exact-degree point (normalized):
  e = (9/19) n, D = n-e, d_v = D-s = (1/38) n.
The exact degree bookkeeping gives
  R = (deg E1 + deg E2)/d_v <= (56/19)/(1/38) = 112.
Reaching q > 75353 p^2 requires R <= 100.98, which would need a uniform
common factor saving of normalized degree g >= 29/100 (in units of n).

This script samples generic long-divisor data over F_3 at n=190
(e=90, s=95, D=100, d_v=5) with correlated c0 = (F mod k) * d^{-1} mod k,
computes D1,D2 from the SS22 Lemma 3.2 formula
  D = M^2 g' + a' M - a M',
and reports deg gcd(D1,D2) (an upper bound for the common radical gcd
E1,E2).  Observed gcd degrees are mostly 0 and at most ~14, far below
the required 0.29*n = 55.1; one sample even has gcd degree 0, refuting
any uniform >=0.29 n saving from this mechanism.  Finite diagnostic only.
"""
import random

p = 3


def trim(a):
    while len(a) > 1 and a[-1] % p == 0:
        a.pop()
    return [x % p for x in a]


def add(a, b):
    n = max(len(a), len(b))
    c = [0] * n
    for i in range(n):
        c[i] = ((a[i] if i < len(a) else 0) +
                (b[i] if i < len(b) else 0)) % p
    return trim(c)


def sub(a, b):
    return add(a, [(-x) % p for x in b])


def mul(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    c[i + j] = (c[i + j] + x * y) % p
    return trim(c)


def divmodp(a, b):
    a = trim(a[:])
    b = trim(b[:])
    inv = pow(b[-1], p - 2, p)
    q = [0] * max(1, len(a) - len(b) + 1)
    while len(a) >= len(b) and any(a):
        d = len(a) - len(b)
        c = a[-1] * inv % p
        q[d] = c
        for i in range(len(b)):
            a[i + d] = (a[i + d] - c * b[i]) % p
        a = trim(a)
    return trim(q), trim(a)


def modp(a, b):
    return divmodp(a, b)[1]


def gcdp(a, b):
    a = trim(a)
    b = trim(b)
    while any(b):
        a, b = b, modp(a, b)
    if any(a):
        inv = pow(a[-1], p - 2, p)
        a = [x * inv % p for x in a]
    return trim(a)


def invmod(a, m):
    old_r, r = a, m
    old_s, s = [1], [0]
    while any(r):
        q, rem = divmodp(old_r, r)
        old_r, r = r, rem
        old_s, s = s, sub(old_s, mul(q, s))
    inv = pow(old_r[-1], p - 2, p)
    return trim([x * inv % p for x in old_s])


def randpoly(n, monic=False):
    a = [random.randrange(p) for _ in range(n)]
    if monic:
        a.append(1)
    return trim(a or [0])


def deg(a):
    return len(trim(a)) - 1


def deriv(a):
    out = [(i * a[i]) % p for i in range(1, len(a))]
    return trim(out) if out else [0]


def Dform(M, G, a):
    return sub(add(mul(mul(M, M), deriv(G)), mul(deriv(a), M)),
               mul(a, deriv(M)))


def main():
    random.seed(1)
    n, e, s, dv = 190, 90, 95, 5
    gcd_degs = []
    for _ in range(20):
        F = randpoly(n, True)
        k = randpoly(e, True)
        d = randpoly(s, True)
        g = randpoly(dv, True)
        a = modp(F, k)
        dinv = invmod(modp(d, k), k)
        c0 = modp(mul(a, dinv), k)
        M1, a1 = k, c0
        M2 = mul([(-x) % p for x in d], k)
        a2 = sub(F, mul(d, c0))
        D1 = Dform(M1, g, a1)
        D2 = Dform(M2, g, a2)
        gcd_degs.append(deg(gcdp(D1, D2)))
    needed = 0.29 * n
    print(f"n={n}, e={e}, s={s}, d_v={dv}, required gcd degree >= {needed:.1f}")
    print("gcd degrees:", gcd_degs)
    print(f"min={min(gcd_degs)}, avg={sum(gcd_degs)/len(gcd_degs):.2f}, max={max(gcd_degs)}")
    assert min(gcd_degs) == 0
    assert max(gcd_degs) < needed
    print("NO UNIFORM 0.29n GCD SAVING OBSERVED (random generic sample)")


if __name__ == "__main__":
    main()
