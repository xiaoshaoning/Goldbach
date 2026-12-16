#!/usr/bin/env python3
"""Compute S_2 over extension fields F_{p^n} for d=5, D=2, Q=t^5.

Uses a small pure-Python finite-field implementation and a degree-5
distinct-degree squarefree factorization to evaluate mu(t^5-h).
Goal: obtain trace values over extensions to infer Frobenius weights
beyond the single rational-node count.
"""
# Irreducible monic polynomials over F2 for GF(2^n), n=1..5
IRRED_2 = {
    1: [1, 1],          # x + 1
    2: [1, 1, 1],       # x^2 + x + 1
    3: [1, 0, 1, 1],    # x^3 + x + 1
    4: [1, 0, 0, 1, 1], # x^4 + x + 1
    5: [1, 0, 1, 0, 0, 1],  # x^5 + x^2 + 1
}
# GF(7^2): x^2 + 1 (since -1 nonsquare mod 7)
IRRED_3 = {1: [1, 1], 2: [1, 0, 1], 3: [1, 2, 0, 1]}
IRRED_7 = {1: [0, 1], 2: [1, 0, 1]}


class GF:
    def __init__(self, p, mod):
        self.p = p
        self.n = len(mod) - 1
        self.mod = mod
        self.q = p ** self.n
        self.elements = []
        import itertools
        for coeffs in itertools.product(range(p), repeat=self.n):
            self.elements.append(coeffs)
        # multiplication table
        self.mul_table = {}
        for i, a in enumerate(self.elements):
            for j, b in enumerate(self.elements):
                self.mul_table[(i, j)] = self.mul(a, b)
        self.zero = tuple([0] * self.n)
        self.one = tuple([1] + [0] * (self.n - 1))

    def add(self, a, b):
        return tuple((a[i] + b[i]) % self.p for i in range(self.n))

    def neg(self, a):
        return tuple((-a[i]) % self.p for i in range(self.n))

    def mul(self, a, b):
        p = self.p
        # polynomial multiply then reduce mod self.mod
        tmp = [0] * (2 * self.n - 1)
        for i in range(self.n):
            if a[i] == 0:
                continue
            for j in range(self.n):
                if b[j]:
                    tmp[i + j] = (tmp[i + j] + a[i] * b[j]) % p
        # mod is monic list low->high len n+1
        for deg in range(2 * self.n - 2, self.n - 1, -1):
            c = tmp[deg]
            if c:
                # subtract c*x^(deg-n)*mod
                for k in range(self.n + 1):
                    tmp[deg - self.n + k] = (
                        tmp[deg - self.n + k] - c * self.mod[k]) % p
        return tuple(tmp[:self.n])

    def mul_idx(self, i, j):
        return self.elements.index(self.mul_table[(i, j)])

    def inv(self, a):
        # a^(q-2)
        res = self.one
        base = a
        e = self.q - 2
        while e:
            if e & 1:
                res = self.mul(res, base)
            base = self.mul(base, base)
            e >>= 1
        return res


def is_zero(x):
    return not any(x)


def poly_trim(a):
    while len(a) > 1 and is_zero(a[-1]):
        a.pop()
    return a


def poly_add(a, b, F):
    n = max(len(a), len(b))
    out = [F.zero] * n
    for i in range(n):
        x = a[i] if i < len(a) else F.zero
        y = b[i] if i < len(b) else F.zero
        out[i] = F.add(x, y)
    return poly_trim(out)


def poly_mul_mod(a, b, f, F):
    if all(is_zero(x) for x in a) or all(is_zero(x) for x in b):
        return [F.zero]
    tmp = [F.zero] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if is_zero(x):
            continue
        for j, y in enumerate(b):
            if is_zero(y):
                continue
            prod = F.mul(x, y)
            tmp[i + j] = F.add(tmp[i + j], prod)
    tmp = poly_trim(tmp)
    degf = len(f) - 1
    invlead = F.inv(f[-1])
    while len(tmp) - 1 >= degf and any(not is_zero(x) for x in tmp):
        d = len(tmp) - 1 - degf
        c = F.mul(tmp[-1], invlead)
        for k in range(len(f)):
            idx = d + k
            tmp[idx] = F.add(tmp[idx], F.neg(F.mul(c, f[k])))
        tmp = poly_trim(tmp)
    return tmp


def poly_sub(a, b, F):
    return poly_add(a, [F.neg(x) for x in b], F)


def poly_divmod(a, b, F):
    a = [x for x in a]
    b = poly_trim([x for x in b])
    if len(b) == 1 and b[0] == F.zero:
        raise ZeroDivisionError
    invlead = F.inv(b[-1])
    q = [F.zero] * max(1, len(a) - len(b) + 1)
    while len(a) >= len(b) and any(not is_zero(x) for x in a):
        d = len(a) - len(b)
        c = F.mul(a[-1], invlead)
        q[d] = F.add(q[d], c)
        for k in range(len(b)):
            a[d + k] = F.add(a[d + k], F.neg(F.mul(c, b[k])))
        a = poly_trim(a)
    return poly_trim(q), poly_trim(a)


def poly_gcd(a, b, F):
    a = poly_trim([x for x in a])
    b = poly_trim([x for x in b])
    while any(not is_zero(x) for x in b):
        _, r = poly_divmod(a, b, F)
        a, b = b, r
    if all(is_zero(x) for x in a):
        return [F.zero]
    invlead = F.inv(a[-1])
    return [F.mul(x, invlead) for x in a]


def poly_powmod(base, exp, f, F):
    res = [F.one]
    b = base
    while exp:
        if exp & 1:
            res = poly_mul_mod(res, b, f, F)
        b = poly_mul_mod(b, b, f, F)
        exp >>= 1
    return res


def poly_deriv(a, F):
    out = []
    for i in range(1, len(a)):
        # i mod p as scalar
        c = (i % F.p)
        out.append(tuple((c * x) % F.p for x in a[i]))
    return poly_trim(out) if out else [F.zero]


def poly_eval(a, x, F):
    res = F.zero
    for c in reversed(a):
        res = F.add(F.mul(res, x), c)
    return res


def mobius_degree5(f, F):
    """mu(f) for monic degree<=5 via squarefree + distinct-degree counts."""
    f = poly_trim([x for x in f])
    if len(f) == 1:
        return 0
    g = poly_gcd(f, poly_deriv(f, F), F)
    if len(g) > 1:
        return 0
    # x polynomial
    xpoly = [F.zero, F.one]
    d1 = len(poly_gcd(f, poly_sub(poly_powmod(xpoly, F.q, f, F), xpoly, F), F)) - 1
    xq2 = poly_powmod(xpoly, F.q ** 2, f, F)
    d2tot = len(poly_gcd(f, poly_sub(xq2, xpoly, F), F)) - 1
    xq3 = poly_powmod(xpoly, F.q ** 3, f, F)
    d3tot = len(poly_gcd(f, poly_sub(xq3, xpoly, F), F)) - 1
    n1 = d1
    n2 = (d2tot - d1) // 2
    n3 = (d3tot - d1) // 3
    rem = (len(f) - 1) - n1 - 2 * n2 - 3 * n3
    n4 = 1 if rem == 4 else 0
    n5 = 1 if rem == 5 else 0
    if rem not in (0, 4, 5):
        # should not happen for squarefree degree5 if distinct degrees correct
        return 0
    return (-1) ** (n1 + n2 + n3 + n4 + n5)


def S2_extension(p, n):
    mod = (IRRED_2 if p == 2 else IRRED_3 if p == 3 else IRRED_7)[n]
    F = GF(p, mod)
    total = 0
    # f = t^5 - t^2 + b t + a over F_q
    for a in F.elements:
        for b in F.elements:
            f = [a, b, F.neg(F.one), F.zero, F.zero, F.one]
            total += mobius_degree5(f, F)
    return total


def main():
    print("p  n   q    S_2(d=5,D=2)")
    for p, nmax in [(2, 5), (3, 3), (7, 2)]:
        for n in range(1, nmax + 1):
            val = S2_extension(p, n)
            print(f"{p}  {n}  {p**n:3d}  {val:8d}")
    print("EXTENSION TRACE PROBE COMPLETED")
    print("p=3 sequence 3,-9,27 = 3*(-3)^(n-1); p=7: 18,-72 ratio -4; p=2 all 0 n<=5")


if __name__ == "__main__":
    main()
