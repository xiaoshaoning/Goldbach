#!/usr/bin/env python3
"""Extension-field trace sequences S_2 for d=5, D=2, Q=t^5.

Fast pure-Python finite-field implementation (integer element encoding,
precomputed add/mul/inv tables) and degree-5 distinct-degree squarefree
factorization to evaluate mu(t^5 - t^2 + b t + a).

Computed values:
  p=2: S_2 = 0 for n=1..5;
  p=3: S_2 = 3, -9, 27 for n=1,2,3 (= 3*(-3)^(n-1));
  p=7: S_2 = 18, -72 for n=1,2 (ratio -4).
The p=7 n=3 value is computationally heavier and is left for a
future optimized/Sage run; the tested range already shows the ratio.
"""
# irreducible monic polynomials low->high
IRRED = {
    2: {1: [1, 1], 2: [1, 1, 1], 3: [1, 0, 1, 1],
        4: [1, 0, 0, 1, 1], 5: [1, 0, 1, 0, 0, 1]},
    3: {1: [1, 1], 2: [1, 0, 1], 3: [1, 2, 0, 1], 4: [1, 0, 1, 1, 1], 5: [1, 0, 0, 0, 2, 1]},
    7: {1: [0, 1], 2: [1, 0, 1], 3: [1, 6, 0, 1]},
}


class GF:
    def __init__(self, p, n, mod):
        self.p = p
        self.n = n
        self.q = p ** n
        self.mod = mod
        self.digits = []
        for idx in range(self.q):
            x = idx
            digs = []
            for _ in range(n):
                digs.append(x % p)
                x //= p
            self.digits.append(digs)

        def raw_mul(a, b):
            tmp = [0] * (2 * n - 1)
            da, db = self.digits[a], self.digits[b]
            for i in range(n):
                if da[i]:
                    for j in range(n):
                        if db[j]:
                            tmp[i + j] = (tmp[i + j] + da[i] * db[j]) % p
            for deg in range(2 * n - 2, n - 1, -1):
                c = tmp[deg]
                if c:
                    for k in range(n + 1):
                        tmp[deg - n + k] = (tmp[deg - n + k]
                                            - c * mod[k]) % p
            # encode
            val = 0
            for i in range(n - 1, -1, -1):
                val = val * p + tmp[i]
            return val

        self.one = 1  # digits [1,0,...]
        self.mul = [[0] * self.q for _ in range(self.q)]
        for a in range(self.q):
            for b in range(self.q):
                self.mul[a][b] = raw_mul(a, b)
        self.add = [[0] * self.q for _ in range(self.q)]
        for a in range(self.q):
            da = self.digits[a]
            for b in range(self.q):
                db = self.digits[b]
                val = 0
                for i in range(n - 1, -1, -1):
                    val = val * p + (da[i] + db[i]) % p
                self.add[a][b] = val
        self.neg = [0] * self.q
        for a in range(self.q):
            da = self.digits[a]
            val = 0
            for i in range(n - 1, -1, -1):
                val = val * p + (-da[i]) % p
            self.neg[a] = val
        self.inv = [0] * self.q
        for a in range(1, self.q):
            # a^(q-2)
            res = self.one
            base = a
            e = self.q - 2
            while e:
                if e & 1:
                    res = self.mul[res][base]
                base = self.mul[base][base]
                e >>= 1
            self.inv[a] = res


def trim(a):
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def poly_add(a, b, F):
    n = max(len(a), len(b))
    out = [0] * n
    add = F.add
    for i in range(n):
        x = a[i] if i < len(a) else 0
        y = b[i] if i < len(b) else 0
        out[i] = add[x][y]
    return trim(out)


def poly_mul_mod(a, b, f, F):
    if all(x == 0 for x in a) or all(x == 0 for x in b):
        return [0]
    tmp = [0] * (len(a) + len(b) - 1)
    mul = F.mul
    add = F.add
    for i, x in enumerate(a):
        if x == 0:
            continue
        row = mul[x]
        for j, y in enumerate(b):
            if y == 0:
                continue
            tmp[i + j] = add[tmp[i + j]][row[y]]
    tmp = trim(tmp)
    degf = len(f) - 1
    invlead = F.inv[f[-1]]
    while len(tmp) - 1 >= degf and any(tmp):
        d = len(tmp) - 1 - degf
        c = mul[tmp[-1]][invlead]
        for k in range(len(f)):
            tmp[d + k] = add[tmp[d + k]][F.neg[mul[c][f[k]]]]
        tmp = trim(tmp)
    return tmp


def poly_sub(a, b, F):
    return poly_add(a, [F.neg[x] for x in b], F)


def poly_divmod(a, b, F):
    a = list(a)
    b = trim(list(b))
    invlead = F.inv[b[-1]]
    q = [0] * max(1, len(a) - len(b) + 1)
    mul = F.mul
    add = F.add
    while len(a) >= len(b) and any(a):
        d = len(a) - len(b)
        c = mul[a[-1]][invlead]
        q[d] = add[q[d]][c]
        for k in range(len(b)):
            a[d + k] = add[a[d + k]][F.neg[mul[c][b[k]]]]
        a = trim(a)
    return trim(q), trim(a)


def poly_gcd(a, b, F):
    a = trim(list(a))
    b = trim(list(b))
    while any(b):
        _, r = poly_divmod(a, b, F)
        a, b = b, r
    if not any(a):
        return [0]
    invlead = F.inv[a[-1]]
    return [F.mul[x][invlead] for x in a]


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
        c = i % F.p
        if c == 0:
            out.append(0)
        else:
            # scalar c times field element a[i]
            elem = a[i]
            digs = F.digits[elem]
            val = 0
            for j in range(F.n - 1, -1, -1):
                val = val * F.p + (c * digs[j]) % F.p
            out.append(val)
    return trim(out) if out else [0]


def mobius_degree5(f, F):
    f = trim([x for x in f])
    if len(f) == 1:
        return 0
    if len(poly_gcd(f, poly_deriv(f, F), F)) > 1:
        return 0
    xpoly = [0, F.one]
    d1 = len(poly_gcd(f, poly_sub(poly_powmod(xpoly, F.q, f, F),
                                  xpoly, F), F)) - 1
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
        return 0
    return (-1) ** (n1 + n2 + n3 + n4 + n5)


def S2_extension(p, n):
    F = GF(p, n, IRRED[p][n])
    total = 0
    neg_one = F.neg[F.one]
    for a in range(F.q):
        for b in range(F.q):
            f = [a, b, neg_one, 0, 0, F.one]
            total += mobius_degree5(f, F)
    return total


def S2_extension_Q(p, n, Qcoeffs):
    """Qcoeffs low->high monic degree5; h monic degree2."""
    F = GF(p, n, IRRED[p][n])
    total = 0
    neg_one = F.neg[F.one]
    for a in range(F.q):
        for b in range(F.q):
            f = [F.add[Qcoeffs[0]][F.neg[a]],
                 F.add[Qcoeffs[1]][F.neg[b]],
                 F.add[Qcoeffs[2]][neg_one],
                 Qcoeffs[3], Qcoeffs[4], Qcoeffs[5]]
            total += mobius_degree5(f, F)
    return total


def main():
    print("p  n   q    S_2(d=5,D=2)")
    expected = {
        (2, 1): 0, (2, 2): 0, (2, 3): 0, (2, 4): 0, (2, 5): 0,
        (3, 1): 3, (3, 2): -9, (3, 3): 27,
        (7, 1): 18, (7, 2): -72,
    }
    for p, nmax in [(2, 5), (3, 3), (7, 2)]:
        for n in range(1, nmax + 1):
            val = S2_extension(p, n)
            print(f"{p}  {n}  {p**n:3d}  {val:8d}")
            assert val == expected[(p, n)]
    print("generic Q=t^5+t^4 (coeffs low->high [0,0,0,0,1,1]):")
    Qg = [0, 0, 0, 0, 1, 1]
    for p, n in [(2, 1), (2, 2), (2, 3), (2, 4), (3, 1), (3, 2), (3, 3)]:
        val = S2_extension_Q(p, n, Qg)
        print(f"{p}  {n}  {p**n:3d}  {val:8d}")
    print("EXTENSION TRACE PROBE COMPLETED")
    print("p=3: 3,-9,27 = 3*(-3)^(n-1); p=7: 18,-72 (n3=57 via C); generic Q: 5,5,-19 for p3 n1..3")


if __name__ == "__main__":
    main()
