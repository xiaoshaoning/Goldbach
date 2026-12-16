"""Function-field analogue of the Li-Liu character Gram matrix.

Ring A = F_q[t], modulus F monic irreducible of degree n (the analogue of the even N).
Characters chi of (A/F)^* that are ODD: chi|F_q^* is not the trivial/even... precisely
chi(-1) = -1 (the analogue of chi(-1) = -1 mod N).

For each odd chi:
  L_chi(u) = sum_{m=0}^{n-1} c_m u^m,   c_m = sum_{deg f = m} chi(f)
  g_chi(u) = -u L_chi'(u)/L_chi(u) = sum_m b_m(chi) u^m,   b_m = sum_{deg f=m} Lambda(f) chi(f)

The Hardy-space strip {sigma_N < Re s < 1/8} becomes the annulus
  R_N = q^{-1/8} < |u| < q^{-sigma_N} = e^{-1/n}   (using log N <-> n log q),
and the boundary L2 form becomes  sum_m |h_m|^2 (r_1^{2m} + r_2^{2m}).
"""
import numpy as np


# ---------- polynomials over F_p as coefficient lists, low -> high ----------

def ptrim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a

def pmod(a, F, p):
    a = ptrim(a)
    F = ptrim(F)
    while len(a) >= len(F) and not (len(a) == 1 and a[0] == 0):
        if a[-1] == 0:
            a.pop()
            continue
        c = a[-1] * pow(F[-1], -1, p) % p
        shift = len(a) - len(F)
        for i, fi in enumerate(F):
            a[i + shift] = (a[i + shift] - c * fi) % p
        a = ptrim(a)
    return a

def pdivmod(a, b, p):
    a = ptrim(a); b = ptrim(b)
    q = [0] * max(1, len(a) - len(b) + 1)
    inv = pow(b[-1], -1, p)
    while len(a) >= len(b) and not (len(a) == 1 and a[0] == 0):
        c = a[-1] * inv % p
        shift = len(a) - len(b)
        q[shift] = c
        for i, bi in enumerate(b):
            a[i + shift] = (a[i + shift] - c * bi) % p
        a = ptrim(a)
    return ptrim(q), a

def monic_irreducibles(p, maxdeg):
    irr = []
    for d in range(1, maxdeg + 1):
        for coeffs in _monic_polys(p, d):
            ok = True
            for g in irr:
                if len(g) == 1:
                    continue
                if len(g) - 1 > d // 2:
                    break
                if pmod(coeffs, g, p) == [0]:
                    ok = False
                    break
            if ok:
                irr.append(coeffs)
    return irr

def is_irreducible(F, p):
    d = len(F) - 1
    if d < 1:
        return False
    for g in monic_irreducibles(p, d // 2):
        if len(g) == 1:
            continue
        if all(c == 0 for c in pmod(F, g, p)):
            return False
    return True

def _monic_polys(p, d):
    # monic of degree d: x^d + a_{d-1}x^{d-1} + ... + a_0
    for idx in range(p ** d):
        a = [0] * (d + 1)
        a[d] = 1
        x = idx
        for i in range(d):
            a[i] = x % p
            x //= p
        yield a

def mulmod(a, b, F, p):
    c = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    c[i + j] = (c[i + j] + ai * bj) % p
    return pmod(c, F, p)

def encode(a, p, n):
    """coefficient vector (padded to length n) -> integer, inverse of decode"""
    v = 0
    for i in range(n - 1, -1, -1):
        v = v * p + (a[i] if i < len(a) else 0)
    return v

def decode(v, p, n):
    a = [0] * n
    for i in range(n):
        a[i] = v % p
        v //= p
    return a


class FF:
    def __init__(self, p, F):
        self.p = p
        self.F = ptrim(F)
        self.n = len(self.F) - 1
        self.q = p ** self.n
        self.qn = self.q
        self.els = self.q
        # find a generator of the multiplicative group
        size = self.q - 1
        self.size = size
        self.fac = self._factor(size)
        one = encode([1], p, self.n)
        g = None
        for v in range(1, self.q):
            a = decode(v, p, self.n)
            if all(encode(self._pow(a, size // r, F), p, self.n) != one for r in self.fac):
                g = a
                break
        if g is None:
            raise RuntimeError("no generator found")
        self.g = g
        self.log = {}
        self.pw = []
        cur = [1]
        for j in range(size):
            self.pw.append(cur)
            self.log[tuple(pad(cur, self.n))] = j
            cur = mulmod(cur, g, F, p)

    def _factor(self, m):
        fs, d, x = [], 2, m
        while d * d <= x:
            if x % d == 0:
                fs.append(d)
                while x % d == 0:
                    x //= d
            d += 1
        if x > 1:
            fs.append(x)
        return fs

    def _pow(self, a, e, F):
        res = [1]
        base = a
        p = self.p
        while e:
            if e & 1:
                res = mulmod(res, base, F, p)
            base = mulmod(base, base, F, p)
            e >>= 1
        return res


def pad(a, n):
    return tuple((a[i] if i < len(a) else 0) for i in range(n))


def build_odd_characters(ff):
    """returns list of k such that chi_k(g)=exp(2pi i k/size) is odd (chi(-1)=-1)"""
    p, n, size = ff.p, ff.n, ff.size
    minus1 = [p - 1]
    e_neg = ff.log[pad(minus1, n)]
    ks = []
    for k in range(size):
        val = np.exp(2j * np.pi * ((k * e_neg) % size) / size)
        if abs(val + 1) < 1e-9:
            ks.append(k)
    return ks, e_neg


def L_coeffs(ff, k, irr_monics_by_deg=None):
    """c_m = sum_{monic f of degree m} chi_k(f), m=0..n-1."""
    p, n, size = ff.p, ff.n, ff.size
    if irr_monics_by_deg is None:
        monics = [list(_monic_polys(p, m)) for m in range(n)]
    else:
        monics = irr_monics_by_deg
    z = np.exp(2j * np.pi * k / size)
    c = np.zeros(n, dtype=complex)
    for m in range(n):
        s = 0
        for f in monics[m]:
            key = pad(f, n)
            e = ff.log.get(key)
            if e is not None:
                s += z ** e
        c[m] = s
    return c


def power_series_logderiv(c, M):
    """-u L'/L(u) = sum_{m>=0} b_m u^m, L = sum c_m u^m (c_0 = 1)."""
    d = len(c) - 1
    inv = np.zeros(M + 1, dtype=complex)
    inv[0] = 1.0 / c[0]
    for m in range(1, M + 1):
        s = 0j
        for j in range(1, min(d, m) + 1):
            s += c[j] * inv[m - j]
        inv[m] = -s / c[0]
    # -u L'(u) * inv(u):  coefficients of -uL' are -m c_m at index m
    b = np.zeros(M + 1, dtype=complex)
    for m in range(1, min(d, M) + 1):
        coef = -m * c[m]
        for j in range(0, M - m + 1):
            b[m + j] += coef * inv[j]
    return b


def singular_series_ff(p, F, degmax=8):
    """Goldbach singular series for f + g = F in F_p[t]:
       prod_{P nmid F} (1-2x)/(1-x)^2 * prod_{P | F} 1/(1-x),  x = |P|^{-1}."""
    irrs = monic_irreducibles(p, degmax)
    s = 1.0
    for P in irrs:
        if len(P) == 1:
            continue
        x = 1.0 / (p ** (len(P) - 1))
        if all(c == 0 for c in pmod(F, P, p)):
            s *= 1.0 / (1.0 - x)
        else:
            s *= (1.0 - 2 * x) / (1.0 - x) ** 2
    return s
