"""Small polynomial tables over F_p[t] for p=3,5.

Monic polynomials of degree d are stored in arrays indexed by the base-p
encoding of their lower d coefficients (leading coefficient is 1).  The
constructor sieves mu, Lambda and phi over all monic polynomials of degree
<= maxdeg, using the irreducible polynomials from ff_gram.
"""
import ff_gram as fg


class SmallField:
    def __init__(self, p, maxdeg):
        self.p = p
        self.maxdeg = maxdeg
        self.polys = [[self._monic(d, idx) for idx in range(p ** d)]
                      for d in range(maxdeg + 1)]
        self.mu = [[1] * (p ** d) for d in range(maxdeg + 1)]
        self.lam = [[0] * (p ** d) for d in range(maxdeg + 1)]
        self.phi = [[p ** d] * (p ** d) for d in range(maxdeg + 1)]
        self._sieve()

    def _monic(self, d, idx):
        a = [0] * (d + 1)
        a[d] = 1
        x = idx
        for i in range(d):
            a[i] = x % self.p
            x //= self.p
        return a

    def sub(self, a, b):
        p = self.p
        n = max(len(a), len(b))
        c = [((a[i] if i < len(a) else 0) -
              (b[i] if i < len(b) else 0)) % p for i in range(n)]
        return fg.ptrim(c)

    def mul(self, a, b):
        p = self.p
        c = [0] * (len(a) + len(b) - 1)
        for i, ai in enumerate(a):
            if ai:
                for j, bj in enumerate(b):
                    if bj:
                        c[i + j] = (c[i + j] + ai * bj) % p
        return fg.ptrim(c)

    def encode(self, f):
        """Index of monic f in the degree-(deg f) array."""
        idx = 0
        for i in range(len(f) - 2, -1, -1):
            idx = idx * self.p + f[i]
        return idx

    def gcd(self, a, b):
        x, y = fg.ptrim(a), fg.ptrim(b)
        while y != [0]:
            _, r = fg.pdivmod(x, y, self.p)
            x, y = y, r
        return x

    def coprime(self, a, b):
        return len(self.gcd(a, b)) == 1

    @staticmethod
    def is_monic(f):
        return len(f) >= 1 and f[-1] == 1

    def _sieve(self):
        p, N = self.p, self.maxdeg
        irr = fg.monic_irreducibles(p, N)
        for P in irr:
            r = len(P) - 1
            pr = p ** r
            for d in range(N - r + 1):
                for qpoly in self.polys[d]:
                    f = self.mul(P, qpoly)
                    deg = r + d
                    idx = self.encode(f)
                    self.mu[deg][idx] = -self.mu[deg][idx]
                    self.phi[deg][idx] = self.phi[deg][idx] // pr * (pr - 1)
            if 2 * r <= N:
                P2 = self.mul(P, P)
                for d in range(N - 2 * r + 1):
                    for qpoly in self.polys[d]:
                        f = self.mul(P2, qpoly)
                        self.mu[2 * r + d][self.encode(f)] = 0
            power = P
            while len(power) - 1 <= N:
                self.lam[len(power) - 1][self.encode(power)] = r
                power = self.mul(power, P)
