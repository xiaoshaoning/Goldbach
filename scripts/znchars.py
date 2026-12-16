"""Characters of (Z/N)^* for N = 2 * (odd squarefree).

(Z/N)^* = prod_{p|N, p odd} (Z/p)^* = prod Z/(p-1), and
chi_k(-1) = (-1)^{sum_p k_p}, so odd characters are those with sum k_p odd.
"""
import numpy as np


def _factor(N):
    fs, x, p = [], N, 2
    while p * p <= x:
        if x % p == 0:
            fs.append(p)
            while x % p == 0:
                x //= p
        p += 1
    if x > 1:
        fs.append(x)
    return fs


def _primitive_root(p):
    for g in range(2, p):
        seen, x = set(), 1
        for _ in range(p - 1):
            seen.add(x)
            x = x * g % p
        if len(seen) == p - 1:
            return g
    raise ValueError(p)


class ZN:
    """Squarefree even modulus N = 2 * prod(odd primes)."""

    def __init__(self, N):
        fs = _factor(N)
        repeated = [p for p in fs if N % (p * p) == 0]
        if repeated:
            raise ValueError(f"ZN requires squarefree N; {N} divisible by {repeated[0]}^2")
        if fs.count(2) != 1:
            raise ValueError("ZN requires even N")
        self.N = N
        self.primes = [p for p in fs if p > 2]
        self.orders = [p - 1 for p in self.primes]
        self.gens = [_primitive_root(p) for p in self.primes]
        # discrete log tables per prime
        self.logs = []
        for p, g in zip(self.primes, self.gens):
            tab = {}
            x = 1
            for e in range(p - 1):
                tab[x] = e
                x = x * g % p
            self.logs.append(tab)
        self.units = [a for a in range(1, N) if np.gcd(a, N) == 1]
        self.phi = len(self.units)
        # exponent tuple for each unit
        self.exps = np.array([[self.logs[i][a % p] for i, p in enumerate(self.primes)]
                              for a in self.units], dtype=np.int64)
        self.dims = self.orders

    def char_table(self):
        """rows = all characters (as k-tuples), cols = units; chi_k(a)=exp(2pi i sum k_i e_i/(p_i-1))."""
        rows = []
        for k in _tuples(self.dims):
            rows.append(self.chi_of(k))
        return np.array(rows)

    def chi_of(self, k):
        w = sum(k[i] * self.exps[:, i] / self.dims[i] for i in range(len(k)))
        return np.exp(2j * np.pi * w)

    def all_ks(self):
        return list(_tuples(self.dims))

    def odd_ks(self):
        return [k for k in self.all_ks() if sum(k) % 2 == 1]

    def is_odd(self, k):
        return sum(k) % 2 == 1


def _tuples(dims):
    out = [()]
    for d in dims:
        out = [t + (x,) for t in out for x in range(d)]
    return out
