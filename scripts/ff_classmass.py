"""FF diagonal-Gram (class-mass) computation and its exact eigenvalue check.

For a weight a on the unit group G = (A/F)^*, the Gram matrix over odd characters
    G_{chi,psi} = sum_f a_f chi(f) conj(psi(f)) = sum_{u in G} a_u chi(u) conj(psi(u))
has eigenvalues  |E| * (a_g + a_{-g})  for g in G/{+-1},  |E| = phi(F)/2.
(Gram matrix diagonalised by the columns alpha -> alpha(g).)

a_f = Lambda(f)^2 |f|^{-1-2 sig},  |f| = p^{deg f}.
Primes are enumerated up to degree D (tail ~ sum_{d>D} d p^{-2 sig d}).
"""
import numpy as np
import ff_gram as fg


def rabin_irreducible(f, p):
    """f monic, degree d>=1. Rabin: f irreducible iff x^{p^d}=x mod f and gcd(...)=1."""
    d = len(f) - 1
    if d <= 0:
        return False
    if d == 1:
        return True
    # distinct-degree test: for each prime r | d, gcd(x^{p^{d/r}} - x, f) == 1
    def powx(e):
        # x^e mod f by square and multiply
        res = [1]
        base = [0, 1]
        while e:
            if e & 1:
                res = fg.mulmod(res, base, f, p)
            base = fg.mulmod(base, base, f, p)
            e >>= 1
        return res
    for r in _prime_factors(d):
        g = powx(p ** (d // r))
        # g - x
        h = list(g) + [0] * max(0, 2 - len(g))
        h[1] = (h[1] - 1) % p
        gc = gf_gcd(fg.ptrim(h), f, p)
        if len(gc) > 1:
            return False
    return True


def gf_gcd(a, b, p):
    a, b = fg.ptrim(a), fg.ptrim(b)
    while not (len(b) == 1 and b[0] == 0):
        _, r = fg.pdivmod(a, b, p)
        a, b = b, fg.ptrim(r)
    return a


def _prime_factors(m):
    fs, x, d = [], m, 2
    while d * d <= x:
        if x % d == 0:
            fs.append(d)
            while x % d == 0:
                x //= d
        d += 1
    if x > 1:
        fs.append(x)
    return fs


def monic_primes(p, D):
    """all monic irreducibles of degree 1..D (as coefficient lists)."""
    out = []
    for d in range(1, D + 1):
        for f in fg._monic_polys(p, d):
            if rabin_irreducible(f, p):
                out.append(f)
    return out


def class_masses(ff, sig, primes):
    """a_u = sum_{f == u mod F} Lambda(f)^2 q^{-(1+2sig) deg f}, indexed by log_g(u)."""
    p, n, size = ff.p, ff.n, ff.size
    a = np.zeros(size)
    for P in primes:
        d = len(P) - 1
        red = fg.pmod(P, ff.F, p)
        if red == [0]:
            continue                      # P = F: not coprime
        e = ff.log.get(fg.pad(red, n))
        if e is None:
            continue
        cur = list(red)
        k = 1
        while True:
            w = d * d * (p ** (-(1 + 2 * sig) * k * d))
            if w < 1e-14:
                break
            idx = ff.log.get(fg.pad(cur, n))
            if idx is None:
                break
            a[idx] += w
            k += 1
            cur = fg.mulmod(cur, red, ff.F, p)
    return a


def run(p, n, sig, D):
    F = None
    for cand in fg._monic_polys(p, n):
        if rabin_irreducible(cand, p):
            F = cand
            break
    ff = fg.FF(p, F)
    primes = monic_primes(p, D)
    a = class_masses(ff, sig, primes)
    size = ff.size
    ks, _ = fg.build_odd_characters(ff)
    z = np.exp(2j * np.pi / size)
    units = list(range(1, p ** n))
    logs = np.array([ff.log[fg.pad(fg.decode(v, p, n), n)] for v in units])
    A = a[logs]
    C = np.array([[z ** ((k * e) % size) for e in logs] for k in ks])
    G = C @ np.diag(A) @ C.conj().T
    ev = np.linalg.eigvalsh(G)
    m = len(ks)
    mass = []
    seen = set()
    for v in units:
        u = fg.decode(v, p, n)
        mu = [(p - x) % p for x in u]
        vneg = fg.encode(mu, p, n)
        if vneg == v:
            continue
        key = min(v, vneg)
        if key in seen:
            continue
        seen.add(key)
        mass.append(a[ff.log[fg.pad(u, n)]] + a[ff.log[fg.pad(mu, n)]])
    mass = np.sort(np.array(mass) * m)
    ok = len(mass) == len(ev) and np.allclose(ev, mass)
    lmax = ev.max()
    normP = 2 * lmax / size
    S = 1.0
    for P in primes:
        if len(P) == 1:
            continue
        x = 1.0 / (p ** (len(P) - 1))
        if all(c == 0 for c in fg.pmod(F, P, p)):
            S *= 1.0 / (1.0 - x)
        else:
            S *= (1.0 - 2 * x) / (1.0 - x) ** 2
    Lam = np.sqrt(S) * n ** 1.5 * p ** (-n / 2.0)
    print(f"p={p} n={n} sig={sig:.4f} D={D}: eig=classmass:{ok}  lam_max={lmax:.4f}  "
          f"||P_F||={normP:.4f}  Lambda_F={Lam:.4f}  ratio={normP/Lam:.4f}")
    return ok, normP, Lam


if __name__ == "__main__":
    for p, n, D in ((3, 3, 9), (3, 4, 9), (3, 5, 8), (5, 3, 6), (5, 2, 6)):
        for sig in (1.0 / 8.0, 1.0 / (n * np.log(p))):
            run(p, n, sig, D)
