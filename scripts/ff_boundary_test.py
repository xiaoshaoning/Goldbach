"""Test the boundary case of SS Cor. 6.1 over F_3[t].

S = sum_{z in M_d} Lambda(F - k z) mu(z),   deg F = n, deg k = e, d = n - e
so a = F has degree m+d = e+d (leading terms cancel: deg(F-kz) < n).

Checks whether |S| is much smaller than |M_d| = q^d (a power saving q^{d(1-c)}).
"""
import numpy as np

import ff_lem12_check as L


def monos(d):
    return L.monos(d)


def coprime(f, k):
    x, y = f, k
    while not (len(y) == 1 and y[0] == 0):
        _, r = L.fg.pdivmod(x, y, 3)
        x, y = y, L.fg.ptrim(r)
    return len(x) == 1 and x[0] != 0


def mu_lam(f):
    """mu, Lambda of monic f (any degree) using factor list."""
    fs = L.factors_of(f)
    if not fs:
        return 1, 0
    sq = all(c == 1 for _, c in fs)
    mu = ((-1) ** len(fs)) if sq else 0
    Lam = (len(fs[0][0]) - 1) if len(fs) == 1 else 0
    return mu, Lam


def S_boundary(F, k, d):
    """sum_{z in M_d} Lambda(F - k z) mu(z)."""
    tot = 0
    n = len(F) - 1
    for z in monos(d):
        # f = F - k*z
        kz = [0] * (len(k) + len(z) - 1)
        for i, a in enumerate(k):
            for j, b in enumerate(z):
                kz[i + j] = (kz[i + j] + a * b) % 3
        f = [(F[i] - (kz[i] if i < len(kz) else 0)) % 3 for i in range(n)]
        while len(f) > 1 and f[-1] == 0:
            f.pop()
        if f == [0]:
            continue
        muz, _ = mu_lam(z)
        if muz == 0:
            continue
        _, Lam = mu_lam(f)
        tot += Lam * muz
    return tot


def main():
    rng = np.random.default_rng(11)
    print("q=3 boundary test: S = sum_{z in M_d} Lambda(F - k z) mu(z),  deg F=n, deg k=e, d=n-e")
    print("trivial bound |M_d| = q^d")
    print(f"{'n':>2} {'e':>2} {'d':>2} {'q^d':>7}  {'|S| samples':<40}  mean|S|/q^d")
    for (n, e) in ((5, 1), (5, 2), (6, 2), (6, 3), (7, 2), (7, 3), (7, 4), (8, 3), (8, 4), (8, 5)):
        d = n - e
        qd = 3 ** d
        vals = []
        for _ in range(8):
            while True:
                F = [int(x) for x in rng.integers(0, 3, n)] + [1]
                k = [int(x) for x in rng.integers(0, 3, e)] + [1]
                if coprime(F, k):
                    break
            s = S_boundary(F, k, d)
            vals.append(abs(s))
        print(f"{n:2d} {e:2d} {d:2d} {qd:7d}  {str(vals)[:40]:<40}  {np.mean(vals)/qd:.3f}")


if __name__ == "__main__":
    main()
