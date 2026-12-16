"""A2: extend the arithmetic probe |G(N)-c S(N)| / Lambda_N to N <= 1e7.

Sample: random even N in three ranges plus N with many prime factors (primorial-like),
where S(N) (hence Lambda_N) is largest.
"""
import math
import numpy as np
from probe import sieve_lambda, singular_series, phi, c_const, factors

L = 10_000_000

def G(N, lam):
    n = np.arange(1, N, dtype=np.float64)
    w = phi(n / N) ** 2
    mask = np.ones(N - 1, dtype=bool)
    for p in factors(N):
        mask &= (n % p) != 0
    return float(np.sum(lam[1:N] * lam[N - 1:0:-1] * w * mask) / N)

def main():
    c = c_const()
    lam = sieve_lambda(L)
    rng = np.random.default_rng(3)
    samples = []
    for lo, hi, cnt in ((10**5, 10**6, 25), (10**6, 5 * 10**6, 8), (5 * 10**6, 10**7, 6)):
        samples += [int(2 * rng.integers(lo // 2, hi // 2)) for _ in range(cnt)]
    # primorial-heavy
    prim = [2, 3, 5, 7, 11, 13, 17, 19]
    heavy = []
    def prod(xs):
        r = 1
        for x in xs: r *= x
        return r
    for k in range(3, 8):
        p = prod(prim[:k])
        for mult in (1, 2, 3, 5, 7, 11):
            if p * mult <= 10**7:
                heavy.append(p * mult)
    # also combos of small primes
    import itertools
    small = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31]
    cand = []
    for r in (5, 6):
        for comb in itertools.combinations(small[:8], r):
            v = prod(comb)
            if v % 2 == 0 and v <= 10**7:
                cand.append(v)
    heavy += sorted(set(cand))[:20]
    heavy = sorted(set(heavy))
    rows = []
    for N in samples + heavy:
        print('.', end='', flush=True)
        S = singular_series(N)
        err = abs(G(N, lam) - c * S)
        lamN = math.sqrt(S * math.log(N) ** 3 / N)
        rows.append((N, S, err, lamN, err / lamN))
    for r in sorted(rows, key=lambda x: -x[4])[:15]:
        print(f"N={r[0]:9d} S={r[1]:7.3f} err={r[2]:.3e} Lam={r[3]:.3e} ratio={r[4]:.4f}")
    print(f"n={len(rows)} samples, max ratio={max(r[4] for r in rows):.4f}")

if __name__ == "__main__":
    main()
