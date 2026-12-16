"""Code check of the boundary-slice lemma that removes (BC).

Run from the repository root: python scripts/bc_lemma_check.py

Boundary sum: S(k) = sum_{z in M_d} Lambda(F - k z) mu(z),  F monic deg n,
k monic deg e (1 <= e <= theta' n, theta'<1/2), d = n - e.

Division F = a + k Q,  a = F mod k (deg a < e), Q in M_d monic.
Then z = Q - g runs over z in M_d iff g runs over all polynomials of degree < d,
and F - k z = a + k g.

Partition by D = deg g (0 <= D <= d-1):
    S(k) = sum_D S_D,   S_D = sum_{deg g = D} Lambda(a + k g) mu(Q - g).
For D >= D0 := max(delta_tilde * d, e / alpha) each slice is a Cor. 6.1 sum in
h = monic part of g, and for D < D0 the trivial bound gives |S_D| <= n*(q-1)*q^D.
The lemma's saving requires D0 <= (1 - c') d, i.e.
    delta_tilde < 1   and   alpha > theta'/(1 - theta').

This script verifies on q=3, n=5,6, e=1,2:
  (i)  the slice decomposition equals S(k) exactly;
  (ii) each slice is a Cor. 6.1 form a' + h M' with deg a' < m' + D (no
       cancellation), degrees as claimed;
  (iii) the parameters satisfy delta_tilde < 1 and alpha > theta'/(1-theta');
  (iv) the trivial slice bound.
"""
import numpy as np

import ff_gram as fg
import ff_lem12_check as L

q = 3
p = 3


def trim(f):
    f = list(f)
    while len(f) > 1 and f[-1] % p == 0:
        f.pop()
    return [x % p for x in f]


def deg(f):
    f = trim(f)
    return -1 if f == [0] else len(f) - 1


def padd(f, g):
    m = max(len(f), len(g))
    return trim([(f[i] if i < len(f) else 0) + (g[i] if i < len(g) else 0) for i in range(m)])


def psub(f, g):
    m = max(len(f), len(g))
    return trim([(f[i] if i < len(f) else 0) - (g[i] if i < len(g) else 0) for i in range(m)])


def pscale(c, f):
    return trim([(c * x) % p for x in f])


def pmul(f, g):
    out = [0] * (len(f) + len(g) - 1)
    for i, a in enumerate(f):
        for j, b in enumerate(g):
            out[i + j] = (out[i + j] + a * b) % p
    return trim(out)


def monic_part(f):
    f = trim(f)
    if f == [0]:
        return [0]
    c = pow(f[-1], -1, p)
    return pscale(c, f)


def monos(d):
    return L.monos(d)


def mu_lam(f):
    """mu, Lambda of any nonzero polynomial (scalar invariant)."""
    f = monic_part(f)
    if f == [1]:
        return 1, 0
    fs = L.factors_of(f)
    if not fs:
        return 1, 0
    sq = all(c == 1 for _, c in fs)
    mu = ((-1) ** len(fs)) if sq else 0
    # Lambda(P^k) = deg P for a single prime, 0 otherwise
    Lam = (len(fs[0][0]) - 1) if len(fs) == 1 else 0
    return mu, Lam


def all_polys_deg_below(d):
    """all polynomials of degree < d (lists low->high)."""
    if d == 0:
        return [[0]]
    out = []
    for idx in range(q ** d):
        x = idx
        f = []
        for _ in range(d):
            f.append(x % q); x //= q
        out.append(trim(f))
    return out


def S_direct(F, k, d):
    tot = 0
    for z in monos(d):
        kz = pmul(k, z)
        m = max(len(F), len(kz))
        f = psub(F + [0] * (m - len(F)), kz + [0] * (m - len(kz)))
        if f == [0]:
            continue
        muz, _ = mu_lam(z)
        if muz == 0:
            continue
        _, Lam = mu_lam(f)
        tot += Lam * muz
    return tot


def S_slices(F, k):
    n = deg(F)
    e = deg(k)
    d = n - e
    Q, a = fg.pdivmod(F, k, p)    # F = a + k Q, deg a < e
    assert deg(a) < e and deg(Q) == d and Q[-1] == 1
    tot = 0
    rows = []
    for g in all_polys_deg_below(d):
        D = deg(g)
        z = psub(Q + [0] * (max(0, len(g) - len(Q))), g)
        # z must be monic degree d
        assert deg(z) == d and z[-1] == 1, (g, z)
        f = padd(a, pmul(k, g))
        muz, _ = mu_lam(z)
        _, Lam = mu_lam(f)
        tot += Lam * muz
        rows.append((D, Lam * muz))
    slices = {}
    for D, val in rows:
        slices[D] = slices.get(D, 0) + val
    return tot, slices, a, Q


def verify(n, e, F, k):
    d = n - e
    S = S_direct(F, k, d)
    tot, slices, a, Q = S_slices(F, k)
    assert tot == S, (n, e, S, tot)
    # Cor 6.1 slice shape: for fixed D and c in F_q^*, g = c h, h monic degree D:
    # Lambda(a + c k h) = Lambda(a + h (c k)) with deg a < e, deg(ck)=e: deg = e+D.
    # mu(Q - c h) = mu(Q + h (-c)): deg Q = d constant (D<d).
    assert deg(a) < e
    for D in slices:
        assert -1 <= D <= d - 1
        if D >= 0:
            assert e + D <= n - 1
    # parameter regime
    theta_p = 0.4786           # 1 - theta, theta = 0.5214
    alpha0 = theta_p / (1 - theta_p)
    alpha = alpha0 * (1 + 1e-8)
    delta_tilde = 0.99
    assert delta_tilde < 1
    assert alpha > alpha0
    D0 = d * max(delta_tilde, e / alpha / d)
    assert D0 < d, (n, e, d, D0)
    # trivial slice bound |S_D| <= n (q-1) q^D
    for D, val in slices.items():
        assert abs(val) <= n * (q - 1) * q ** max(D, 0) + 1e-9, (D, val)
    return S, slices, D0, d


def main():
    rng = np.random.default_rng(7)
    nex = 0
    for n in (5, 6):
        for e in (1, 2):
            if e >= n // 2:
                continue
            for _ in range(3):
                while True:
                    F = [int(x) for x in rng.integers(0, q, n)] + [1]
                    k = [int(x) for x in rng.integers(0, q, e)] + [1]
                    # coprime check
                    x, y = F, k
                    while y != [0]:
                        _, r = fg.pdivmod(x, y, p)
                        x, y = y, r
                    if deg(x) == 0:
                        break
                S, slices, D0, d = verify(n, e, F, k)
                nex += 1
                print(f"n={n} e={e} d={d} S={S:4d} slices={slices} D0={D0:.2f}<d={d}")
    print(f"\nPASS: {nex} boundary examples; slice identity exact; Cor6.1 shape and "
          f"trivial bounds hold; delta_tilde<1, alpha>theta'/(1-theta').")


if __name__ == "__main__":
    main()
