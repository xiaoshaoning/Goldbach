#!/usr/bin/env python3
"""Finite chain/Euler-trace probe for Twin Type II determinant tuples.

Builds basis classes [d] tensor [m] for tuples
    k*m - d*ell = h, k<=K, d>U, ell>V, rough,
with mu(d),mu(m) != 0, parity sign (-1)^{omega(d)+omega(m)};
verifies weighted signed Euler trace equals direct T3W, reports rank per
parity and checks that divisor-incidence boundaries do not preserve the
determinant equation.
Finite diagnostic only.
"""
from math import log


def factor_spf(n, spf):
    fac = []
    m = n
    while m > 1:
        p = spf[m]
        e = 0
        while m % p == 0:
            m //= p
            e += 1
        fac.append((p, e))
    return fac


def sieve_spf_lam(n):
    spf = list(range(n + 1))
    for i in range(2, int(n ** 0.5) + 1):
        if spf[i] == i:
            for j in range(i * i, n + 1, i):
                if spf[j] == j:
                    spf[j] = i
    lam = [0.0] * (n + 1)
    for x in range(2, n + 1):
        fac = factor_spf(x, spf)
        if len(fac) == 1:
            lam[x] = log(fac[0][0])
    return spf, lam


def mu_from_fac(fac):
    for _, e in fac:
        if e > 1:
            return 0
    return -1 if len(fac) % 2 else 1


def main():
    N = 1500
    h = 2
    K = 30
    U = V = 5
    Z = 3
    rho = 0.5
    P1 = [5, 7]
    P2 = [11, 13, 17]
    V1 = sum(1.0 / p for p in P1)
    V2 = sum(1.0 / p for p in P2)
    maxn = max(N, N + h)
    spf, lam = sieve_spf_lam(maxn)
    cV = [0.0] * (N + 1)
    for d in range(V + 1, N + 1):
        if lam[d]:
            for mlt in range(d, N + 1, d):
                cV[mlt] += lam[d]

    entries = []

    def rec(idx, a, coeff, counts):
        if idx == 2:
            if all(c >= 1 for c in counts):
                entries.append((a, coeff))
            return
        primes = P1 if idx == 0 else P2
        Vi = V1 if idx == 0 else V2
        for mask in range(1 << len(primes)):
            aa = a
            cnt = 0
            for j, p in enumerate(primes):
                if mask & (1 << j):
                    aa *= p
                    cnt += 1
            if cnt >= 1:
                newc = coeff * cnt * ((rho - 1) ** (cnt - 1)) / Vi
                rec(idx + 1, aa, newc, counts + [cnt])

    rec(0, 1, 1.0, [])
    def W(n):
        return sum(c for a, c in entries if n % a == 0)
    def rough(n):
        return n == 1 or spf[n] > Z
    def divisors(n):
        ds = [1]
        for p, e in factor_spf(n, spf):
            new = []
            pe = 1
            for _ in range(e + 1):
                for d in ds:
                    new.append(d * pe)
                pe *= p
            ds = new
        return ds

    terms = 0
    direct = 0.0
    signed_trace = 0.0
    rank_parity = {0: 0, 1: 0}
    unweighted_euler = 0
    boundary_preserved = 0
    boundary_checks = 0
    for k in range(1, K + 1):
        maxm = (N + h) // k
        for m in range(1, maxm + 1):
            n = k * m - h
            if n < 2 or n > N:
                continue
            fm = factor_spf(m, spf)
            mum = mu_from_fac(fm)
            if mum == 0:
                continue
            wn = W(n)
            if wn == 0.0:
                continue
            for d in divisors(n):
                if d <= U or not rough(d):
                    continue
                ell = n // d
                if ell <= V or not rough(ell):
                    continue
                fd = factor_spf(d, spf)
                mud = mu_from_fac(fd)
                if mud == 0:
                    continue
                cv = cV[ell]
                if cv == 0:
                    continue
                weight = log(m) * cv * wn
                direct += mud * mum * weight
                deg = (len(fd) + len(fm)) % 2
                sign = -1 if deg else 1
                signed_trace += sign * weight
                rank_parity[deg] += 1
                unweighted_euler += sign
                terms += 1
                # test boundary removing one prime from d or m: does equality persist?
                for p, _ in fd:
                    boundary_checks += 1
                    if k * m - (d // p) * ell == h:
                        boundary_preserved += 1
                for p, _ in fm:
                    boundary_checks += 1
                    if k * (m // p) - d * ell == h:
                        boundary_preserved += 1
    print(f"N={N},K={K},h={h},U=V={U},Z={Z},terms={terms}")
    print(f"direct T3W={direct:.8f}")
    print(f"Euler parity trace weighted={signed_trace:.8f}, mismatch={abs(direct-signed_trace):.2e}")
    print(f"rank parity even={rank_parity[0]}, odd={rank_parity[1]}, "
          f"total={terms}, unweighted Euler={unweighted_euler}")
    print(f"divisor-incidence boundary preserving determinant: {boundary_preserved}"
          f" / {boundary_checks} checks")


if __name__ == "__main__":
    main()
