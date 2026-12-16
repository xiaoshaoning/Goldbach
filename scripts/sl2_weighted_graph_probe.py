#!/usr/bin/env python3
"""Weighted SL2 determinant graph on constrained tuples.

Enumerates [[k,d],[ell,m]] with det=h, k<=K, d>5, ell>5, entries<=B,
P^-(d),P^-(ell)>3; edges via elementary SL2 moves staying in allowed set.
Reports graph stats and weighted parity trace sum mu(d)mu(m)log(m)cV(ell).
Finite diagnostic only.
"""
from collections import deque, defaultdict
from math import log


def spf_sieve(n):
    spf = list(range(n + 1))
    for i in range(2, int(n ** 0.5) + 1):
        if spf[i] == i:
            for j in range(i * i, n + 1, i):
                if spf[j] == j:
                    spf[j] = i
    return spf


def factor_fac(n, spf):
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


def mu_fac(fac):
    for _, e in fac:
        if e > 1:
            return 0
    return -1 if len(fac) % 2 else 1


def main():
    h = 2
    K = 15
    U = V = 5
    Z = 3
    B = 40
    spf = spf_sieve(B)
    lam = [0.0] * (B + 1)
    for n in range(2, B + 1):
        fac = factor_fac(n, spf)
        if len(fac) == 1:
            lam[n] = log(fac[0][0])
    cV = [0.0] * (B + 1)
    for d in range(V + 1, B + 1):
        if lam[d]:
            for mlt in range(d, B + 1, d):
                cV[mlt] += lam[d]
    def rough(n):
        return spf[n] > Z
    allowed = set()
    for k in range(1, K + 1):
        for d in range(U + 1, B + 1):
            if not rough(d):
                continue
            for ell in range(V + 1, B + 1):
                if not rough(ell):
                    continue
                num = h + d * ell
                if num % k != 0:
                    continue
                m = num // k
                if 1 <= m <= B:
                    allowed.add((k, d, ell, m))
    # edges via elementary row/column +/- moves staying allowed
    adj = defaultdict(list)
    for v in allowed:
        k, d, ell, m = v
        moves = [
            (k + ell, d + m, ell, m), (k - ell, d - m, ell, m),
            (k, d, ell + k, m + d), (k, d, ell - k, m - d),
            (k + d, d, ell + m, m), (k - d, d, ell - m, m),
            (k, d + k, ell, m + ell), (k, d - k, ell, m - ell),
        ]
        for w in moves:
            if w in allowed:
                adj[v].append(w)
    seen = set()
    C = 0
    while True:
        rem = allowed - seen
        if not rem:
            break
        C += 1
        q = deque([next(iter(rem))])
        seen.add(q[0])
        while q:
            x = q.popleft()
            for y in adj[x]:
                if y not in seen:
                    seen.add(y)
                    q.append(y)
    E = sum(len(adj[v]) for v in allowed) // 2
    cyc = E - len(allowed) + C
    # weighted sum
    wtot = 0.0
    wabs = 0.0
    for (k, d, ell, m) in allowed:
        sign = mu_fac(factor_fac(d, spf)) * mu_fac(factor_fac(m, spf))
        if sign == 0:
            continue
        val = sign * log(m) * cV[ell]
        wtot += val
        wabs += abs(val)
    # boundary wrt k=K, d/ell=U/V or B, m=B
    boundary = sum(1 for (k, d, ell, m) in allowed
                   if k == K or d in (U + 1, B) or ell in (V + 1, B) or m == B)
    print(f"h={h}, K={K}, B={B}, U=V={U}, Z={Z}")
    print(f"allowed vertices={len(allowed)}, edges={E}, components={C}, "
          f"cycle_rank={cyc}, boundary={boundary}/{len(allowed)}")
    print(f"weighted signed trace={wtot:.6f}, absolute={wabs:.6f}, "
          f"ratio={wtot/wabs if wabs else 0:.4f}")


if __name__ == "__main__":
    main()
