#!/usr/bin/env python3
"""Finite sign-preserving QY matrix M_{a,b} over band divisors a,b.

For N=5000,K values, build
    M[a,b]=c_a c_b sum_r A(a r)A(b r) U_K(a r+h)U_K(b r+h),
where A is rough divisor convolution and U_K(n)=sum_{k|n,k<=K} mu(n/k)log(n/k).
Report Frobenius norm, spectral radius, trace, and sign/absolute ratios.
Finite diagnostic only.
"""
from math import log
import numpy as np
from numeric_utils import sieve_mu_lam_spf



def main():
    N = 5000
    h = 2
    U = V = 5
    Z = 3
    rho = 0.5
    P1 = [5, 7]
    P2 = [11, 13, 17]
    V1 = sum(1.0 / p for p in P1)
    V2 = sum(1.0 / p for p in P2)
    mu, lam, spf = sieve_mu_lam_spf(N + h)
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

    def rough(n):
        return n == 1 or spf[n] > Z

    def divisors(n):
        ds = [1]
        m = n
        while m > 1:
            p = spf[m]
            e = 0
            while m % p == 0:
                m //= p
                e += 1
            new = []
            pe = 1
            for _ in range(e + 1):
                for d in ds:
                    new.append(d * pe)
                pe *= p
            ds = new
        return ds

    A = [0.0] * (N + 1)
    for n in range(2, N + 1):
        if not rough(n):
            continue
        val = 0.0
        for d in divisors(n):
            if d <= U or not rough(d):
                continue
            ell = n // d
            if ell <= V or not rough(ell):
                continue
            md = mu[d]
            if md != 0:
                val += md * cV[ell]
        A[n] = val

    print(f"N={N}, entries={len(entries)}, h={h}, U=V={U}, Z={Z}")
    print("K     ||M||_F      spectral_radius  trace(M)      abs_trace/tr?")
    for K in (10, 20, 40, 80):
        Uarr = [0.0] * (N + 1)
        for n in range(2, N + 1):
            for d in divisors(n):
                k = n // d
                if k <= K and mu[d] != 0:
                    Uarr[n] += mu[d] * log(d)
        maxr = N // min(a for a, _ in entries)
        m = len(entries)
        M = np.zeros((m, m), dtype=float)
        # precompute G_a(r)=c_a A(ar) U(ar+h)
        G = np.zeros((m, maxr + 1), dtype=float)
        for idx, (a, ca) in enumerate(entries):
            for r in range(1, maxr + 1):
                n = a * r
                if n <= N:
                    G[idx, r] = ca * A[n] * Uarr[n]
        M = G @ G.T
        fro = np.linalg.norm(M, 'fro')
        eig = np.linalg.eigvalsh(M)
        rad = np.max(np.abs(eig))
        tr = np.trace(M)
        print(f"{K:4d} {fro:13.4e} {rad:16.4e} {tr:14.4e} "
              f"{abs(tr)/(np.sum(np.abs(eig)) if np.sum(np.abs(eig)) else 1):12.4f}")
        print(f"     eigenvalues min/max: {eig[0]:.3e} / {eig[-1]:.3e}")


if __name__ == "__main__":
    main()
